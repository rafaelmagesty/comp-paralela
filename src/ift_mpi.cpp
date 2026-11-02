// ift_mpi.cpp
// -----------------------------------------------------------------------------
// Driver da Partitioned IFT (PIFT) em memoria distribuida com MPI.
//
// Estrategia (igual a validada em tests/test_partition.cpp, aqui com MPI real):
//   1. Topologia cartesiana (MPI_Dims_create + MPI_Cart_create), 1 bloco/processo.
//   2. Cada processo monta APENAS o seu bloco (gradiente/sementes locais) e roda a
//      IFT local sem comunicacao (fase local).
//   3. Rodadas de fronteira: cada processo troca com os vizinhos o (custo, rotulo,
//      raiz) dos voxels de borda via MPI_Isend/MPI_Irecv; os voxels de borda que
//      recebem um caminho mais barato viram sementes de uma DIFT local, que
//      reprocessa so a regiao afetada. O termino global e detectado com
//      MPI_Allreduce(MPI_LOR).
//   4. (Opcional) --verify: cada processo calcula a IFT sequencial global e compara
//      o seu bloco com ela; o numero de divergencias e somado com MPI_Allreduce.
//
// Metricas coletadas: tempo (max entre processos), rodadas de fronteira, voxels
// reprocessados pela DIFT, volume de comunicacao e memoria por processo.
//
// Uso:
//   mpirun -np <P> ./bin/ift_mpi <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] [--verify]
//
// Observacao de projeto: para manter o codigo robusto e independente de I/O, cada
// processo REGENERA deterministicamente a imagem global (mesma rngseed -> mesma
// imagem em todos) e em seguida fatia apenas o seu bloco, liberando a copia global.
// Num pipeline real essa etapa seria substituida por leitura paralela (ex.: cada
// processo le so a sua regiao do volume BrainWeb). A memoria reportada e a do
// estado PERSISTENTE por processo (mapas + gradiente local do bloco).
// -----------------------------------------------------------------------------
#include <mpi.h>
#include <cstdio>
#include <cstring>
#include <vector>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "partition.hpp"
#include "synth.hpp"
#include "common.hpp"

using namespace ift;

// Bloco local de um processo: geometria, gradiente recortado e sementes locais.
struct LocalBlock {
    Grid gl;
    int origin[3];
    std::vector<int32_t> grad;     // vazio na EDT
    std::vector<Seed> seeds;
};

// Monta APENAS o bloco deste processo. O gradiente global e regenerado e fatiado;
// a copia global e liberada ao sair da funcao.
static LocalBlock buildLocalBlock(const Grid& gg, Operator op, int nseeds,
                                  uint64_t rngseed, const int pdim[3],
                                  const int pcoord[3]) {
    LocalBlock b;
    b.gl = blockGrid(gg, pdim, pcoord, b.origin);
    const Grid& gl = b.gl;
    const int* o = b.origin;

    if (op == Operator::WATERSHED) {
        std::vector<int32_t> globalGrad = buildGradient(gg, rngseed);
        b.grad.resize((size_t)gl.size());
        for (int z = 0; z < gl.dims[2]; ++z)
        for (int y = 0; y < gl.dims[1]; ++y)
        for (int x = 0; x < gl.dims[0]; ++x)
            b.grad[gl.idx(x,y,z)] = globalGrad[gg.idx(o[0]+x, o[1]+y, o[2]+z)];
    }

    // Sementes locais: as globais que caem neste bloco (convertidas p/ local).
    for (const Seed& s : buildSeeds(gg, nseeds, rngseed)) {
        int x, y, z; gg.coord(s.at, x, y, z);
        if (x >= o[0] && x < o[0]+gl.dims[0] &&
            y >= o[1] && y < o[1]+gl.dims[1] &&
            z >= o[2] && z < o[2]+gl.dims[2])
            b.seeds.push_back(Seed{ gl.idx(x-o[0], y-o[1], z-o[2]), s.label, s.handicap });
    }
    return b;
}

struct RoundStats {
    int rounds = 0;
    Index reprocessed = 0;        // expansoes feitas pela DIFT (trabalho redundante)
    long long commBytes = 0;      // bytes enviados por este processo
};

// Rodadas de fronteira: troca de faces + DIFT local, ate ninguem mudar.
static RoundStats boundaryRounds(MPI_Comm cart, int ndim, Maps& m,
                                 const CostModel& cost, DialQueue& q) {
    // Vizinhos ao longo de cada eixo (MPI_Cart_shift): lado 0 = baixo (src),
    // lado 1 = alto (dst). PROC_NULL quando nao ha vizinho (borda do dominio).
    int nbr[3][2];
    for (int d = 0; d < 3; ++d)
        MPI_Cart_shift(cart, d, 1, &nbr[d][0], &nbr[d][1]);

    RoundStats st;
    FaceBuf sendBuf[3][2], recvBuf[3][2];   // um buffer por eixo e lado
    std::vector<MPI_Request> reqs;

    while (true) {
        reqs.clear();
        for (int d = 0; d < ndim; ++d) {
            for (int side = 0; side < 2; ++side) {
                packFace(m, d, side, sendBuf[d][side]);
                int nb = nbr[d][side];
                if (nb == MPI_PROC_NULL) continue;
                int n = (int)sendBuf[d][side].size();     // 3 * tamanho da face
                recvBuf[d][side].resize(n);
                MPI_Request rq;
                MPI_Irecv(recvBuf[d][side].data(), n, MPI_LONG_LONG, nb, d, cart, &rq); reqs.push_back(rq);
                MPI_Isend(sendBuf[d][side].data(), n, MPI_LONG_LONG, nb, d, cart, &rq); reqs.push_back(rq);
                st.commBytes += (long long)n * sizeof(int64_t);
            }
        }
        if (!reqs.empty())
            MPI_Waitall((int)reqs.size(), reqs.data(), MPI_STATUSES_IGNORE);

        // relaxa as bordas com os dados recebidos -> semeia a DIFT local
        int improved = 0;
        for (int d = 0; d < ndim; ++d)
            for (int side = 0; side < 2; ++side)
                if (nbr[d][side] != MPI_PROC_NULL)
                    improved += relaxFace(m, cost, q, d, side, recvBuf[d][side]);
        // DIFT: propaga so a regiao afetada (a fila ja estava vazia)
        st.reprocessed += propagate(m, cost, q);
        ++st.rounds;

        // termino global: ninguem mudou nada nesta rodada
        int localChanged = (improved > 0), globalChanged = 0;
        MPI_Allreduce(&localChanged, &globalChanged, 1, MPI_INT, MPI_LOR, cart);
        if (!globalChanged) break;
    }
    return st;
}

// Verificacao: cada processo roda a IFT sequencial GLOBAL (a imagem ja e
// regenerada por todos) e compara o mapa de custos do seu bloco. As divergencias
// sao somadas com MPI_Allreduce. Custa memoria global por processo: so p/ testes.
static long long countMismatches(const Grid& gg, Operator op, int nseeds,
                                 uint64_t rngseed, Cost maxgrad,
                                 const LocalBlock& b, const Maps& m) {
    std::vector<int32_t> gGrad;
    if (op == Operator::WATERSHED) gGrad = buildGradient(gg, rngseed);
    CostModel gc = makeCost(op, gg, gGrad.empty() ? nullptr : gGrad.data(), maxgrad);
    Maps ms; ms.alloc(gg);
    DialQueue gq(gc.cmax());
    iftRun(ms, gc, gq, buildSeeds(gg, nseeds, rngseed));

    long long bad = 0;
    const Grid& gl = b.gl;
    for (int z = 0; z < gl.dims[2]; ++z)
    for (int y = 0; y < gl.dims[1]; ++y)
    for (int x = 0; x < gl.dims[0]; ++x)
        if (m.C[gl.idx(x,y,z)] !=
            ms.C[gg.idx(b.origin[0]+x, b.origin[1]+y, b.origin[2]+z)]) ++bad;
    return bad;
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank, nproc;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    if (argc < 4) {
        if (rank == 0)
            std::fprintf(stderr,
                "uso: mpirun -np P %s <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] [--verify]\n",
                argv[0]);
        MPI_Finalize();
        return 1;
    }

    // ----------------------------- parametros --------------------------------
    Args a = parseArgs(argc, argv);
    Operator op = a.op;
    int nx = a.nx, ny = a.ny, nz = a.nz, nseeds = a.nseeds;
    uint64_t rngseed = a.rngseed;
    bool verify = false;
    for (int i = 1; i < argc; ++i) if (std::strcmp(argv[i], "--verify") == 0) verify = true;

    Grid gg(nx, ny, nz);
    int ndim = gg.ndim;

    // --------------------- topologia cartesiana ------------------------------
    // MPI_Dims_create escolhe uma grade de processos equilibrada; completamos com
    // 1 nas dimensoes nao usadas (ex.: 2D -> pdim[2]=1).
    int pd[3] = {0, 0, 0};
    MPI_Dims_create(nproc, ndim, pd);
    int pdim[3] = {pd[0], pd[1], pd[2]};
    for (int d = ndim; d < 3; ++d) pdim[d] = 1;

    int periods[3] = {0, 0, 0};
    MPI_Comm cart;
    // reorder=0: o rank no cart e igual ao rank no MPI_COMM_WORLD (as metricas
    // sao reduzidas no rank 0 do cart e impressas pelo rank 0 do world).
    MPI_Cart_create(MPI_COMM_WORLD, 3, pdim, periods, /*reorder=*/0, &cart);
    int crank;
    MPI_Comm_rank(cart, &crank);
    int pcoord[3] = {0, 0, 0};
    MPI_Cart_coords(cart, crank, 3, pcoord);

    // ------------------ bloco local e fase local -----------------------------
    LocalBlock blk = buildLocalBlock(gg, op, nseeds, rngseed, pdim, pcoord);
    const Grid& gl = blk.gl;
    Cost maxgrad = (op == Operator::WATERSHED) ? 255 : 0;

    CostModel cost = makeCost(op, gg, blk.grad.empty() ? nullptr : blk.grad.data(),
                              maxgrad, blk.origin[0], blk.origin[1], blk.origin[2]);
    Maps m; m.alloc(gl);
    DialQueue q(cost.cmax());

    MPI_Barrier(cart);
    double t0 = MPI_Wtime();
    iftRun(m, cost, q, blk.seeds);                              // fase local (sem comunicacao)
    RoundStats st = boundaryRounds(cart, ndim, m, cost, q);     // fase de fronteira
    double localTime = MPI_Wtime() - t0;

    // ----------------------------- metricas ----------------------------------
    double maxTime = 0;
    MPI_Reduce(&localTime, &maxTime, 1, MPI_DOUBLE, MPI_MAX, 0, cart);
    long long totComm = 0;
    MPI_Reduce(&st.commBytes, &totComm, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    long long totReproc = 0, lr = (long long)st.reprocessed;
    MPI_Reduce(&lr, &totReproc, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    int maxRounds = 0;
    MPI_Reduce(&st.rounds, &maxRounds, 1, MPI_INT, MPI_MAX, 0, cart);

    // memoria PERSISTENTE por processo (mapas + gradiente local), em MiB
    double memMiB = (double)gl.size() *
        (sizeof(Cost) + sizeof(Index) + sizeof(int32_t) + sizeof(Index)
         + (op==Operator::WATERSHED ? sizeof(int32_t) : 0)) / (1024.0*1024.0);
    double maxMem = 0; MPI_Reduce(&memMiB, &maxMem, 1, MPI_DOUBLE, MPI_MAX, 0, cart);

    if (rank == 0) {
        std::printf("[mpi] op=%s dims=%dx%dx%d proc=%d grade_proc=%dx%dx%d seeds=%d\n",
                    op==Operator::EDT?"edt":"watershed", nx, ny, nz, nproc,
                    pdim[0], pdim[1], pdim[2], nseeds);
        std::printf("[mpi] tempo=%.3f ms  rodadas=%d  reprocessados=%lld (%.2fx da imagem)\n",
                    maxTime*1000.0, maxRounds, totReproc,
                    (double)totReproc/(double)gg.size());
        std::printf("[mpi] comunicacao=%.2f KiB  memoria_max/proc=%.2f MiB\n",
                    totComm/1024.0, maxMem);
    }

    // --------------------------- verificacao ---------------------------------
    if (verify) {
        long long bad = countMismatches(gg, op, nseeds, rngseed, maxgrad, blk, m);
        long long totBad = 0;
        MPI_Allreduce(&bad, &totBad, 1, MPI_LONG_LONG, MPI_SUM, cart);
        if (rank == 0) {
            if (totBad == 0)
                std::printf("[mpi] VERIFICACAO: MAPA DE CUSTOS IDENTICO\n");
            else
                std::printf("[mpi] VERIFICACAO: DIFERENTE! (%lld voxels divergentes)\n", totBad);
        }
    }

    MPI_Comm_free(&cart);
    MPI_Finalize();
    return 0;
}
