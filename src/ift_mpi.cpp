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
//   4. (Opcional) --verify: reune o mapa no rank 0 e compara com a IFT sequencial.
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
#include <cstdlib>
#include <vector>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "partition.hpp"
#include "synth.hpp"
#include "common.hpp"

using namespace ift;

// Tags de mensagem (um por campo trocado na fronteira).
enum { TAG_C = 10, TAG_L = 20, TAG_R = 30 };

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

    // ------------------ construcao do bloco local ----------------------------
    int origin[3];
    Grid gl = blockGrid(gg, pdim, pcoord, origin);

    // Gradiente local: regenera o global deterministicamente e recorta o bloco.
    std::vector<int32_t> localGrad;
    Cost maxgrad = 0;
    if (op == Operator::WATERSHED) {
        std::vector<int32_t> globalGrad = buildGradient(gg, rngseed);
        maxgrad = 255;
        localGrad.resize((size_t)gl.size());
        for (int z = 0; z < gl.dims[2]; ++z)
        for (int y = 0; y < gl.dims[1]; ++y)
        for (int x = 0; x < gl.dims[0]; ++x)
            localGrad[gl.idx(x,y,z)] =
                globalGrad[gg.idx(origin[0]+x, origin[1]+y, origin[2]+z)];
        // globalGrad e liberado aqui (fim do escopo): mantemos so o bloco local.
    }

    // Sementes locais: as sementes globais que caem neste bloco (convertidas p/ local).
    std::vector<Seed> localSeeds;
    {
        std::vector<Seed> allSeeds = buildSeeds(gg, nseeds, rngseed);
        for (const Seed& s : allSeeds) {
            int x, y, z; gg.coord(s.at, x, y, z);
            if (x >= origin[0] && x < origin[0]+gl.dims[0] &&
                y >= origin[1] && y < origin[1]+gl.dims[1] &&
                z >= origin[2] && z < origin[2]+gl.dims[2]) {
                Index loc = gl.idx(x-origin[0], y-origin[1], z-origin[2]);
                localSeeds.push_back(Seed{ loc, s.label, s.handicap });
            }
        }
    }

    CostModel cost = makeCost(op, gg, localGrad.empty()?nullptr:localGrad.data(),
                              maxgrad, origin[0], origin[1], origin[2]);
    Maps m; m.alloc(gl);
    DialQueue q(cost.cmax());

    // ------------------------ FASE LOCAL -------------------------------------
    MPI_Barrier(cart);
    double t0 = MPI_Wtime();
    iftRun(m, cost, q, localSeeds);

    // Vizinhos ao longo de cada eixo (MPI_Cart_shift): src = lado baixo (side 0),
    // dst = lado alto (side 1). PROC_NULL quando nao ha vizinho (borda do dominio).
    int nbSrc[3], nbDst[3];
    for (int d = 0; d < 3; ++d)
        MPI_Cart_shift(cart, d, 1, &nbSrc[d], &nbDst[d]);

    // --------------------- RODADAS DE FRONTEIRA ------------------------------
    long long commBytes = 0;
    Index reprocessed = 0;
    int rounds = 0;

    while (true) {
        // buffers de envio/recepcao por eixo e lado (0=baixo/src, 1=alto/dst)
        std::vector<Cost>    sC[3][2], rC[3][2];
        std::vector<int32_t> sL[3][2], rL[3][2];
        std::vector<Index>   sR[3][2], rR[3][2];
        std::vector<MPI_Request> reqs;

        for (int d = 0; d < ndim; ++d) {
            int fs = faceSize(gl, d);
            for (int side = 0; side < 2; ++side) {
                int nb = (side == 0) ? nbSrc[d] : nbDst[d];
                // prepara recepcao (inicia C com INF p/ que faces de PROC_NULL sejam ignoradas)
                rC[d][side].assign(fs, COST_INF);
                rL[d][side].assign(fs, -1);
                rR[d][side].assign(fs, -1);
                // empacota o plano de borda deste lado p/ envio
                packFace(m, d, side, sC[d][side], sL[d][side], sR[d][side]);
                if (nb == MPI_PROC_NULL) continue;

                // MPI_Irecv dos tres campos vindos do vizinho
                MPI_Request rq;
                MPI_Irecv(rC[d][side].data(), fs, MPI_LONG_LONG, nb, TAG_C, cart, &rq); reqs.push_back(rq);
                MPI_Irecv(rL[d][side].data(), fs, MPI_INT,       nb, TAG_L, cart, &rq); reqs.push_back(rq);
                MPI_Irecv(rR[d][side].data(), fs, MPI_LONG_LONG, nb, TAG_R, cart, &rq); reqs.push_back(rq);
                // MPI_Isend dos tres campos para o vizinho
                MPI_Isend(sC[d][side].data(), fs, MPI_LONG_LONG, nb, TAG_C, cart, &rq); reqs.push_back(rq);
                MPI_Isend(sL[d][side].data(), fs, MPI_INT,       nb, TAG_L, cart, &rq); reqs.push_back(rq);
                MPI_Isend(sR[d][side].data(), fs, MPI_LONG_LONG, nb, TAG_R, cart, &rq); reqs.push_back(rq);
                commBytes += (long long)fs * (sizeof(Cost) + sizeof(int32_t) + sizeof(Index));
            }
        }
        if (!reqs.empty())
            MPI_Waitall((int)reqs.size(), reqs.data(), MPI_STATUSES_IGNORE);

        // relaxa as bordas com os dados recebidos -> semeia a DIFT local
        // (a fila ja esta vazia aqui: propagate sempre a esvazia)
        int improved = 0;
        for (int d = 0; d < ndim; ++d) {
            for (int side = 0; side < 2; ++side) {
                int nb = (side == 0) ? nbSrc[d] : nbDst[d];
                if (nb == MPI_PROC_NULL) continue;
                improved += relaxFace(m, cost, q, d, side,
                                      rC[d][side], rL[d][side], rR[d][side]);
            }
        }
        // DIFT: propaga so a regiao afetada
        reprocessed += propagate(m, cost, q);
        ++rounds;

        // termino global: ninguem mudou nada nesta rodada
        int localChanged = (improved > 0) ? 1 : 0;
        int globalChanged = 0;
        MPI_Allreduce(&localChanged, &globalChanged, 1, MPI_INT, MPI_LOR, cart);
        if (!globalChanged) break;
    }

    double t1 = MPI_Wtime();
    double localTime = t1 - t0;

    // ----------------------------- metricas ----------------------------------
    double maxTime = 0;
    MPI_Reduce(&localTime, &maxTime, 1, MPI_DOUBLE, MPI_MAX, 0, cart);
    long long totComm = 0;    MPI_Reduce(&commBytes, &totComm, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    long long totReproc = 0;  long long lr = (long long)reprocessed;
    MPI_Reduce(&lr, &totReproc, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    int maxRounds = 0;        MPI_Reduce(&rounds, &maxRounds, 1, MPI_INT, MPI_MAX, 0, cart);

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
    // Reune os blocos no rank 0 e compara o mapa de custos com a IFT sequencial.
    if (verify) {
        // cada processo envia (origin, dims, C-local) ao rank 0
        std::vector<Cost> globalC;
        if (rank == 0) globalC.assign((size_t)gg.size(), COST_INF);

        // serializa cabecalho do bloco
        int hdr[6] = {origin[0],origin[1],origin[2], gl.dims[0],gl.dims[1],gl.dims[2]};
        if (rank == 0) {
            // copia o proprio bloco
            for (int z=0; z<gl.dims[2]; ++z)
            for (int y=0; y<gl.dims[1]; ++y)
            for (int x=0; x<gl.dims[0]; ++x)
                globalC[gg.idx(origin[0]+x,origin[1]+y,origin[2]+z)] = m.C[gl.idx(x,y,z)];
            // recebe dos demais
            for (int src = 1; src < nproc; ++src) {
                int h[6]; MPI_Recv(h, 6, MPI_INT, src, 100, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                long long n = (long long)h[3]*h[4]*h[5];
                std::vector<Cost> buf((size_t)n);
                MPI_Recv(buf.data(), (int)n, MPI_LONG_LONG, src, 101, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                Grid bg(h[3],h[4],h[5]);
                for (int z=0; z<h[5]; ++z)
                for (int y=0; y<h[4]; ++y)
                for (int x=0; x<h[3]; ++x)
                    globalC[gg.idx(h[0]+x,h[1]+y,h[2]+z)] = buf[bg.idx(x,y,z)];
            }
        } else {
            MPI_Send(hdr, 6, MPI_INT, 0, 100, MPI_COMM_WORLD);
            MPI_Send(m.C.data(), (int)m.C.size(), MPI_LONG_LONG, 0, 101, MPI_COMM_WORLD);
        }

        if (rank == 0) {
            // baseline sequencial no rank 0
            std::vector<int32_t> gGrad;
            if (op == Operator::WATERSHED) gGrad = buildGradient(gg, rngseed);
            std::vector<Seed> gSeeds = buildSeeds(gg, nseeds, rngseed);
            CostModel gc = makeCost(op, gg, gGrad.empty()?nullptr:gGrad.data(), maxgrad);
            Maps ms; ms.alloc(gg);
            DialQueue gq(gc.cmax());
            iftRun(ms, gc, gq, gSeeds);
            uint64_t hseq = costChecksum(ms.C);
            uint64_t hpar = costChecksum(globalC);
            std::printf("[mpi] VERIFICACAO: checksum_seq=%llu checksum_mpi=%llu -> %s\n",
                        (unsigned long long)hseq, (unsigned long long)hpar,
                        (hseq==hpar) ? "MAPA DE CUSTOS IDENTICO" : "DIFERENTE!");
        }
    }

    MPI_Comm_free(&cart);
    MPI_Finalize();
    return 0;
}
