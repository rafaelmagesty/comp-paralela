// test_partition.cpp
// -----------------------------------------------------------------------------
// Testa a logica da Partitioned IFT (PIFT + correcao de fronteira via DIFT)
// SIMULANDO as particoes num unico processo - sem MPI. Isso permite validar o
// algoritmo paralelo mesmo em maquinas sem MPI instalado.
//
// A simulacao emula fielmente as rodadas do MPI em estilo "Jacobi": em cada rodada
// TODOS os blocos primeiro empacotam seus planos de borda (snapshot), e so depois
// todos relaxam suas bordas a partir do snapshot dos vizinhos. O criterio de
// corretude e o da proposta: o mapa de custos reconstruido deve ser IDENTICO ao da
// IFT sequencial (mesmo checksum). Tambem reportamos metricas: numero de rodadas,
// fracao de voxels reprocessados pela DIFT e concordancia de rotulos.
// -----------------------------------------------------------------------------
#include <cstdio>
#include <vector>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "partition.hpp"
#include "synth.hpp"
#include "common.hpp"

using namespace ift;

struct Block {
    Grid g;                       // grade local
    int origin[3];                // canto do bloco em coords globais
    int pcoord[3];                // coordenadas cartesianas do processo
    std::vector<int32_t> grad;    // gradiente local (watershed)
    Maps m;
    CostModel cost;
    DialQueue q{0};
};

// Resultado da simulacao, para comparar com o baseline.
struct SimResult {
    std::vector<Cost>    C;       // mapa de custos global reconstruido
    std::vector<int32_t> L;       // mapa de rotulos global reconstruido
    int rounds = 0;               // rodadas de fronteira ate convergir
    Index reprocessed = 0;        // expansoes feitas pela DIFT (trabalho redundante)
};

// Executa a PIFT simulada para uma grade de processos pdim[3].
static SimResult simulate(const Grid& gg, Operator op,
                         const std::vector<int32_t>& gradGlobal,
                         const std::vector<Seed>& seedsGlobal,
                         Cost maxgrad, const int pdim[3]) {
    int nproc = pdim[0] * pdim[1] * pdim[2];
    std::vector<Block> blk(nproc);

    // --- Construcao dos blocos: geometria, gradiente local e sementes locais ---
    auto rankOf = [&](int cx, int cy, int cz) {
        return (cx * pdim[1] + cy) * pdim[2] + cz;
    };
    for (int cx = 0; cx < pdim[0]; ++cx)
    for (int cy = 0; cy < pdim[1]; ++cy)
    for (int cz = 0; cz < pdim[2]; ++cz) {
        Block& b = blk[rankOf(cx, cy, cz)];
        int pc[3] = {cx, cy, cz};
        b.g = blockGrid(gg, pdim, pc, b.origin);
        for (int d = 0; d < 3; ++d) b.pcoord[d] = pc[d];
        // recorta o gradiente global para o bloco
        if (op == Operator::WATERSHED) {
            b.grad.resize((size_t)b.g.size());
            for (int z = 0; z < b.g.dims[2]; ++z)
            for (int y = 0; y < b.g.dims[1]; ++y)
            for (int x = 0; x < b.g.dims[0]; ++x)
                b.grad[b.g.idx(x,y,z)] =
                    gradGlobal[gg.idx(b.origin[0]+x, b.origin[1]+y, b.origin[2]+z)];
        }
        b.cost = makeCost(op, gg, b.grad.empty()?nullptr:b.grad.data(), maxgrad,
                          b.origin[0], b.origin[1], b.origin[2]);
        b.m.alloc(b.g);
        b.q.init(b.cost.cmax());
    }
    // distribui as sementes globais para os blocos que as contem (convertendo p/ local)
    std::vector<std::vector<Seed>> localSeeds(nproc);
    for (const Seed& s : seedsGlobal) {
        int x, y, z; gg.coord(s.at, x, y, z);
        int o, sz;
        // descobre em qual bloco cada coordenada cai
        int cc[3] = {x, y, z};
        int pcoord[3];
        for (int d = 0; d < 3; ++d) {
            pcoord[d] = pdim[d]-1;
            for (int k = 0; k < pdim[d]; ++k) { block1D(gg.dims[d], pdim[d], k, o, sz);
                if (cc[d] >= o && cc[d] < o + sz) { pcoord[d] = k; break; } }
        }
        Block& b = blk[rankOf(pcoord[0], pcoord[1], pcoord[2])];
        Index loc = b.g.idx(x - b.origin[0], y - b.origin[1], z - b.origin[2]);
        localSeeds[rankOf(pcoord[0],pcoord[1],pcoord[2])].push_back(
            Seed{ loc, s.label, s.handicap });
    }

    // --- Fase local: IFT independente em cada bloco ---------------------------
    for (int r = 0; r < nproc; ++r)
        iftRun(blk[r].m, blk[r].cost, blk[r].q, localSeeds[r]);

    SimResult res;

    // --- Rodadas de fronteira (estilo Jacobi, como no MPI) --------------------
    const int SIDE_OPP[2] = {1, 0};
    while (true) {
        // Fase A: todo mundo empacota todas as faces (snapshot do estado atual).
        std::vector<std::vector<BorderRec>> pack((size_t)nproc * 6);
        for (int r = 0; r < nproc; ++r)
            for (int d = 0; d < 3; ++d)
                for (int side = 0; side < 2; ++side)
                    packFace(blk[r].m, d, side, pack[(size_t)r * 6 + d * 2 + side]);

        // Fase B: cada bloco relaxa suas faces usando o snapshot dos vizinhos e
        // roda a DIFT local. Soma de melhorias determina se houve mudanca.
        int changed = 0;
        for (int cx = 0; cx < pdim[0]; ++cx)
        for (int cy = 0; cy < pdim[1]; ++cy)
        for (int cz = 0; cz < pdim[2]; ++cz) {
            Block& b = blk[rankOf(cx,cy,cz)];
            b.q.clear();
            int improved = 0;
            for (int d = 0; d < 3; ++d) {
                for (int side = 0; side < 2; ++side) {
                    int npc[3] = {cx, cy, cz};
                    npc[d] += (side == 0 ? -1 : +1);
                    if (npc[d] < 0 || npc[d] >= pdim[d]) continue;    // sem vizinho
                    int nr = rankOf(npc[0], npc[1], npc[2]);
                    improved += relaxFace(b.m, b.cost, b.q, d, side,
                                          pack[(size_t)nr * 6 + d * 2 + SIDE_OPP[side]]);
                }
            }
            res.reprocessed += propagate(b.m, b.cost, b.q);    // DIFT: so a regiao afetada
            changed += improved;
        }
        ++res.rounds;
        if (changed == 0) break;             // convergencia global (equivale ao Allreduce(LOR))
    }

    // --- Reconstroi os mapas globais a partir dos blocos ----------------------
    res.C.assign((size_t)gg.size(), COST_INF);
    res.L.assign((size_t)gg.size(), -1);
    for (int r = 0; r < nproc; ++r) {
        Block& b = blk[r];
        for (int z = 0; z < b.g.dims[2]; ++z)
        for (int y = 0; y < b.g.dims[1]; ++y)
        for (int x = 0; x < b.g.dims[0]; ++x) {
            Index gi = gg.idx(b.origin[0]+x, b.origin[1]+y, b.origin[2]+z);
            Index li = b.g.idx(x, y, z);
            res.C[gi] = b.m.C[li];
            res.L[gi] = b.m.L[li];
        }
    }
    return res;
}

static int failures = 0;

static void runCase(Operator op, const Grid& gg, int nseeds, uint64_t seed,
                   const int pdim[3], bool cluster = false) {
    std::vector<int32_t> grad;
    Cost maxgrad = 0;
    std::vector<Seed> centers = buildSeeds(gg, nseeds, seed);
    if (op == Operator::WATERSHED) { grad = buildCellGradient(gg, centers, seed); maxgrad = 255; }
    std::vector<Seed> seeds = cluster ? buildSeedsCluster(gg, nseeds, seed) : centers;

    // baseline sequencial
    CostModel cost = makeCost(op, gg, grad.empty()?nullptr:grad.data(), maxgrad);
    Maps mseq; mseq.alloc(gg);
    DialQueue q(cost.cmax());
    iftRun(mseq, cost, q, seeds);
    uint64_t hseq = costChecksum(mseq.C);

    // versao particionada simulada
    SimResult sim = simulate(gg, op, grad, seeds, maxgrad, pdim);
    uint64_t hsim = costChecksum(sim.C);

    double agree = labelAgreement(mseq.L, sim.L);
    double reprocFrac = (double)sim.reprocessed / (double)gg.size();
    long long ndiff = 0;
    for (size_t i = 0; i < sim.C.size(); ++i) if (sim.C[i] != mseq.C[i]) ++ndiff;
    // Watershed: identico. EDT (aproximada, dependente da ordem): tolerancia.
    bool identical = (hseq == hsim);
    bool okCost = identical;
    if (!identical && op == Operator::EDT) {
        std::vector<Cost> E = exactSquaredEDT(gg, seeds);
        okCost = edtAcceptable(edtError(mseq.C, E), edtError(sim.C, E), gg.size());
    }

    std::printf("  %-9s %3dx%3dx%-3d  P=%dx%dx%d %-7s rodadas=%2d  reproc=%.2fx  "
                "rotulos=%.3f  custo=%s\n",
                op==Operator::EDT?"edt":"watershed",
                gg.dims[0], gg.dims[1], gg.dims[2],
                pdim[0], pdim[1], pdim[2], cluster ? "cluster" : "uniform",
                sim.rounds, reprocFrac, agree,
                identical ? "IDENTICO" : (okCost ? "APROX(EDT)" : "DIFERENTE!"));
    if (!okCost) {
        ++failures;
#ifdef DBG
        int shown = 0;
        for (size_t i = 0; i < mseq.C.size() && shown < 12; ++i) {
            if (mseq.C[i] != sim.C[i]) {
                int x,y,z; gg.coord((Index)i,x,y,z);
                std::printf("    DIFF (%d,%d,%d): seq=%lld sim=%lld (segL=%d simL=%d)\n",
                    x,y,z,(long long)mseq.C[i],(long long)sim.C[i], mseq.L[i], sim.L[i]);
                ++shown;
            }
        }
#endif
    }
}

int main() {
    std::printf("[test] PIFT simulada vs IFT sequencial (watershed: identico; EDT: precisao vs EDT exata)\n");

    // Watershed 2D com varias decomposicoes
    { Grid g(64,64,1); int p1[3]={4,1,1}; runCase(Operator::WATERSHED,g,8,42,p1);
                        int p2[3]={2,2,1}; runCase(Operator::WATERSHED,g,8,42,p2);
                        int p3[3]={1,4,1}; runCase(Operator::WATERSHED,g,8,42,p3); }
    // Watershed com POUCAS sementes (hipotese: mais rodadas / mais reprocessamento)
    { Grid g(64,64,1); int p[3]={4,1,1}; runCase(Operator::WATERSHED,g,2,7,p); }
    // EDT 2D
    { Grid g(64,64,1); int p1[3]={4,1,1}; runCase(Operator::EDT,g,8,42,p1);
                        int p2[3]={2,2,1}; runCase(Operator::EDT,g,8,42,p2); }
    // EDT 3D com bloco 3D
    { Grid g(24,24,24); int p[3]={2,2,2}; runCase(Operator::EDT,g,16,3,p); }
    // Watershed 3D
    { Grid g(24,24,24); int p[3]={2,1,2}; runCase(Operator::WATERSHED,g,16,3,p); }
    // Dimensoes NAO divisiveis pelo numero de particoes (exercita o resto em block1D)
    { Grid g(70,50,1);  int p[3]={4,1,1}; runCase(Operator::EDT,g,10,11,p); }
    { Grid g(70,50,1);  int p[3]={3,3,1}; runCase(Operator::WATERSHED,g,5,11,p); }
    { Grid g(17,19,13); int p[3]={2,2,2}; runCase(Operator::EDT,g,8,5,p); }

    // Fatias 1D (slab) e sementes concentradas
    { Grid g(64,64,1);  int p[3]={1,8,1}; runCase(Operator::WATERSHED,g,8,42,p);
                         runCase(Operator::WATERSHED,g,4,9,p,true); }
    { Grid g(24,24,24); int p[3]={1,1,6}; runCase(Operator::EDT,g,12,3,p);
                         runCase(Operator::WATERSHED,g,6,3,p,true); }
    { Grid g(48,40,36); int p[3]={2,2,1}; runCase(Operator::EDT,g,16,3,p); }   // caso nao-unico conhecido

    // EDT exata (Felzenszwalb-Huttenlocher) vs forca bruta
    {
        Grid g(23,17,11);
        std::vector<Seed> seeds = buildSeeds(g, 7, 99);
        std::vector<Cost> E = exactSquaredEDT(g, seeds);
        long long bad = 0;
        for (Index i = 0; i < g.size(); ++i) {
            int x,y,z; g.coord(i,x,y,z);
            Cost best = COST_INF;
            for (const Seed& s : seeds) {
                int a,b,c; g.coord(s.at,a,b,c);
                Cost d = (Cost)(x-a)*(x-a) + (Cost)(y-b)*(y-b) + (Cost)(z-c)*(z-c);
                if (d < best) best = d;
            }
            if (best != E[(size_t)i]) ++bad;
        }
        std::printf("  EDT exata vs forca bruta: %s\n", bad ? "DIFERENTE!" : "OK");
        if (bad) ++failures;
    }

    if (failures) { std::printf("\n%d caso(s) com mapa de custo DIFERENTE do baseline!\n", failures); return 1; }
    std::printf("\nTODOS os casos dentro do criterio (watershed identico; EDT identica ou tao precisa quanto a seq. vs EDT exata).\n");
    return 0;
}
