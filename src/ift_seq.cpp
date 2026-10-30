// ift_seq.cpp
// -----------------------------------------------------------------------------
// Executavel da IFT SEQUENCIAL (o baseline da proposta).
//
// Uso:
//   ift_seq <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] [--dump prefixo]
//
// Exemplos:
//   ./bin/ift_seq watershed 512 512 1 8 42
//   ./bin/ift_seq edt 128 128 128 16 7
//   ./bin/ift_seq watershed 512 512 1 8 42 --dump out/ws
//
// Imprime: dimensoes, operador, numero de sementes, tempo, numero de expansoes e o
// checksum do mapa de custos (que deve coincidir com o da versao MPI).
// -----------------------------------------------------------------------------
#include <chrono>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "synth.hpp"
#include "io.hpp"
#include "common.hpp"

using namespace ift;

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr,
            "uso: %s <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] [--dump pfx]\n", argv[0]);
        return 1;
    }
    Operator op = parseOperator(argv[1]);
    int nx = std::atoi(argv[2]);
    int ny = std::atoi(argv[3]);
    int nz = (argc >= 5 && argv[4][0] != '-') ? std::atoi(argv[4]) : 1;
    int nseeds = (argc >= 6 && argv[5][0] != '-') ? std::atoi(argv[5]) : 8;
    uint64_t rngseed = (argc >= 7 && argv[6][0] != '-') ? std::strtoull(argv[6], nullptr, 10) : 42;
    std::string dump;
    for (int i = 4; i < argc; ++i)
        if (std::strcmp(argv[i], "--dump") == 0 && i + 1 < argc) dump = argv[i + 1];

    Grid g(nx, ny, nz);

    // Monta a imagem de gradiente (so para watershed) e as sementes.
    std::vector<int32_t> grad;
    Cost maxgrad = 0;
    if (op == Operator::WATERSHED) {
        grad = buildGradient(g, rngseed);
        maxgrad = 255;
    }
    std::vector<Seed> seeds = buildSeeds(g, nseeds, rngseed);

    CostModel cost = makeCost(op, g, grad.empty() ? nullptr : grad.data(), maxgrad);

    Maps m; m.alloc(g);
    DialQueue q(cost.cmax());

    auto t0 = std::chrono::high_resolution_clock::now();
    iftRun(m, cost, q, seeds);
    auto t1 = std::chrono::high_resolution_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::printf("[seq] op=%s dims=%dx%dx%d seeds=%d cmax=%lld\n",
                op == Operator::EDT ? "edt" : "watershed",
                nx, ny, nz, nseeds, (long long)cost.cmax());
    std::printf("[seq] tempo=%.3f ms  checksum=%llu\n",
                ms, (unsigned long long)costChecksum(m.C));

    if (!dump.empty()) {
        if (g.ndim == 2) {
            dumpCostPGM(dump + "_cost.pgm", m);
            std::printf("[seq] mapa de custo -> %s_cost.pgm\n", dump.c_str());
        } else {
            writeRAW(dump + "_cost.raw", g, std::vector<int32_t>(m.C.begin(), m.C.end()));
            std::printf("[seq] mapa de custo -> %s_cost.raw\n", dump.c_str());
        }
    }
    return 0;
}
