// ift_seq.cpp
// -----------------------------------------------------------------------------
// Executavel da IFT SEQUENCIAL (o baseline da proposta). Base do speedup.
//
// Uso (ver problem.hpp para todas as opcoes):
//   ift_seq <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] [--seeds cluster]
//           [--input f.raw] [--csv] [--dump prefixo]
//
// Exemplos:
//   ./bin/ift_seq watershed 512 512 1 8 42
//   ./bin/ift_seq edt 128 128 128 16 7 --csv
//   ./bin/ift_seq watershed 181 217 181 512 --input data/t1_icbm_normal_1mm_pn3_rf20.rawb
//
// Imprime tempo (so a IFT, sem a construcao da entrada) e o checksum do mapa de
// custos, que deve coincidir com o da versao MPI.
// -----------------------------------------------------------------------------
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "problem.hpp"
#include "io.hpp"
#include "common.hpp"

using namespace ift;

int main(int argc, char** argv) {
    Options o;
    std::string err;
    if (!parseOptions(argc, argv, o, err)) {
        std::fprintf(stderr, "erro: %s\nuso: %s %s\n", err.c_str(), argv[0], usageText());
        return 1;
    }
    auto ts0 = std::chrono::steady_clock::now();
    Problem p;
    if (!buildProblem(o, p, err)) { std::fprintf(stderr, "erro: %s\n", err.c_str()); return 1; }
    const Grid& g = p.g;

    CostModel cost = makeCost(o.op, g, p.grad.empty() ? nullptr : p.grad.data(), p.maxgrad);
    Maps m; m.alloc(g);
    DialQueue q(cost.cmax());

    double setupMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ts0).count();
    auto t0 = std::chrono::steady_clock::now();
    Index work = iftRun(m, cost, q, p.seeds);
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    double memMiB = (double)g.size() *
        (sizeof(Cost) + 2 * sizeof(Index) + sizeof(int32_t) + (p.grad.empty() ? 0 : sizeof(int32_t)))
        / (1024.0 * 1024.0);

    std::printf("[seq] op=%s fonte=%s dims=%dx%dx%d seeds=%zu (%s) cmax=%lld\n",
                opName(o.op), p.source.c_str(), g.dims[0], g.dims[1], g.dims[2],
                p.seeds.size(), o.seedMode.c_str(), (long long)cost.cmax());
    std::printf("[seq] tempo=%.3f ms  expansoes=%lld  checksum=%llu  memoria=%.2f MiB\n",
                ms, (long long)work, (unsigned long long)costChecksum(m.C), memMiB);
    if (o.csv) {
        std::printf("CSVH,%s\n", csvHeader());
        std::printf("CSV,%s,%s,%s,%d,%d,%d,%zu,%s,seq,1,1,1x1x1,"
                    "%.3f,%.3f,0,0,0,0,0,1.000,0,0,%.2f,-,-,%.3f\n",
                    o.tag.c_str(), opName(o.op), p.source.c_str(), g.dims[0], g.dims[1], g.dims[2],
                    p.seeds.size(), o.seedMode.c_str(), ms, ms, memMiB, setupMs);
    }

    if (!o.dump.empty()) {
        if (!(dumpSlices(o.dump, g, m.C, m.L, p.grad) && dumpSeeds(o.dump, g, p.seeds, p.grad)))
            std::fprintf(stderr, "[seq] ERRO ao gravar imagens em %s_*\n", o.dump.c_str());
        else std::printf("[seq] imagens -> %s_{cost.pgm,labels.ppm,seeds.ppm%s}%s\n", o.dump.c_str(),
                    p.grad.empty() ? "" : ",input.pgm", g.ndim == 3 ? " (fatia central z)" : "");
    }
    return 0;
}
