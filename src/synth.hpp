// synth.hpp
// -----------------------------------------------------------------------------
// Gerador de entradas sinteticas DETERMINISTICO. Usado pelo executavel sequencial,
// pelo driver MPI e pelos testes - como todos geram exatamente a mesma imagem e as
// mesmas sementes (dado o mesmo rngseed), podemos comparar os resultados.
//
//   * Watershed: produz uma imagem de gradiente (0..255) com "bacias" suaves
//     separadas por cristas, e coloca marcadores (sementes) espalhados, um rotulo
//     por marcador.
//   * EDT: nao precisa de imagem; coloca pontos-semente (custo 0) e a IFT calcula a
//     distancia^2 ao mais proximo. Todos os voxels sao "caminhaveis".
// -----------------------------------------------------------------------------
#pragma once
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cmath>
#include "grid.hpp"
#include "ift.hpp"
#include "operators.hpp"

namespace ift {

// Gerador congruente linear simples (deterministico e portavel entre maquinas).
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed ? seed : 0x9E3779B97F4A7C15ULL) {}
    uint64_t next() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }
    int range(int n) { return (int)(next() % (uint64_t)n); }
};

// Campo de gradiente (0..255) como funcao FECHADA das coordenadas globais: combina
// algumas ondas senoidais para criar bacias suaves; o maior valor possivel e 255, o
// que dimensiona a fila de Dial (maxgrad = 255). Como cada voxel e calculado
// sozinho, um processo MPI gera so o seu bloco, sem nunca alocar a imagem global
// (ver buildGradientBlock).
struct GradientField {
    Grid g;                         // grade GLOBAL (normaliza as coordenadas)
    double fx, fy, fz, px, py, pz;  // frequencias/fases aleatorias, fixas p/ a semente

    GradientField(const Grid& grid, uint64_t rngseed) : g(grid) {
        Rng rng(rngseed);
        fx = 1.0 + rng.range(3); fy = 1.0 + rng.range(3); fz = 1.0 + rng.range(3);
        px = rng.range(100) / 15.0; py = rng.range(100) / 15.0; pz = rng.range(100) / 15.0;
    }

    int at(int x, int y, int z) const {
        double nx = (double)x / std::max(1, g.dims[0]);
        double ny = (double)y / std::max(1, g.dims[1]);
        double nz = (double)z / std::max(1, g.dims[2]);
        double v = std::sin(fx * 3.14159 * nx + px)
                 + std::sin(fy * 3.14159 * ny + py)
                 + std::sin(fz * 3.14159 * nz + pz);
        // |v| forma cristas (gradiente alto) entre bacias (gradiente baixo)
        int val = (int)(std::fabs(v) / 3.0 * 255.0);
        return std::min(255, std::max(0, val));
    }
};

// Gradiente de um bloco [origin, origin + gl.dims) da grade global 'gg',
// indexado pelo grid LOCAL 'gl'. So aloca o bloco.
inline std::vector<int32_t> buildGradientBlock(const Grid& gg, const int origin[3],
                                               const Grid& gl, uint64_t rngseed) {
    GradientField gf(gg, rngseed);
    std::vector<int32_t> grad((size_t)gl.size());
    for (int z = 0; z < gl.dims[2]; ++z)
    for (int y = 0; y < gl.dims[1]; ++y)
    for (int x = 0; x < gl.dims[0]; ++x)
        grad[gl.idx(x, y, z)] = gf.at(origin[0] + x, origin[1] + y, origin[2] + z);
    return grad;
}

// Gradiente GLOBAL (baseline sequencial e verificacao): o bloco e a grade inteira.
inline std::vector<int32_t> buildGradient(const Grid& g, uint64_t rngseed) {
    const int origin[3] = {0, 0, 0};
    return buildGradientBlock(g, origin, g, rngseed);
}

// Gera 'nseeds' sementes GLOBAIS espalhadas pela grade.
// Watershed: cada semente recebe um rotulo proprio (1..nseeds) e handicap 0.
// EDT: cada semente e um ponto de referencia; o rotulo identifica o ponto mais
// proximo (diagrama de Voronoi) e o handicap e 0.
inline std::vector<Seed> buildSeeds(const Grid& g, int nseeds, uint64_t rngseed) {
    Rng rng(rngseed ^ 0xABCDEF12345ULL);
    std::vector<Seed> seeds;
    seeds.reserve(nseeds);
    for (int i = 0; i < nseeds; ++i) {
        int x = rng.range(g.dims[0]);
        int y = rng.range(g.dims[1]);
        int z = rng.range(g.dims[2]);
        seeds.push_back(Seed{ g.idx(x, y, z), (int32_t)(i + 1), (Cost)0 });
    }
    return seeds;
}

} // namespace ift
