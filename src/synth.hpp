// synth.hpp
// -----------------------------------------------------------------------------
// Gerador de entradas sinteticas DETERMINISTICO. Usado pelo executavel sequencial,
// pelo driver MPI e pelos testes - como todos geram exatamente a mesma imagem e as
// mesmas sementes (dado o mesmo rngseed), podemos comparar os resultados.
//
//   * Watershed: imagem de gradiente (0..255) em CELULAS de Voronoi - uma bacia
//     por semente, cristas nas fronteiras (buildCellGradient) - e um marcador
//     (semente) no centro de cada celula, um rotulo por marcador.
//   * EDT: nao precisa de imagem; coloca pontos-semente (custo 0) e a IFT calcula a
//     distancia^2 ao mais proximo. Todos os voxels sao "caminhaveis".
// -----------------------------------------------------------------------------
#pragma once
#include <cstdint>
#include <vector>
#include <cmath>
#include <array>
#include <algorithm>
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

// Sementes CONCENTRADAS: todas caem numa caixa no canto (0,0,0) com 1/'frac' de
// cada eixo. Com isso quase todas as raizes ficam no bloco de um unico processo e
// as arvores precisam atravessar todas as particoes - cenario para estudar o
// desbalanceamento de carga e o numero de rodadas (proposta, "pontos de estudo").
inline std::vector<Seed> buildSeedsCluster(const Grid& g, int nseeds, uint64_t rngseed,
                                          int frac = 8) {
    Rng rng(rngseed ^ 0x5EED5EEDULL);
    int box[3];
    for (int d = 0; d < 3; ++d) box[d] = std::max(1, g.dims[d] / frac);
    std::vector<Seed> seeds;
    seeds.reserve(nseeds);
    for (int i = 0; i < nseeds; ++i) {
        int x = rng.range(box[0]), y = rng.range(box[1]), z = rng.range(box[2]);
        seeds.push_back(Seed{ g.idx(x, y, z), (int32_t)(i + 1), (Cost)0 });
    }
    return seeds;
}

// Gradiente sintetico em CELULAS (padrao de Voronoi): dadas as sementes (centros),
// cada voxel recebe um gradiente que e BAIXO perto do centro da sua celula e ALTO
// na fronteira entre celulas (onde as distancias ao 1o e ao 2o centro mais proximo
// se igualam), mais um ruido deterministico pequeno. E o tipo de entrada para a
// qual o watershed por marcadores foi feito: uma bacia por marcador, e a resposta
// certa e conhecida (a celula de Voronoi de cada semente). Os empates de custo
// ficam restritos as linhas de fronteira.
// (O gradiente senoidal de buildGradient forma vales conectados que atravessam a
// imagem; varias sementes caem no mesmo vale e empatam em regioes enormes.)
inline std::vector<int32_t> buildCellGradient(const Grid& g, const std::vector<Seed>& centers,
                                              uint64_t rngseed) {
    std::vector<std::array<int, 3>> c;
    for (const Seed& s : centers) { int x, y, z; g.coord(s.at, x, y, z); c.push_back({x, y, z}); }
    double vol = (double)g.size() / std::max<size_t>(1, c.size());
    double R = 0.5 * std::pow(vol, 1.0 / g.ndim);          // raio tipico de uma celula
    std::vector<int32_t> grad((size_t)g.size());
    for (int z = 0; z < g.dims[2]; ++z)
    for (int y = 0; y < g.dims[1]; ++y)
    for (int x = 0; x < g.dims[0]; ++x) {
        double d1 = 1e300, d2 = 1e300;
        for (const auto& q : c) {
            double dx = x - q[0], dy = y - q[1], dz = z - q[2];
            double d = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d < d1) { d2 = d1; d1 = d; } else if (d < d2) d2 = d;
        }
        double margin = (c.size() > 1) ? (d2 - d1) : 2 * R;   // 0 na fronteira
        double v = 235.0 * (1.0 - std::min(1.0, margin / R));
        Index i = g.idx(x, y, z);
        uint64_t h = ((uint64_t)i + 1) * 0x9E3779B97F4A7C15ULL ^ rngseed;
        h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 32;
        int noise = (int)(h % 21);                               // 0..20
        grad[(size_t)i] = std::min(255, (int)v + noise);
    }
    return grad;
}

} // namespace ift
