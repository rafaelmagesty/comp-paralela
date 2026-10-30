// grid.hpp
// -----------------------------------------------------------------------------
// Grade (grid) N-D sobre a qual a Image Foresting Transform (IFT) opera.
//
// A IFT enxerga a imagem como um grafo implicito: cada pixel/voxel e um no e as
// arestas sao dadas por uma relacao de adjacencia. Aqui usamos a adjacencia de
// faces (4-vizinhos em 2D, 6-vizinhos em 3D), que e a mais comum em watershed e
// transformada de distancia. O codigo e generico para 2D e 3D: dimensoes nao
// usadas valem 1.
// -----------------------------------------------------------------------------
#pragma once
#include <array>
#include <cstdint>
#include <vector>
#include <cmath>

namespace ift {

using Cost  = int64_t;            // custo de caminho (watershed cabe em int; EDT usa dist^2, pode passar de 2^31)
using Index = int64_t;           // indice linear de um voxel

constexpr Cost COST_INF = (Cost)1 << 60;   // "infinito" usado na inicializacao
constexpr int  MAXDIM   = 3;               // suportamos ate 3 dimensoes

// Representa a geometria de uma grade (ou de um bloco local, no caso MPI).
struct Grid {
    int ndim = 2;                          // 2 ou 3
    std::array<int, MAXDIM> dims{1, 1, 1}; // tamanho em cada eixo (x, y, z)

    Grid() = default;
    Grid(int nx, int ny, int nz = 1) {
        dims = {nx, ny, nz};
        ndim = (nz > 1) ? 3 : 2;
    }

    // Numero total de voxels.
    Index size() const {
        return (Index)dims[0] * dims[1] * dims[2];
    }

    // Passo (stride) de cada eixo no armazenamento linear (ordem: x varia mais rapido).
    Index stride(int d) const {
        if (d == 0) return 1;
        if (d == 1) return dims[0];
        return (Index)dims[0] * dims[1];
    }

    // Converte coordenadas (x,y,z) -> indice linear.
    Index idx(int x, int y, int z = 0) const {
        return (Index)x + (Index)y * dims[0] + (Index)z * dims[0] * dims[1];
    }

    // Converte indice linear -> coordenadas (x,y,z).
    void coord(Index i, int& x, int& y, int& z) const {
        x = (int)(i % dims[0]);
        Index t = i / dims[0];
        y = (int)(t % dims[1]);
        z = (int)(t / dims[1]);
    }
};

// Vizinhanca de faces: ate 2*ndim deslocamentos (+-1 em cada eixo).
// Preenche 'nb' com os indices lineares vizinhos validos de 'i' e retorna quantos.
// 'coords' opcional recebe as coordenadas de cada vizinho (usado pela EDT).
inline int neighbors(const Grid& g, Index i,
                     Index nb[6], int coords[6][3]) {
    int x, y, z;
    g.coord(i, x, y, z);
    int n = 0;
    const int dx[6] = {-1, 1, 0, 0, 0, 0};
    const int dy[6] = {0, 0, -1, 1, 0, 0};
    const int dz[6] = {0, 0, 0, 0, -1, 1};
    const int lim = 2 * g.ndim;
    for (int k = 0; k < lim; ++k) {
        int nx = x + dx[k], ny = y + dy[k], nz = z + dz[k];
        if (nx < 0 || nx >= g.dims[0]) continue;
        if (ny < 0 || ny >= g.dims[1]) continue;
        if (nz < 0 || nz >= g.dims[2]) continue;
        if (coords) { coords[n][0] = nx; coords[n][1] = ny; coords[n][2] = nz; }
        nb[n++] = g.idx(nx, ny, nz);
    }
    return n;
}

} // namespace ift
