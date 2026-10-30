// operators.hpp
// -----------------------------------------------------------------------------
// Funcoes de custo de caminho (f) avaliadas pela IFT. A proposta pede dois
// operadores:
//
//   * Watershed por marcadores: f = fmax sobre a imagem de gradiente G.
//     O custo de um caminho e o MAIOR valor de gradiente ao longo dele. Ao
//     estender um caminho de s para t: custo = max( C(s), G(t) ).
//
//   * Transformada de distancia euclidiana (EDT): f = feuc.
//     O custo de t e a distancia euclidiana AO QUADRADO ate a raiz do caminho.
//     Como a raiz nao muda ao longo do caminho, basta: custo(t) = ||t - raiz||^2.
//     Por isso a IFT precisa propagar a RAIZ (coordenada global) de cada caminho.
//
// O modelo guarda a grade GLOBAL e a origem do bloco local para que, mesmo
// quando a imagem esta particionada entre processos MPI, a distancia e a
// identidade das raizes sejam calculadas em coordenadas globais consistentes.
// -----------------------------------------------------------------------------
#pragma once
#include "grid.hpp"
#include <algorithm>
#include <cstdint>

namespace ift {

enum class Operator { WATERSHED, EDT };

struct CostModel {
    Operator op = Operator::WATERSHED;

    // Watershed: gradiente alinhado ao grid LOCAL (mesmo indexamento de C/L/P/R).
    const int32_t* grad = nullptr;
    Cost maxgrad = 0;                 // maior valor de gradiente GLOBAL (num. de baldes)

    // Geometria para traduzir indices locais <-> globais.
    Grid gglobal;                     // grade global completa
    int ox = 0, oy = 0, oz = 0;       // origem (canto) do bloco local em coords globais

    // Custo de estender um caminho ate o voxel LOCAL tloc (coords locais tx,ty,tz),
    // partindo de um no s de custo 'cs' cuja raiz (indice GLOBAL) e 'rootg'.
    inline Cost extend(Index tloc, int tx, int ty, int tz, Cost cs, Index rootg) const {
        if (op == Operator::WATERSHED) {
            // fmax: o custo so pode subir ate o gradiente do novo voxel.
            return std::max<Cost>(cs, (Cost)grad[tloc]);
        } else {
            // feuc: distancia^2 em coordenadas globais entre t e a raiz do caminho.
            int rx, ry, rz;
            gglobal.coord(rootg, rx, ry, rz);
            int64_t dx = (int64_t)(ox + tx) - rx;
            int64_t dy = (int64_t)(oy + ty) - ry;
            int64_t dz = (int64_t)(oz + tz) - rz;
            return dx * dx + dy * dy + dz * dz;
        }
    }

    // Maior custo finito possivel -> dimensiona a fila de Dial.
    inline Cost cmax() const {
        if (op == Operator::WATERSHED) return maxgrad;
        int64_t a = gglobal.dims[0] - 1;
        int64_t b = gglobal.dims[1] - 1;
        int64_t c = gglobal.dims[2] - 1;
        return a * a + b * b + c * c;
    }

    // Indice GLOBAL de um voxel local (usado para registrar a raiz das sementes).
    inline Index toGlobal(int tx, int ty, int tz) const {
        return gglobal.idx(ox + tx, oy + ty, oz + tz);
    }
};

} // namespace ift
