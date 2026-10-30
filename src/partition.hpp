// partition.hpp
// -----------------------------------------------------------------------------
// Decomposicao de dominio e correcao de fronteira da Partitioned IFT (PIFT).
//
// A imagem global e dividida em blocos (um por processo). Cada processo roda a IFT
// apenas no seu bloco (fase local, sem comunicacao). Depois, nas rodadas de
// fronteira, cada processo recebe dos vizinhos o (custo, rotulo, raiz) dos voxels
// de borda deles e verifica se algum oferece um caminho mais barato para os seus
// voxels de borda; em caso afirmativo, esses voxels viram sementes de uma DIFT
// local que reprocessa so a regiao afetada.
//
// Este arquivo NAO usa MPI: ele apenas (a) calcula a geometria dos blocos e
// (b) empacota/relaxa planos de fronteira. Assim o MESMO codigo e exercitado pelo
// driver MPI (ift_mpi.cpp) e pelo teste que simula o particionamento num unico
// processo (tests/test_partition.cpp), garantindo que a logica paralela esta
// correta mesmo sem o MPI instalado.
// -----------------------------------------------------------------------------
#pragma once
#include <vector>
#include "grid.hpp"
#include "ift.hpp"

namespace ift {

// Decomposicao 1D balanceada: divide 'n' elementos em 'parts' blocos quase iguais.
// Devolve a origem (primeiro indice) e o tamanho do bloco de indice 'k'.
inline void block1D(int n, int parts, int k, int& origin, int& size) {
    int base = n / parts;
    int rem  = n % parts;               // os 'rem' primeiros blocos recebem +1
    origin = k * base + std::min(k, rem);
    size   = base + (k < rem ? 1 : 0);
}

// Geometria completa de um bloco a partir da grade global, da grade de processos
// (pdim) e das coordenadas cartesianas do processo (pcoord).
inline Grid blockGrid(const Grid& gglobal, const int pdim[3], const int pcoord[3],
                      int origin[3]) {
    int sz[3] = {1, 1, 1};
    for (int d = 0; d < 3; ++d) {
        int o, s;
        block1D(gglobal.dims[d], pdim[d], pcoord[d], o, s);
        origin[d] = o;
        sz[d] = std::max(1, s);
    }
    Grid gl;
    gl.dims = {sz[0], sz[1], sz[2]};
    gl.ndim = gglobal.ndim;
    return gl;
}

// Os dois eixos transversais a 'd' (sempre em ordem crescente), p/ varrer um plano.
inline void otherAxes(int d, int& a0, int& a1) {
    if (d == 0) { a0 = 1; a1 = 2; }
    else if (d == 1) { a0 = 0; a1 = 2; }
    else { a0 = 0; a1 = 1; }
}

// Quantos voxels tem o plano de fronteira perpendicular ao eixo 'd'.
inline int faceSize(const Grid& gl, int d) {
    int a0, a1; otherAxes(d, a0, a1);
    return gl.dims[a0] * gl.dims[a1];
}

// Indice LOCAL do voxel de borda, dado o eixo 'd', o lado 'side' (0=baixo, 1=alto)
// e a posicao transversal linear 'f' (0..faceSize-1). Preenche tambem coords locais.
inline Index faceVoxel(const Grid& gl, int d, int side, int f, int c[3]) {
    int a0, a1; otherAxes(d, a0, a1);
    c[d]  = (side == 0) ? 0 : gl.dims[d] - 1;      // plano colado no vizinho
    c[a0] = f % gl.dims[a0];
    c[a1] = f / gl.dims[a0];
    return gl.idx(c[0], c[1], c[2]);
}

// Empacota o plano de borda (lado 'side' do eixo 'd') nos buffers de envio.
// Envia-se custo, rotulo e raiz (global) de cada voxel de borda.
inline void packFace(const Maps& m, int d, int side,
                     std::vector<Cost>& bufC, std::vector<int32_t>& bufL,
                     std::vector<Index>& bufR) {
    int fs = faceSize(m.g, d);
    bufC.resize(fs); bufL.resize(fs); bufR.resize(fs);
    int c[3];
    for (int f = 0; f < fs; ++f) {
        Index v = faceVoxel(m.g, d, side, f, c);
        bufC[f] = m.C[(size_t)v];
        bufL[f] = m.L[(size_t)v];
        bufR[f] = m.R[(size_t)v];
    }
}

// Relaxa o plano de borda (lado 'side' do eixo 'd') usando os dados recebidos do
// vizinho (gC,gL,gR), que sao o plano de borda OPOSTO dele, alinhado voxel a voxel.
// Para cada voxel de borda t, tenta estender o caminho que vem do vizinho; se for
// mais barato, atualiza os mapas e empilha t (vira semente da DIFT local).
// Devolve quantos voxels de borda melhoraram nesta face.
inline int relaxFace(Maps& m, const CostModel& cost, DialQueue& q, int d, int side,
                    const std::vector<Cost>& gC, const std::vector<int32_t>& gL,
                    const std::vector<Index>& gR) {
    int fs = faceSize(m.g, d);
    int improved = 0;
    int c[3];
    for (int f = 0; f < fs; ++f) {
        if (gC[f] >= COST_INF) continue;                  // vizinho sem caminho ali
        Index t = faceVoxel(m.g, d, side, f, c);
        // custo de estender ate t vindo do voxel-vizinho (custo gC[f], raiz gR[f]).
        if (tryRelax(m, cost, q, t, c[0], c[1], c[2], gC[f], gR[f], gL[f], PRED_BORDER))
            ++improved;
    }
    return improved;
}

} // namespace ift
