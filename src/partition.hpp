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

// Registro trocado na fronteira: custo, raiz (global) e rotulo de um voxel de
// borda. Enviar os tres campos num unico registro reduz as mensagens por face de
// 3 para 1 (importante em rede real, onde a latencia por mensagem domina para
// faces pequenas). No MPI ele vira um tipo derivado (MPI_Type_create_struct).
struct BorderRec {
    Cost    c;
    Index   r;
    int32_t l;
    int32_t pad_;   // alinhamento explicito (sizeof == 24)
};

// Empacota o plano de borda (lado 'side' do eixo 'd') no buffer de envio.
inline void packFace(const Maps& m, int d, int side, std::vector<BorderRec>& buf) {
    int fs = faceSize(m.g, d);
    buf.resize(fs);
    int c[3];
    for (int f = 0; f < fs; ++f) {
        Index v = faceVoxel(m.g, d, side, f, c);
        buf[f] = BorderRec{ m.C[(size_t)v], m.R[(size_t)v], m.L[(size_t)v], 0 };
    }
}

// Relaxa o plano de borda (lado 'side' do eixo 'd') usando o plano OPOSTO recebido
// do vizinho, alinhado voxel a voxel. Cada voxel de borda que recebe um caminho
// mais barato e atualizado e empilhado (vira semente da DIFT local).
// Devolve quantos voxels de borda melhoraram nesta face.
inline int relaxFace(Maps& m, const CostModel& cost, DialQueue& q, int d, int side,
                     const std::vector<BorderRec>& in) {
    int fs = faceSize(m.g, d);
    int improved = 0;
    int c[3];
    for (int f = 0; f < fs; ++f) {
        if (in[f].c >= COST_INF) continue;                // vizinho sem caminho ali
        Index t = faceVoxel(m.g, d, side, f, c);
        if (tryRelax(m, cost, q, t, c[0], c[1], c[2], in[f].c, in[f].r, in[f].l, PRED_BORDER))
            ++improved;
    }
    return improved;
}

// Grade de processos para decomposicao em FATIAS (1D): todos os processos ao longo
// do eixo mais lento (z em 3D, y em 2D). As faces trocadas sao planos contiguos na
// memoria, mas cada uma e do tamanho de um corte inteiro da imagem.
inline void slabProcGrid(int nproc, int ndim, int pdim[3]) {
    pdim[0] = pdim[1] = pdim[2] = 1;
    pdim[ndim - 1] = nproc;
}

// Confere se a grade de processos cabe na imagem (nenhum bloco vazio).
inline bool procGridFits(const Grid& gg, const int pdim[3]) {
    for (int d = 0; d < 3; ++d) if (pdim[d] > gg.dims[d]) return false;
    return true;
}

} // namespace ift
