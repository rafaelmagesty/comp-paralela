// common.hpp
// -----------------------------------------------------------------------------
// Pequenos utilitarios compartilhados: checksum do mapa de custos (para verificar
// que a versao particionada bate com a sequencial), concordancia de rotulos e a
// montagem do CostModel global. Mantido separado para nao duplicar codigo entre
// o executavel sequencial, o driver MPI e os testes.
// -----------------------------------------------------------------------------
#pragma once
#include <cstdint>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include "grid.hpp"
#include "ift.hpp"
#include "operators.hpp"

namespace ift {

// Converte texto -> operador.
inline Operator parseOperator(const std::string& s) {
    return (s == "edt" || s == "EDT") ? Operator::EDT : Operator::WATERSHED;
}

// Monta o CostModel para um dominio. No caso GLOBAL, origin={0,0,0} e grad e a
// imagem inteira. No caso de um bloco MPI, passa-se a origem do bloco e o gradiente
// ja recortado para o bloco local.
inline CostModel makeCost(Operator op, const Grid& gglobal,
                         const int32_t* localGrad, Cost maxgrad,
                         int ox = 0, int oy = 0, int oz = 0) {
    CostModel cm;
    cm.op = op;
    cm.grad = localGrad;
    cm.maxgrad = maxgrad;
    cm.gglobal = gglobal;
    cm.ox = ox; cm.oy = oy; cm.oz = oz;
    return cm;
}

// Checksum simples (FNV-1a) sobre o mapa de custos. Dois mapas de custo iguais
// produzem o mesmo checksum - usado para a verificacao de corretude.
inline uint64_t costChecksum(const std::vector<Cost>& C) {
    uint64_t h = 1469598103934665603ULL;
    for (Cost c : C) {
        uint64_t v = (uint64_t)c;
        for (int b = 0; b < 8; ++b) {
            h ^= (v & 0xFF); h *= 1099511628211ULL; v >>= 8;
        }
    }
    return h;
}

// Fracao de voxels em que os rotulos coincidem entre dois mapas (concordancia).
// Empates de custo podem gerar florestas diferentes mas igualmente otimas, por
// isso mede-se concordancia de rotulos em vez de exigir igualdade.
inline double labelAgreement(const std::vector<int32_t>& A, const std::vector<int32_t>& B) {
    if (A.size() != B.size() || A.empty()) return 0.0;
    size_t eq = 0;
    for (size_t i = 0; i < A.size(); ++i) if (A[i] == B[i]) ++eq;
    return (double)eq / (double)A.size();
}

// ---------------------------------------------------------------------------
// EDT EXATA (Felzenszwalb & Huttenlocher, separavel, O(n)) - referencia para medir
// o erro da IFT-EDT. Com adjacencia de faces a IFT-EDT e APROXIMADA e o ponto
// fixo depende da ordem de processamento: a versao sequencial e a particionada
// podem diferir em poucos voxels (ambas aproximacoes validas). Por isso a EDT e
// avaliada contra esta referencia exata, e nao so contra o sequencial.
// ---------------------------------------------------------------------------
inline void edt1d(const std::vector<Cost>& f, std::vector<Cost>& d, int n,
                  std::vector<int>& v, std::vector<double>& z) {
    int k = -1;
    for (int q = 0; q < n; ++q) {
        if (f[q] >= COST_INF) continue;
        double s = 0;
        while (k >= 0) {
            int p = v[k];
            s = ((double)(f[q] + (Cost)q*q) - (double)(f[p] + (Cost)p*p)) / (2.0 * (q - p));
            if (s <= z[k]) --k; else break;
        }
        if (k < 0) { k = 0; v[0] = q; z[0] = -1e300; z[1] = 1e300; continue; }
        ++k; v[k] = q; z[k] = s; z[k+1] = 1e300;
    }
    if (k < 0) { for (int q = 0; q < n; ++q) d[q] = COST_INF; return; }
    int j = 0;
    for (int q = 0; q < n; ++q) {
        while (z[j+1] < q) ++j;
        Cost dq = (Cost)(q - v[j]);
        d[q] = dq*dq + f[v[j]];
    }
}

inline std::vector<Cost> exactSquaredEDT(const Grid& g, const std::vector<Seed>& seeds) {
    std::vector<Cost> D((size_t)g.size(), COST_INF);
    for (const Seed& s : seeds) D[(size_t)s.at] = 0;
    int nmax = std::max(g.dims[0], std::max(g.dims[1], g.dims[2]));
    std::vector<Cost> f(nmax), d(nmax);
    std::vector<int> v(nmax);
    std::vector<double> z(nmax + 1);
    for (int ax = 0; ax < 3; ++ax) {
        int n = g.dims[ax];
        if (n == 1) continue;
        Index st = g.stride(ax);
        for (Index base = 0; base < g.size(); ++base) {
            int c[3]; g.coord(base, c[0], c[1], c[2]);
            if (c[ax] != 0) continue;                 // so o inicio de cada linha
            for (int i = 0; i < n; ++i) f[i] = D[(size_t)(base + i*st)];
            edt1d(f, d, n, v, z);
            for (int i = 0; i < n; ++i) D[(size_t)(base + i*st)] = d[i];
        }
    }
    return D;
}

// Quantos voxels de C diferem da referencia exata E e o maior erro em distancia.
struct EdtError { long long wrong = 0; double maxErr = 0; };
inline EdtError edtError(const std::vector<Cost>& C, const std::vector<Cost>& E) {
    EdtError e;
    for (size_t i = 0; i < C.size(); ++i)
        if (C[i] != E[i]) {
            ++e.wrong;
            e.maxErr = std::max(e.maxErr, std::sqrt((double)C[i]) - std::sqrt((double)E[i]));
        }
    return e;
}

// Criterio da EDT particionada: como a IFT-EDT sequencial tambem e aproximada, a
// referencia e a EDT EXATA. Aceita-se a versao paralela se ela nao for
// significativamente MENOS precisa que a sequencial: no maximo 0,1% dos voxels a
// mais errados e erro maximo no maximo 0,5 voxel maior. Um bug de verdade (ex.:
// fronteira nao propagada) gera erros de muitos voxels em regioes grandes.
// (Comparar so seq x paralela falhava com 16 fatias no BrainWeb: 0,11% de
// diferenca, mas a paralela estava MAIS proxima da exata.)
inline bool edtAcceptable(const EdtError& seq, const EdtError& par, Index nvox) {
    return par.wrong <= seq.wrong + (long long)(1e-3 * (double)nvox)
        && par.maxErr <= seq.maxErr + 0.5;
}

} // namespace ift
