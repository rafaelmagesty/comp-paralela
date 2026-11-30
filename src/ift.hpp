// ift.hpp
// -----------------------------------------------------------------------------
// Image Foresting Transform (IFT) sequencial, IFT diferencial (DIFT) e a
// primitiva de relaxacao usada tanto internamente quanto na correcao de
// fronteira da versao particionada (PIFT).
//
// Saidas da IFT (os "mapas", todos indexados pelo grid LOCAL/corrente):
//   C[t] -> custo do caminho otimo ate t
//   P[t] -> predecessor de t no caminho (indice LOCAL; ROOT ou FROM_BORDER)
//   L[t] -> rotulo (vem da raiz do caminho, i.e., da semente)
//   R[t] -> raiz do caminho (indice GLOBAL) - necessaria p/ EDT e p/ a fronteira
//
// Usamos uma propagacao "label-correcting" sobre a fila de Dial, com remocao
// preguicosa: um voxel pode ser inserido varias vezes (uma por melhoria de custo)
// e, ao ser removido, so e processado se o custo da entrada ainda bate com o custo
// corrente C[t]; entradas obsoletas sao descartadas. Para f "suave" (como fmax do
// watershed) isso coincide com o Dijkstra linear classico. Para f nao-suave (a
// EDT por distancia^2 na adjacencia de faces) o mesmo laco continua corrigindo ate
// o ponto-fixo. A grande vantagem: o resultado independe da ORDEM de processamento,
// logo a versao sequencial e a particionada convergem para o MESMO mapa de custos
// - que e o criterio de corretude da proposta.
// -----------------------------------------------------------------------------
#pragma once
#include <vector>
#include <cstdint>
#include <algorithm>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "operators.hpp"

namespace ift {

constexpr Index PRED_ROOT   = -1;  // o voxel e uma semente (raiz da arvore)
constexpr Index PRED_BORDER = -2;  // o caminho otimo entra pela fronteira (outra particao)

// Uma semente: um voxel inicial (coords locais) com rotulo e custo inicial h(s).
struct Seed {
    Index at;        // indice LOCAL do voxel-semente
    int32_t label;   // rotulo da semente
    Cost handicap;   // h(s): custo inicial (0 no watershed por marcadores e na EDT)
};

// Conjunto de mapas da IFT para um dominio (global, no caso sequencial;
// um bloco local, no caso MPI).
struct Maps {
    Grid g;
    std::vector<Cost>    C;      // custo
    std::vector<Index>   P;      // predecessor (local)
    std::vector<int32_t> L;      // rotulo
    std::vector<Index>   R;      // raiz (GLOBAL)

    void alloc(const Grid& grid) {
        g = grid;
        size_t n = (size_t)grid.size();
        C.assign(n, COST_INF);
        P.assign(n, PRED_ROOT);
        L.assign(n, -1);
        R.assign(n, -1);
    }

    void resetMaps() {
        std::fill(C.begin(), C.end(), COST_INF);
        std::fill(P.begin(), P.end(), PRED_ROOT);
        std::fill(L.begin(), L.end(), -1);
        std::fill(R.begin(), R.end(), -1);
    }
};

// ---------------------------------------------------------------------------
// Primitiva de relaxacao: tenta melhorar o custo do voxel LOCAL 'tloc' (coords
// locais tx,ty,tz) atraves de um caminho que chega com custo 'cs', raiz global
// 'rootg' e rotulo 'label'. Se o novo custo for estritamente menor, atualiza os
// mapas, empilha t e devolve true. E o UNICO ponto onde os mapas sao atualizados -
// serve tanto para a expansao interna quanto para a entrada de dados de outra
// particao (correcao de fronteira).
// ---------------------------------------------------------------------------
inline bool tryRelax(Maps& m, const CostModel& cost, DialQueue& q,
                     Index tloc, int tx, int ty, int tz,
                     Cost cs, Index rootg, int32_t label, Index pred) {
    Cost ct  = cost.extend(tloc, tx, ty, tz, cs, rootg);
    Cost cur = m.C[(size_t)tloc];
    // Desempate DETERMINISTICO e GLOBAL: minimiza lexicograficamente o par
    // (custo, indice global da raiz). O custo continua sendo a chave primaria, logo
    // o mapa de custos nao muda de valor; o indice da raiz so decide quem fica numa
    // regiao em caso de EMPATE de custo. Isso e crucial para a EDU/EDT (feuc, que
    // nao e "suave"): sem um criterio global, a raiz que vence um empate depende da
    // ORDEM de processamento, e essa escolha pode gerar custos estritamente menores
    // mais adiante - fazendo a versao sequencial e a particionada divergirem. Com o
    // desempate por indice de raiz, o ponto-fixo fica unico e independente da ordem,
    // garantindo que a PIFT reproduza EXATAMENTE o mapa de custos sequencial.
    // ATENCAO: o desempate so e usado na EDT. No watershed (fmax) o mapa de
    // custos otimo ja e UNICO (valor minimax), independente da ordem; e os
    // platos de fmax sao enormes em imagens reais - reabrir voxels em cada empate
    // fazia a IFT reprocessar cada voxel dezenas de vezes (56x num volume
    // 181x217x181). Com desigualdade estrita cada voxel e expandido ~1 vez; os
    // rotulos em empates podem variar, e por isso medimos concordancia.
    bool tieWin = cost.op == Operator::EDT && ct == cur && rootg < m.R[(size_t)tloc];
    if (ct < cur || tieWin) {
        m.C[(size_t)tloc] = ct;
        m.R[(size_t)tloc] = rootg;
        m.L[(size_t)tloc] = label;
        m.P[(size_t)tloc] = pred;
        q.push(tloc, ct);
        return true;
    }
    return false;
}

// ---------------------------------------------------------------------------
// Laco de propagacao: consome a fila (ja semeada) ate esvaziar. So processa a
// vizinhanca de um voxel quando a entrada removida ainda e valida (seu custo bate
// com C[t]); assim as entradas obsoletas sao ignoradas em O(1). Como so empilhamos
// voxels que de fato melhoraram, o trabalho e proporcional a regiao alterada -
// exatamente a propriedade que torna a DIFT barata na correcao de fronteira.
// Retorna quantas expansoes validas ocorreram (medida de trabalho/reprocessamento).
// ---------------------------------------------------------------------------
inline Index propagate(Maps& m, const CostModel& cost, DialQueue& q) {
    const Grid& g = m.g;
    Index nb[6]; int nc[6][3];
    Index processed = 0;
    while (!q.empty()) {
        Index s      = q.pop();
        Cost  centry = q.lastCost();
        if (centry != m.C[(size_t)s]) continue;   // entrada obsoleta -> descarta
        ++processed;
        int n = neighbors(g, s, nb, nc);
        Cost  cs    = m.C[(size_t)s];
        Index rootg = m.R[(size_t)s];
        int32_t lab = m.L[(size_t)s];
        for (int k = 0; k < n; ++k) {
            tryRelax(m, cost, q, nb[k], nc[k][0], nc[k][1], nc[k][2], cs, rootg, lab, s);
        }
    }
    return processed;
}

// ---------------------------------------------------------------------------
// IFT sequencial completa a partir de um conjunto de sementes (baseline).
// ---------------------------------------------------------------------------
// Retorna o numero de expansoes validas (trabalho da fase local).
inline Index iftRun(Maps& m, const CostModel& cost, DialQueue& q,
                    const std::vector<Seed>& seeds) {
    m.resetMaps();
    q.clear();
    for (const Seed& s : seeds) {
        int x, y, z; m.g.coord(s.at, x, y, z);
        m.C[(size_t)s.at] = s.handicap;
        m.L[(size_t)s.at] = s.label;
        m.R[(size_t)s.at] = cost.toGlobal(x, y, z);  // a raiz de uma semente e ela mesma (global)
        m.P[(size_t)s.at] = PRED_ROOT;
        q.push(s.at, s.handicap);
    }
    return propagate(m, cost, q);
}

} // namespace ift
