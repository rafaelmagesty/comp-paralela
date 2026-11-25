// dial_queue.hpp
// -----------------------------------------------------------------------------
// Fila de prioridade por "baldes" (fila de Dial), o baseline citado na proposta.
//
// Para custos inteiros limitados a [0, Cmax], mantemos um vetor de baldes: o
// balde b guarda todos os nos cujo custo atual e b. Como a IFT e um Dijkstra com
// funcao de custo monotona, o custo do no removido nunca diminui ao longo da
// execucao; logo o "cursor" que varre os baldes so anda para frente e o custo
// amortizado de cada operacao e O(1). Isso da a IFT linear O(n + Cmax).
//
// Usamos remocao preguicosa (lazy): um no pode ser inserido mais de uma vez
// (quando seu custo cai). Quem consome a fila deve conferir, ao desempilhar, se
// o custo guardado ainda bate com o custo corrente do no; se nao, descarta.
// -----------------------------------------------------------------------------
#pragma once
#include <vector>
#include "grid.hpp"

namespace ift {

class DialQueue {
public:
    // cmax: maior custo finito possivel (numero de baldes = cmax + 1).
    explicit DialQueue(Cost cmax) { init(cmax); }

    void init(Cost cmax) {
        cmax_ = cmax;
        buckets_.assign((size_t)cmax_ + 1, {});
        cursor_ = 0;
        count_  = 0;
    }

    // Esvazia a fila reaproveitando a memoria dos baldes (sem realocar).
    // Se a fila ja esta vazia (caso comum: apos propagate), os baldes ja estao
    // vazios e basta zerar o cursor - evita varrer O(cmax) baldes a cada rodada
    // de fronteira (importante na EDT, onde cmax ~ soma dos dims^2).
    void clear() {
        if (count_ != 0)
            for (auto& b : buckets_) b.clear();
        cursor_ = 0;
        count_  = 0;
    }

    bool empty() const { return count_ == 0; }
    Index size() const { return count_; }

    // Insere o no 'node' no balde do custo 'c'.
    void push(Index node, Cost c) {
        if (c < 0) c = 0;
        if (c > cmax_) c = cmax_;            // seguranca: satura no ultimo balde
        buckets_[(size_t)c].push_back(node);
        if (c < cursor_) cursor_ = c;         // deixa o cursor recuar se um custo menor chegar (DIFT)
        ++count_;
    }

    // Remove e devolve um no de custo minimo. Pre-condicao: !empty().
    // O custo do no removido fica disponivel em lastCost(), para que o consumidor
    // descarte entradas obsoletas (cujo custo guardado nao bate mais com o atual).
    Index pop() {
        while (cursor_ <= cmax_ && buckets_[(size_t)cursor_].empty()) ++cursor_;
        last_cost_ = cursor_;
        Index node = buckets_[(size_t)cursor_].back();
        buckets_[(size_t)cursor_].pop_back();
        --count_;
        return node;
    }

    // Custo associado ao ultimo no devolvido por pop().
    Cost lastCost() const { return last_cost_; }

private:
    std::vector<std::vector<Index>> buckets_;
    Cost  cmax_      = 0;
    Cost  cursor_    = 0;   // menor custo que ainda pode conter nos
    Cost  last_cost_ = 0;   // custo do ultimo no removido
    Index count_     = 0;
};

} // namespace ift
