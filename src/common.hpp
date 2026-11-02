// common.hpp
// -----------------------------------------------------------------------------
// Pequenos utilitarios compartilhados: checksum do mapa de custos (para verificar
// que a versao particionada bate com a sequencial), concordancia de rotulos e a
// montagem do CostModel global. Mantido separado para nao duplicar codigo entre
// o executavel sequencial, o driver MPI e os testes.
// -----------------------------------------------------------------------------
#pragma once
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <string>
#include "grid.hpp"
#include "ift.hpp"
#include "operators.hpp"

namespace ift {

// Converte texto -> operador.
inline Operator parseOperator(const std::string& s) {
    return (s == "edt" || s == "EDT") ? Operator::EDT : Operator::WATERSHED;
}

// Argumentos posicionais comuns aos executaveis:
//   <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed]   (opcoes "--x" vem depois)
struct Args {
    Operator op = Operator::WATERSHED;
    int nx = 0, ny = 0, nz = 1, nseeds = 8;
    uint64_t rngseed = 42;
};

// Requer argc >= 4. Posicionais opcionais sao ignorados se comecarem com '-'.
inline Args parseArgs(int argc, char** argv) {
    Args a;
    a.op = parseOperator(argv[1]);
    a.nx = std::atoi(argv[2]);
    a.ny = std::atoi(argv[3]);
    if (argc >= 5 && argv[4][0] != '-') a.nz = std::atoi(argv[4]);
    if (argc >= 6 && argv[5][0] != '-') a.nseeds = std::atoi(argv[5]);
    if (argc >= 7 && argv[6][0] != '-') a.rngseed = std::strtoull(argv[6], nullptr, 10);
    return a;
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

} // namespace ift
