// problem.hpp
// -----------------------------------------------------------------------------
// Opcoes de linha de comando e construcao do PROBLEMA (grade, gradiente e
// sementes), compartilhadas pelo executavel sequencial, pelo driver MPI e pelos
// testes. Assim o baseline e a versao paralela resolvem exatamente a mesma
// instancia, o que torna a comparacao de mapas de custo valida.
//
// Uso comum:
//   <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed]
//     [--seeds uniform|cluster]   distribuicao das sementes sinteticas
//     [--input arquivo.raw]       volume real (ex.: BrainWeb, raw byte)
//     [--bytes 1|2]               bytes por voxel do --input (padrao 1)
//     [--decomp block|slab]       (so MPI) blocos 2D/3D ou fatias 1D
//     [--verify]                  (so MPI) compara com a IFT sequencial
//     [--csv]                     imprime cabecalho + linha CSV com as metricas
//     [--hosts]                   (so MPI) lista em que no cada processo rodou
//     [--tag texto]               rotulo livre gravado na coluna 'tag' do CSV
//     [--dump prefixo]            grava imagens: custo, rotulos, entrada (fatia central)
// -----------------------------------------------------------------------------
#pragma once
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include "grid.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "synth.hpp"
#include "brainweb.hpp"

namespace ift {

struct Options {
    Operator op = Operator::WATERSHED;
    int nx = 0, ny = 0, nz = 1;
    int nseeds = 8;
    uint64_t rngseed = 42;
    std::string seedMode = "uniform";   // uniform | cluster
    std::string input;                  // volume RAW (vazio = sintetico)
    int bytes = 1;
    std::string decomp = "block";       // block | slab
    bool verify = false;
    bool csv = false;
    bool hosts = false;
    std::string tag = "-";
    std::string dump;
};

inline const char* opName(Operator op) { return op == Operator::EDT ? "edt" : "watershed"; }

inline const char* usageText() {
    return "<watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] "
           "[--seeds uniform|cluster] [--input f.raw] [--bytes 1|2] "
           "[--decomp block|slab] [--verify] [--csv] [--hosts] [--tag t] [--dump pfx]";
}

// Devolve false (com mensagem em err) se os argumentos forem invalidos.
inline bool parseOptions(int argc, char** argv, Options& o, std::string& err) {
    std::vector<std::string> pos;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&](std::string& dst) {
            if (i + 1 >= argc) { err = a + " requer um valor"; return false; }
            dst = argv[++i]; return true;
        };
        std::string tmp;
        if      (a == "--verify") o.verify = true;
        else if (a == "--csv")    o.csv = true;
        else if (a == "--hosts")  o.hosts = true;
        else if (a == "--seeds")  { if (!val(o.seedMode)) return false; }
        else if (a == "--input")  { if (!val(o.input)) return false; }
        else if (a == "--decomp") { if (!val(o.decomp)) return false; }
        else if (a == "--tag")    { if (!val(o.tag)) return false; }
        else if (a == "--dump")   { if (!val(o.dump)) return false; }
        else if (a == "--bytes")  { if (!val(tmp)) return false; o.bytes = std::atoi(tmp.c_str()); }
        else if (a.rfind("--", 0) == 0) { err = "opcao desconhecida: " + a; return false; }
        else pos.push_back(a);
    }
    if (pos.size() < 3) { err = "faltam argumentos"; return false; }
    if (pos[0] == "edt" || pos[0] == "EDT") o.op = Operator::EDT;
    else if (pos[0] == "watershed") o.op = Operator::WATERSHED;
    else { err = "operador invalido: " + pos[0]; return false; }
    o.nx = std::atoi(pos[1].c_str());
    o.ny = std::atoi(pos[2].c_str());
    if (pos.size() > 3) o.nz = std::atoi(pos[3].c_str());
    if (pos.size() > 4) o.nseeds = std::atoi(pos[4].c_str());
    if (pos.size() > 5) o.rngseed = std::strtoull(pos[5].c_str(), nullptr, 10);
    if (o.nx < 1 || o.ny < 1 || o.nz < 1) { err = "dimensoes invalidas"; return false; }
    if (o.nseeds < 1) { err = "nseeds deve ser >= 1"; return false; }
    if (o.seedMode != "uniform" && o.seedMode != "cluster") { err = "--seeds uniform|cluster"; return false; }
    if (o.decomp != "block" && o.decomp != "slab") { err = "--decomp block|slab"; return false; }
    if (o.bytes != 1 && o.bytes != 2) { err = "--bytes 1|2"; return false; }
    return true;
}

// Instancia completa (global) do problema.
struct Problem {
    Grid g;
    std::vector<int32_t> grad;   // vazio na EDT
    Cost maxgrad = 0;
    std::vector<Seed> seeds;     // indices GLOBAIS
    std::string source;          // "synth" ou nome do arquivo
};

inline bool buildProblem(const Options& o, Problem& p, std::string& err) {
    p.g = Grid(o.nx, o.ny, o.nz);
    bool cluster = (o.seedMode == "cluster");
    if (o.input.empty()) {
        p.source = "synth";
        // Watershed: imagem de celulas com UMA semente no centro de cada celula. No
        // modo cluster a imagem e a mesma, mas os marcadores ficam todos no canto.
        std::vector<Seed> centers = buildSeeds(p.g, o.nseeds, o.rngseed);
        if (o.op == Operator::WATERSHED) {
            p.grad = buildCellGradient(p.g, centers, o.rngseed);
            p.maxgrad = 255;
        }
        p.seeds = cluster ? buildSeedsCluster(p.g, o.nseeds, o.rngseed) : centers;
        return true;
    }
    std::vector<int32_t> img;
    if (!readRawVolume(o.input, p.g, o.bytes, img, err)) return false;
    size_t slash = o.input.find_last_of('/');
    p.source = (slash == std::string::npos) ? o.input : o.input.substr(slash + 1);
    if (o.op == Operator::WATERSHED) {
        p.grad = morphGradient(p.g, img);
        p.maxgrad = 255;
        p.seeds = latticeMarkers(p.g, img, o.nseeds, cluster);
    } else {
        // limiar do fundo: 1/3 do Otsu (Otsu separa tecido claro de escuro, nao
        // fundo de cabeca; ver boundarySeeds)
        p.seeds = boundarySeeds(p.g, img, std::max(1, otsuThreshold(img) / 3));
    }
    if (p.seeds.empty()) { err = "nenhuma semente gerada para o volume"; return false; }
    return true;
}

// Cabecalho do CSV (mesmas colunas no seq e no MPI; o seq preenche P=1).
inline const char* csvHeader() {
    return "tag,op,source,nx,ny,nz,nseeds,seedmode,decomp,P,nodes,pdim,"
           "time_ms,local_ms,comm_ms,dift_ms,reduce_ms,rounds,reproc_frac,"
           "work_imbalance,comm_kib,msgs,mem_mib,verify,label_agree,setup_ms";
}

} // namespace ift
