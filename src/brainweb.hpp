// brainweb.hpp
// -----------------------------------------------------------------------------
// Entrada real: volumes de RM simulada do BrainWeb (ou qualquer volume RAW sem
// cabecalho, 8 ou 16 bits, x variando mais rapido).
//
// No site do BrainWeb, escolha "file format: raw byte" e "compression: none": o
// arquivo resultante tem 181x217x181 voxels uint8 (1 mm), exatamente o que
// readRawVolume espera.
//
// A partir da intensidade I construimos:
//   * Watershed: gradiente morfologico (max - min na vizinhanca de faces),
//     reescalado para 0..255, e marcadores numa grade regular, cada um rotulado
//     pela faixa de intensidade (fundo/LCR/MC/MB, aproximadamente) onde cai.
//   * EDT: limiar de Otsu + preenchimento a partir da borda do volume separam o
//     fundo EXTERNO da cabeca; as sementes sao a superficie externa da cabeca, e a
//     IFT calcula a distancia^2 de cada voxel ate ela.
// -----------------------------------------------------------------------------
#pragma once
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include "grid.hpp"
#include "ift.hpp"
#include "synth.hpp"

namespace ift {

// Le um volume RAW sem cabecalho (bytes = 1 ou 2, little-endian) e reescala para
// 0..255. Falha se o tamanho do arquivo nao bater com nx*ny*nz*bytes.
inline bool readRawVolume(const std::string& path, const Grid& g, int bytes,
                          std::vector<int32_t>& out, std::string& err) {
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) { err = "nao abriu " + path; return false; }
    std::fseek(fp, 0, SEEK_END);
    long fsz = std::ftell(fp);
    std::fseek(fp, 0, SEEK_SET);
    long want = (long)g.size() * bytes;
    if (fsz != want) {
        std::fclose(fp);
        char b[256];
        std::snprintf(b, sizeof b, "%s tem %ld bytes, esperado %ld (%dx%dx%d x %d B)",
                      path.c_str(), fsz, want, g.dims[0], g.dims[1], g.dims[2], bytes);
        err = b; return false;
    }
    std::vector<uint8_t> raw((size_t)want);
    size_t rd = std::fread(raw.data(), 1, raw.size(), fp);
    std::fclose(fp);
    if ((long)rd != want) { err = "leitura incompleta"; return false; }
    out.resize((size_t)g.size());
    if (bytes == 1) {
        for (size_t i = 0; i < out.size(); ++i) out[i] = raw[i];
    } else {
        int mx = 1;
        for (size_t i = 0; i < out.size(); ++i) {
            int v = raw[2*i] | (raw[2*i+1] << 8);
            out[i] = v; mx = std::max(mx, v);
        }
        for (auto& v : out) v = (int32_t)((int64_t)v * 255 / mx);
    }
    return true;
}

// Gradiente morfologico na vizinhanca de faces, reescalado para 0..255.
inline std::vector<int32_t> morphGradient(const Grid& g, const std::vector<int32_t>& img) {
    std::vector<int32_t> grad((size_t)g.size());
    Index nb[6]; int nc[6][3];
    int mx = 1;
    for (Index i = 0; i < g.size(); ++i) {
        int lo = img[(size_t)i], hi = lo;
        int n = neighbors(g, i, nb, nc);
        for (int k = 0; k < n; ++k) {
            int v = img[(size_t)nb[k]];
            lo = std::min(lo, v); hi = std::max(hi, v);
        }
        grad[(size_t)i] = hi - lo;
        mx = std::max(mx, hi - lo);
    }
    for (auto& v : grad) v = v * 255 / mx;
    return grad;
}

// Limiar de Otsu sobre um histograma 0..255.
inline int otsuThreshold(const std::vector<int32_t>& img) {
    std::vector<double> h(256, 0.0);
    for (int v : img) h[std::min(255, std::max(0, v))] += 1.0;
    double tot = (double)img.size(), sum = 0;
    for (int i = 0; i < 256; ++i) sum += i * h[i];
    double sB = 0, wB = 0, best = -1; int thr = 0;
    for (int t = 0; t < 256; ++t) {
        wB += h[t]; if (wB == 0) continue;
        double wF = tot - wB; if (wF == 0) break;
        sB += t * h[t];
        double mB = sB / wB, mF = (sum - sB) / wF;
        double between = wB * wF * (mB - mF) * (mB - mF);
        if (between > best) { best = between; thr = t; }
    }
    return thr;
}

// Marcadores do watershed numa grade regular com ~nseeds pontos. Em modo
// "cluster" a grade fica restrita a caixa do canto (1/2 de cada eixo).
// Rotulo = faixa de intensidade (1..4).
inline std::vector<Seed> latticeMarkers(const Grid& g, const std::vector<int32_t>& img,
                                        int nseeds, bool cluster) {
    int box[3];
    for (int d = 0; d < 3; ++d) box[d] = cluster ? std::max(1, g.dims[d] / 2) : g.dims[d];
    double vol = (double)box[0] * box[1] * box[2];
    int step = std::max(1, (int)std::floor(std::pow(vol / std::max(1, nseeds), 1.0 / g.ndim)));
    std::vector<Seed> seeds;
    for (int z = (g.ndim == 3 ? step / 2 : 0); z < box[2]; z += (g.ndim == 3 ? step : 1))
    for (int y = step / 2; y < box[1]; y += step)
    for (int x = step / 2; x < box[0]; x += step) {
        Index i = g.idx(x, y, z);
        int32_t lab = 1 + std::min(3, img[(size_t)i] / 64);
        seeds.push_back(Seed{ i, lab, (Cost)0 });
    }
    return seeds;
}

// Sementes da EDT: a superficie EXTERNA da cabeca.
// "Fora" = voxels escuros (I < thr) conectados a borda da FATIA axial (busca em
// largura 2D, fatia por fatia). Detalhes que importam no T1 do BrainWeb:
//   * o osso do cranio e o liquor sao tao escuros quanto o fundo, so o couro
//     cabeludo e claro; um limiar alto (Otsu = 62) abre falhas no couro cabeludo e
//     o "fora" vaza para dentro da cabeca. Por isso thr e baixo (ver buildProblem);
//   * em 3D o volume corta o pescoco na fatia z = 0, e uma busca 3D entraria na
//     cabeca por baixo. Fatia a fatia, o couro cabeludo fecha um anel em cada uma.
// Sementes = voxels de fora com algum vizinho (6-viz.) de dentro.
inline std::vector<Seed> boundarySeeds(const Grid& g, const std::vector<int32_t>& img, int thr) {
    std::vector<uint8_t> outside((size_t)g.size(), 0);
    std::vector<Index> stack;
    const int W = g.dims[0], H = g.dims[1];
    for (int z = 0; z < g.dims[2]; ++z) {
        auto seedPx = [&](int x, int y) {
            Index i = g.idx(x, y, z);
            if (!outside[(size_t)i] && img[(size_t)i] < thr) { outside[(size_t)i] = 1; stack.push_back(i); }
        };
        for (int x = 0; x < W; ++x) { seedPx(x, 0); seedPx(x, H - 1); }
        for (int y = 0; y < H; ++y) { seedPx(0, y); seedPx(W - 1, y); }
        while (!stack.empty()) {
            Index i = stack.back(); stack.pop_back();
            int x, y, zz; g.coord(i, x, y, zz);
            const int dx[4] = {-1, 1, 0, 0}, dy[4] = {0, 0, -1, 1};
            for (int k = 0; k < 4; ++k) {
                int nx = x + dx[k], ny = y + dy[k];
                if (nx < 0 || ny < 0 || nx >= W || ny >= H) continue;
                seedPx(nx, ny);
            }
        }
    }
    std::vector<Seed> seeds;
    Index nb[6]; int nc[6][3];
    for (Index i = 0; i < g.size(); ++i) {
        if (!outside[(size_t)i]) continue;
        int n = neighbors(g, i, nb, nc);
        for (int k = 0; k < n; ++k)
            if (!outside[(size_t)nb[k]]) { seeds.push_back(Seed{ i, 1, (Cost)0 }); break; }
    }
    return seeds;
}

} // namespace ift
