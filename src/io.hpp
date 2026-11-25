// io.hpp
// -----------------------------------------------------------------------------
// Entrada/saida simples e autossuficiente:
//   * PGM (P5) para imagens 2D (visualizaveis em qualquer editor);
//   * RAW com cabecalho de texto para volumes 3D;
//   * escrita dos mapas de custo/rotulo normalizados como imagem p/ inspecao.
// -----------------------------------------------------------------------------
#pragma once
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include <filesystem>
#include <algorithm>
#include "grid.hpp"
#include "ift.hpp"
#include <cstdlib>

namespace ift {

// Grava um canal 2D (valores 0..255) como PGM binario (P5).
inline bool writePGM(const std::string& path, const Grid& g,
                     const std::vector<uint8_t>& data) {
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    std::fprintf(fp, "P5\n%d %d\n255\n", g.dims[0], g.dims[1]);
    std::fwrite(data.data(), 1, data.size(), fp);
    std::fclose(fp);
    return true;
}

// Grava um volume 3D int32 como RAW: uma linha de cabecalho "RAW nx ny nz" + dados.
inline bool writeRAW(const std::string& path, const Grid& g,
                     const std::vector<int32_t>& data) {
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    std::fprintf(fp, "RAW %d %d %d\n", g.dims[0], g.dims[1], g.dims[2]);
    std::fwrite(data.data(), sizeof(int32_t), data.size(), fp);
    std::fclose(fp);
    return true;
}

// Le um volume RAW escrito por writeRAW.
inline bool readRAW(const std::string& path, Grid& g, std::vector<int32_t>& data) {
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) return false;
    int nx, ny, nz;
    if (std::fscanf(fp, "RAW %d %d %d\n", &nx, &ny, &nz) != 3) { std::fclose(fp); return false; }
    g = Grid(nx, ny, nz);
    data.resize((size_t)g.size());
    size_t rd = std::fread(data.data(), sizeof(int32_t), data.size(), fp);
    std::fclose(fp);
    return rd == data.size();
}

// Normaliza um mapa de custos para 0..255 e grava como PGM (apenas para dados 2D).
inline bool dumpCostPGM(const std::string& path, const Maps& m) {
    if (m.g.ndim != 2) return false;
    Cost mx = 1;
    for (Cost c : m.C) if (c < COST_INF && c > mx) mx = c;
    std::vector<uint8_t> img(m.C.size());
    for (size_t i = 0; i < m.C.size(); ++i) {
        Cost c = m.C[i];
        img[i] = (c >= COST_INF) ? 255 : (uint8_t)(c * 255 / mx);
    }
    return writePGM(path, m.g, img);
}

// ---------------------------------------------------------------------------
// Imagens para INSPECAO VISUAL (2D inteiro, ou a fatia central z = nz/2 em 3D):
//   <prefixo>_input.pgm   gradiente de entrada (watershed)
//   <prefixo>_cost.pgm    mapa de custos (escuro = barato; EDT: perto da semente)
//   <prefixo>_seeds.ppm   entrada com as sementes marcadas (cor = rotulo)
//   <prefixo>_labels.ppm  rotulos coloridos (watershed: as regioes segmentadas;
//                         EDT: celulas de Voronoi das sementes)
// Para ver: `python3 scripts/to_png.py` converte tudo em out/ para PNG.
// ---------------------------------------------------------------------------
inline bool writePPM(const std::string& path, int w, int h, const std::vector<uint8_t>& rgb) {
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    std::fprintf(fp, "P6\n%d %d\n255\n", w, h);
    std::fwrite(rgb.data(), 1, rgb.size(), fp);
    std::fclose(fp);
    return true;
}

// Cor fixa de um rotulo (a mesma em _labels e _seeds, para casar semente e regiao).
inline void labelColor(int32_t lab, uint8_t out[3]) {
    if (lab < 0) { out[0] = out[1] = out[2] = 0; return; }
    uint32_t x = (uint32_t)lab * 2654435761u;
    out[0] = 60 + (x >> 8) % 180; out[1] = 60 + (x >> 16) % 180; out[2] = 60 + (x >> 24) % 180;
}

// <prefixo>_seeds.ppm: a entrada (ou fundo preto, na EDT) com as sementes da
// fatia desenhadas na cor do seu rotulo, com contorno preto. Em 3D entram as
// sementes a ate 'band' fatias do plano central. Com muitas sementes (ex.: a
// superficie da cabeca na EDT do BrainWeb) cada uma vira um unico pixel.
inline bool dumpSeeds(const std::string& prefix, const Grid& g, const std::vector<Seed>& seeds,
                      const std::vector<int32_t>& grad) {
    int w = g.dims[0], h = g.dims[1], zc = g.dims[2] / 2;
    int band = (g.ndim == 3) ? std::max(2, g.dims[2] / 16) : 0;
    size_t n = (size_t)w * h;
    Index off = (Index)zc * w * h;
    std::vector<uint8_t> rgb(3 * n, 0);
    if (!grad.empty())
        for (size_t i = 0; i < n; ++i) {
            uint8_t v = (uint8_t)std::min(255, std::max(0, grad[off + i]) * 3 / 4);  // escurece p/ destacar
            rgb[3*i] = rgb[3*i+1] = rgb[3*i+2] = v;
        }
    int r = (seeds.size() > 2000) ? 0 : std::max(2, std::min(w, h) / 64);
    auto put = [&](int x, int y, const uint8_t c[3]) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        uint8_t* p = &rgb[3 * ((size_t)y * w + x)];
        p[0] = c[0]; p[1] = c[1]; p[2] = c[2];
    };
    const uint8_t black[3] = {0, 0, 0};
    for (const Seed& sd : seeds) {
        int x, y, z; g.coord(sd.at, x, y, z);
        if (std::abs(z - zc) > band) continue;
        uint8_t c[3]; labelColor(sd.label, c);
        for (int dy = -r - 1; dy <= r + 1; ++dy)
            for (int dx = -r - 1; dx <= r + 1; ++dx) {
                int d2 = dx*dx + dy*dy;
                if (d2 <= r*r) put(x + dx, y + dy, c);
                else if (r > 0 && d2 <= (r+1)*(r+1)) put(x + dx, y + dy, black);
            }
    }
    return writePPM(prefix + "_seeds.ppm", w, h, rgb);
}

inline bool dumpSlices(const std::string& prefix, const Grid& g, const std::vector<Cost>& C,
                       const std::vector<int32_t>& L, const std::vector<int32_t>& grad) {
    size_t slash = prefix.find_last_of('/');
    if (slash != std::string::npos && slash > 0)
        { std::error_code ec; std::filesystem::create_directories(prefix.substr(0, slash), ec); }
    int w = g.dims[0], h = g.dims[1], z = g.dims[2] / 2;
    Grid g2(w, h, 1);
    size_t n = (size_t)w * h;
    Index off = (Index)z * w * h;
    bool ok = true;
    if (!grad.empty()) {
        std::vector<uint8_t> img(n);
        for (size_t i = 0; i < n; ++i) img[i] = (uint8_t)std::min(255, std::max(0, grad[off + i]));
        ok &= writePGM(prefix + "_input.pgm", g2, img);
    }
    Cost mx = 1;
    for (size_t i = 0; i < n; ++i) if (C[off + i] < COST_INF) mx = std::max(mx, C[off + i]);
    std::vector<uint8_t> img(n);
    for (size_t i = 0; i < n; ++i) {
        Cost c = C[off + i];
        img[i] = (c >= COST_INF) ? 255 : (uint8_t)(c * 255 / mx);
    }
    ok &= writePGM(prefix + "_cost.pgm", g2, img);
    std::vector<uint8_t> rgb(3 * n);
    for (size_t i = 0; i < n; ++i) {
        labelColor(L[off + i], &rgb[3*i]);
    }
    ok &= writePPM(prefix + "_labels.ppm", w, h, rgb);
    return ok;
}

} // namespace ift
