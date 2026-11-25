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
//   <prefixo>_labels.ppm  rotulos coloridos (watershed: as regioes segmentadas;
//                         EDT: celulas de Voronoi das sementes)
// Abra com qualquer visualizador (GIMP, Visual Studio Code com extensao, eog...)
// ou converta: `convert x.pgm x.png` (ImageMagick).
// ---------------------------------------------------------------------------
inline bool writePPM(const std::string& path, int w, int h, const std::vector<uint8_t>& rgb) {
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    std::fprintf(fp, "P6\n%d %d\n255\n", w, h);
    std::fwrite(rgb.data(), 1, rgb.size(), fp);
    std::fclose(fp);
    return true;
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
        uint32_t x = (uint32_t)L[off + i] * 2654435761u;      // cor pseudoaleatoria fixa por rotulo
        rgb[3*i] = 60 + (x >> 8) % 180; rgb[3*i+1] = 60 + (x >> 16) % 180; rgb[3*i+2] = 60 + (x >> 24) % 180;
        if (L[off + i] < 0) rgb[3*i] = rgb[3*i+1] = rgb[3*i+2] = 0;
    }
    ok &= writePPM(prefix + "_labels.ppm", w, h, rgb);
    return ok;
}

} // namespace ift
