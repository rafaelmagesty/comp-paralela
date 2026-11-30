#!/usr/bin/env python3
"""to_png.py - converte as imagens de --dump (.pgm/.ppm) para .png.

Uso:
  python3 scripts/to_png.py                 # converte tudo em out/
  python3 scripts/to_png.py pasta arq.pgm   # pastas e/ou arquivos

So biblioteca padrao (zlib): nao precisa de ImageMagick nem Pillow. O .png fica
ao lado do original e abre no VS Code (clique no arquivo) ou no Windows.
"""
import os
import struct
import sys
import zlib


def read_pnm(path):
    data = open(path, "rb").read()
    fields, pos = [], 0
    while len(fields) < 4:                      # magic, largura, altura, maxval
        while data[pos:pos + 1].isspace():
            pos += 1
        if data[pos:pos + 1] == b"#":           # comentario
            pos = data.index(b"\n", pos) + 1
            continue
        end = pos
        while not data[end:end + 1].isspace():
            end += 1
        fields.append(data[pos:end])
        pos = end
    pos += 1                                    # um espaco antes dos pixels
    magic, w, h, maxval = fields[0], int(fields[1]), int(fields[2]), int(fields[3])
    if magic not in (b"P5", b"P6") or maxval != 255:
        raise ValueError(f"{path}: formato nao suportado ({magic!r}, maxval {maxval})")
    ch = 1 if magic == b"P5" else 3
    return w, h, ch, data[pos:pos + w * h * ch]


def write_png(path, w, h, ch, pixels):
    def chunk(tag, body):
        return struct.pack(">I", len(body)) + tag + body + struct.pack(">I", zlib.crc32(tag + body))
    row = w * ch
    raw = b"".join(b"\x00" + pixels[y * row:(y + 1) * row] for y in range(h))
    color = 0 if ch == 1 else 2                 # 0 = cinza, 2 = RGB
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n")
        f.write(chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, color, 0, 0, 0)))
        f.write(chunk(b"IDAT", zlib.compress(raw, 6)))
        f.write(chunk(b"IEND", b""))


def main():
    targets = sys.argv[1:] or ["out"]
    files = []
    for t in targets:
        if os.path.isdir(t):
            files += [os.path.join(t, n) for n in sorted(os.listdir(t)) if n.endswith((".pgm", ".ppm"))]
        else:
            files.append(t)
    if not files:
        print("nenhum .pgm/.ppm encontrado em", " ".join(targets))
        return 1
    for src in files:
        dst = os.path.splitext(src)[0] + ".png"
        write_png(dst, *read_pnm(src))
        print(dst)
    return 0


if __name__ == "__main__":
    sys.exit(main())
