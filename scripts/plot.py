#!/usr/bin/env python3
"""plot.py - graficos e tabela-resumo a partir do CSV de scripts/run_all.sh.

Uso:  python3 scripts/plot.py results/all_XXXX.csv [pasta_saida]

Gera (padrao: results/plots/):
  strong_speedup.png   speedup (vs IFT sequencial) x P, com a reta ideal
  strong_efficiency.png
  weak_efficiency.png  T(P=1)/T(P), problema cresce com P
  rounds.png           rodadas de fronteira x P (watershed uniforme/concentrado, EDT, fatias)
  reproc.png           fracao de voxels reprocessados pela DIFT x P
  comm.png             volume de comunicacao x P: blocos vs fatias
  phases.png           tempo por fase (max entre processos) x P, watershed forte
  summary.md           tabela com as medianas de cada configuracao

Cada ponto e a MEDIANA das repeticoes. Sem dependencias alem de matplotlib.
"""
import csv
import os
import statistics
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Paleta categorica (ordem fixa) e tintas de texto/grade.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"

plt.rcParams.update({
    "figure.figsize": (6.4, 4.0), "figure.dpi": 150,
    "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "axes.titlecolor": TEXT,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
    "legend.frameon": False, "lines.linewidth": 2, "lines.markersize": 6,
})


def load(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            for k in ("P", "nx", "ny", "nz", "rounds", "nodes"):
                r[k] = int(r[k])
            for k in ("time_ms", "local_ms", "comm_ms", "dift_ms", "reduce_ms",
                      "reproc_frac", "work_imbalance", "comm_kib", "mem_mib"):
                r[k] = float(r[k])
            rows.append(r)
    return rows


def med(rows, key):
    return statistics.median(r[key] for r in rows)


def group(rows, **flt):
    """Filtra por igualdade e agrupa por P -> lista de linhas."""
    g = defaultdict(list)
    for r in rows:
        if all(r[k] == v for k, v in flt.items()):
            g[r["P"]].append(r)
    return dict(sorted(g.items()))


def seq_time(rows, op, nx, ny, nz, seedmode="uniform", source="synth"):
    s = [r for r in rows if r["decomp"] == "seq" and r["op"] == op and r["source"] == source
         and (r["nx"], r["ny"], r["nz"]) == (nx, ny, nz) and r["seedmode"] == seedmode]
    return med(s, "time_ms") if s else None


def line(ax, xs, ys, i, label):
    ax.plot(xs, ys, marker="o", color=SERIES[i], label=label,
            markeredgecolor="white", markeredgewidth=1.5)


def finish(fig, ax, title, xlabel, ylabel, out, ps=None):
    ax.set_title(title, loc="left", fontsize=11)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if ps:
        ax.set_xscale("log", base=2)
        ax.set_xticks(ps)
        ax.set_xticklabels([str(p) for p in ps])
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  ", out)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    rows = load(sys.argv[1])
    outdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(sys.argv[1]) or ".", "plots")
    os.makedirs(outdir, exist_ok=True)
    print("graficos em", outdir)

    ops = [op for op in ("watershed", "edt") if any(r["op"] == op and r["tag"] == "strong" for r in rows)]

    # --- escalabilidade forte -------------------------------------------------
    strong = {op: group(rows, tag="strong", op=op) for op in ops}
    allP = sorted({p for op in ops for p in strong[op]})
    if allP:
        fig, ax = plt.subplots()
        ax.plot(allP, allP, linestyle="--", color=MUTED, linewidth=1, label="ideal")
        fig2, ax2 = plt.subplots()
        for i, op in enumerate(ops):
            g = strong[op]
            r0 = next(iter(g.values()))[0]
            ts = seq_time(rows, op, r0["nx"], r0["ny"], r0["nz"])
            if ts is None:
                continue
            ps = list(g)
            sp = [ts / med(g[p], "time_ms") for p in ps]
            line(ax, ps, sp, i, f"{op} {r0['nx']}x{r0['ny']}x{r0['nz']}")
            line(ax2, ps, [s / p for s, p in zip(sp, ps)], i, op)
        finish(fig, ax, "Escalabilidade forte: speedup sobre a IFT sequencial",
               "processos (P)", "speedup", os.path.join(outdir, "strong_speedup.png"), allP)
        ax2.axhline(1.0, linestyle="--", color=MUTED, linewidth=1)
        finish(fig2, ax2, "Escalabilidade forte: eficiencia", "processos (P)",
               "eficiencia (speedup / P)", os.path.join(outdir, "strong_efficiency.png"), allP)

    # --- escalabilidade fraca -------------------------------------------------
    weak = {op: group(rows, tag="weak", op=op) for op in ("watershed", "edt")}
    weak = {op: g for op, g in weak.items() if g}
    if weak:
        fig, ax = plt.subplots()
        ax.axhline(1.0, linestyle="--", color=MUTED, linewidth=1, label="ideal")
        wp = sorted({p for g in weak.values() for p in g})
        for i, (op, g) in enumerate(weak.items()):
            if 1 not in g:
                continue
            t1 = med(g[1], "time_ms")
            line(ax, list(g), [t1 / med(g[p], "time_ms") for p in g], i, op)
        finish(fig, ax, "Escalabilidade fraca: T(1) / T(P)", "processos (P)",
               "eficiencia fraca", os.path.join(outdir, "weak_efficiency.png"), wp)

    # --- pontos de estudo: rodadas e reprocessamento --------------------------
    series = [
        ("watershed, sementes uniformes", dict(tag="strong", op="watershed")),
        ("watershed, sementes concentradas", dict(tag="seeds", op="watershed")),
        ("edt", dict(tag="strong", op="edt")),
        ("watershed, fatias 1D", dict(tag="decomp", op="watershed")),
    ]
    for key, fname, ylabel, title in (
            ("rounds", "rounds.png", "rodadas de fronteira", "Rodadas ate convergir"),
            ("reproc_frac", "reproc.png", "voxels reprocessados / tamanho da imagem",
             "Trabalho redundante da DIFT")):
        fig, ax = plt.subplots()
        ps_all = set()
        for i, (label, flt) in enumerate(series):
            g = group(rows, **flt)
            if not g:
                continue
            ps_all |= set(g)
            line(ax, list(g), [med(g[p], key) for p in g], i, label)
        if ps_all:
            finish(fig, ax, title, "processos (P)", ylabel, os.path.join(outdir, fname), sorted(ps_all))
        else:
            plt.close(fig)

    # --- comunicacao: blocos vs fatias ----------------------------------------
    fig, ax = plt.subplots()
    ps_all, i = set(), 0
    for op in ("watershed", "edt"):
        for tag, name in (("strong", "blocos"), ("decomp", "fatias")):
            g = group(rows, tag=tag, op=op)
            g = {p: v for p, v in g.items() if p > 1}
            if not g:
                continue
            ps_all |= set(g)
            line(ax, list(g), [med(g[p], "comm_kib") / 1024 for p in g], i, f"{op}, {name}")
            i += 1
    if ps_all:
        finish(fig, ax, "Volume total de comunicacao", "processos (P)", "MiB trocados (todas as rodadas)",
               os.path.join(outdir, "comm.png"), sorted(ps_all))
    else:
        plt.close(fig)

    # --- tempo por fase --------------------------------------------------------
    g = group(rows, tag="strong", op="watershed")
    if g:
        fig, ax = plt.subplots()
        for i, (k, name) in enumerate((("local_ms", "IFT local"), ("comm_ms", "troca de fronteira"),
                                       ("dift_ms", "DIFT"), ("reduce_ms", "Allreduce (inclui espera)"))):
            line(ax, list(g), [med(g[p], k) for p in g], i, name)
        finish(fig, ax, "Watershed, escalabilidade forte: tempo por fase (max entre processos)",
               "processos (P)", "ms", os.path.join(outdir, "phases.png"), list(g))

    # --- tabela resumo --------------------------------------------------------
    keyf = ("tag", "op", "source", "nx", "ny", "nz", "seedmode", "decomp", "P", "nodes")
    agg = defaultdict(list)
    for r in rows:
        agg[tuple(r[k] for k in keyf)].append(r)
    path = os.path.join(outdir, "summary.md")
    with open(path, "w") as f:
        f.write("| tag | op | fonte | dims | sementes | decomp | P | nos | tempo ms (mediana) | speedup | "
                "rodadas | reproc | desbal. | comm MiB | n |\n")
        f.write("|" + "---|" * 15 + "\n")
        for k, rs in sorted(agg.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][7], kv[0][8])):
            d = dict(zip(keyf, k))
            ts = seq_time(rows, d["op"], d["nx"], d["ny"], d["nz"], d["seedmode"], d["source"])
            t = med(rs, "time_ms")
            sp = f"{ts / t:.2f}" if ts and d["decomp"] != "seq" else "-"
            f.write(f"| {d['tag']} | {d['op']} | {d['source']} | {d['nx']}x{d['ny']}x{d['nz']} | {d['seedmode']} | "
                    f"{d['decomp']} | {d['P']} | {d['nodes']} | {t:.1f} | {sp} | {med(rs, 'rounds'):.0f} | "
                    f"{med(rs, 'reproc_frac'):.3f} | {med(rs, 'work_imbalance'):.2f} | "
                    f"{med(rs, 'comm_kib') / 1024:.2f} | {len(rs)} |\n")
    print("  ", path)


if __name__ == "__main__":
    main()
