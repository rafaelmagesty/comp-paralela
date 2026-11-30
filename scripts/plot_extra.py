#!/usr/bin/env python3
"""plot_extra.py - graficos dos experimentos complementares.

Uso:  python3 scripts/plot_extra.py [pasta_results]      (padrao: results/)

Le (os que existirem):
  all_p64.csv            run_all.sh com P = 1..64 (strong, weak, placement, seq)
  extra.csv              nseeds, placement P=8/16, big (512^3)
  nodes.csv              mesmo P em 2 nos
  weak_slab.csv          escalabilidade fraca com fatias (1 cubo 128^3 por processo)
  weak_true.csv          idem, com densidade de sementes constante por processo
  placement_socket.csv   1 no alternando os 2 sockets
Gera em <pasta>/plots/:
  nseeds.png       eficiencia e fracao reprocessada x numero de sementes (P=16, 64)
  nodes.png        tempo x numero de nos para P fixo (watershed e EDT)
  weak_shape.png   eficiencia fraca: blocos vs fatias vs fatias com sementes por processo
  end_to_end.png   speedup so da IFT vs ponta a ponta (com preparo), forte 256^3
  big.png          speedup forte 256^3 vs 512^3
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot import load, med, line, finish, plt, SERIES, MUTED  # noqa: E402


def opt(path):
    if not os.path.exists(path):
        return []
    rows = load(path)
    for r in rows:
        r["nseeds"] = int(r["nseeds"])
        r["setup_ms"] = float(r.get("setup_ms") or 0)
    return rows


def pick(rows, **flt):
    return [r for r in rows if all(r[k] == v for k, v in flt.items())]


def by(rows, key):
    out = {}
    for r in rows:
        out.setdefault(r[key], []).append(r)
    return dict(sorted(out.items()))


def seq(rows, op, dims, seedmode="uniform", nseeds=None):
    s = [r for r in rows if r["decomp"] == "seq" and r["op"] == op and r["seedmode"] == seedmode
         and (r["nx"], r["ny"], r["nz"]) == dims and (nseeds is None or r["nseeds"] == nseeds)]
    return (med(s, "time_ms"), med(s, "setup_ms")) if s else None


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "results"
    out = os.path.join(d, "plots")
    os.makedirs(out, exist_ok=True)
    allr = opt(os.path.join(d, "all_p64.csv"))
    extra = opt(os.path.join(d, "extra.csv"))
    nodes = opt(os.path.join(d, "nodes.csv"))
    wslab = opt(os.path.join(d, "weak_slab.csv"))
    sock = opt(os.path.join(d, "placement_socket.csv"))
    wtrue = opt(os.path.join(d, "weak_true.csv"))
    C = (256, 256, 256)

    # 1. numero de sementes
    ns = pick(extra, tag="nseeds")
    if ns:
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 3.8))
        seeds = sorted({r["nseeds"] for r in ns})
        for i, p in enumerate((16, 64)):
            eff, rep = [], []
            for s in seeds:
                b = seq(extra, "watershed", C, nseeds=s)
                rr = pick(ns, P=p, nseeds=s)
                eff.append(b[0] / med(rr, "time_ms") / p)
                rep.append(med(rr, "reproc_frac"))
            line(a1, seeds, eff, i, f"P = {p}")
            line(a2, seeds, rep, i, f"P = {p}")
        for a, yl in ((a1, "eficiencia (speedup / P)"), (a2, "fracao reprocessada")):
            a.set_xscale("log", base=2); a.set_xticks(seeds); a.set_xticklabels(seeds)
            a.set_xlabel("numero de sementes"); a.set_ylabel(yl); a.legend()
        a1.set_title("Watershed 256³: mais sementes, melhor escala", loc="left", fontsize=11)
        fig.tight_layout(); fig.savefig(os.path.join(out, "nseeds.png")); plt.close(fig)
        print("  ", os.path.join(out, "nseeds.png"))

    # 2. numero de nos, P fixo
    if nodes:
        fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.8))
        for a, op in zip(axs, ("watershed", "edt")):
            for i, p in enumerate((4, 8, 16, 32)):
                xs, ys = [], []
                one = pick(allr + extra, tag="placement", op=op, P=p)
                if one: xs.append(1); ys.append(med(one, "time_ms") / 1000)
                two = pick(nodes, op=op, P=p)
                if two: xs.append(2); ys.append(med(two, "time_ms") / 1000)
                four = pick(allr, tag="strong", op=op, P=p)
                if four: xs.append(4); ys.append(med(four, "time_ms") / 1000)
                if xs: line(a, xs, ys, i, f"P = {p}")
            a.set_xticks([1, 2, 4]); a.set_xlabel("nos"); a.set_ylabel("tempo da IFT (s)")
            a.set_title(f"{op} 256³: mesmo P, mais nos", loc="left", fontsize=11); a.legend()
        fig.tight_layout(); fig.savefig(os.path.join(out, "nodes.png")); plt.close(fig)
        print("  ", os.path.join(out, "nodes.png"))

    # 3. fraca: blocos vs fatias
    wb = pick(allr, tag="weak")
    if wb:
        ps_all = [1, 2, 4, 8, 16, 32, 64]
        fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.8), sharey=True)
        for a, op in zip(axs, ("watershed", "edt")):
            for i, (lab, rows) in enumerate((("blocos, sementes fixas", wb),
                                             ("fatias, sementes fixas", wslab),
                                             ("fatias, sementes por processo", wtrue))):
                g = by(pick(rows, op=op), "P")
                if not g or 1 not in g: continue
                t1 = med(g[1], "time_ms")
                ps = list(g)
                line(a, ps, [t1 / med(g[p], "time_ms") for p in ps], i, lab)
            a.axhline(1.0, color=MUTED, ls="--", lw=1, label="ideal")
            a.set_xscale("log", base=2); a.set_xticks(ps_all); a.set_xticklabels(ps_all)
            a.set_xlabel("processos (P)"); a.set_title(f"{op}: fraca, T(1) / T(P)", loc="left", fontsize=11)
            a.legend(loc="lower left", fontsize=8)
        axs[0].set_ylabel("eficiencia fraca")
        fig.tight_layout(); fig.savefig(os.path.join(out, "weak_shape.png")); plt.close(fig)
        print("  ", os.path.join(out, "weak_shape.png"))

    # 4. ponta a ponta
    st = pick(allr, tag="strong")
    if st:
        fig, ax = plt.subplots()
        ps = sorted({r["P"] for r in st})
        i = 0
        for op in ("watershed", "edt"):
            b = seq(allr, op, C)
            g = by(pick(st, op=op), "P")
            line(ax, ps, [b[0] / med(g[p], "time_ms") for p in ps], i, f"{op}: so a IFT"); i += 1
            line(ax, ps, [(b[0] + b[1]) / (med(g[p], "time_ms") + med(g[p], "setup_ms")) for p in ps],
                 i, f"{op}: ponta a ponta"); i += 1
        ax.plot(ps, ps, color=MUTED, ls="--", lw=1, label="ideal")
        finish(fig, ax, "Forte 256³: IFT vs ponta a ponta (com preparo no rank 0)",
               "processos (P)", "speedup", os.path.join(out, "end_to_end.png"), ps)

    # 5. 256^3 vs 512^3
    bg = pick(extra, tag="big")
    if bg and st:
        fig, ax = plt.subplots()
        i = 0
        for op in ("edt", "watershed"):
            for dims, rows, tag in ((C, allr, "strong"), ((512, 512, 512), extra, "big")):
                b = seq(rows, op, dims)
                g = by(pick(rows, tag=tag, op=op), "P")
                if not b or not g: continue
                ps = list(g)
                line(ax, ps, [b[0] / med(g[p], "time_ms") for p in ps], i, f"{op} {dims[0]}³"); i += 1
        ideal = [1, 2, 4, 8, 16, 32, 64]
        ax.plot(ideal, ideal, color=MUTED, ls="--", lw=1, label="ideal")
        finish(fig, ax, "Forte: 256³ vs 512³", "processos (P)", "speedup",
               os.path.join(out, "big.png"), [1, 2, 4, 8, 16, 32, 64])

    if sock:
        print("   (placement_socket.csv lido; tabela no RESULT_DISCUSSION.md)")


if __name__ == "__main__":
    main()
