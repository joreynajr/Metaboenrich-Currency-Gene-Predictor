"""Two fixed (untuned) changes to the block score, tested alone and together, boost step only.

alpha: each metabolite's block value is divided by its reaction count, x_m / d_m (alpha = 1; 0.5 shown as a
       sensitivity check). A change at a metabolite in many reactions is split among them.
half:  a reversible reaction takes 0.5 * |block| instead of |block|: its direction is unknown, so its evidence is
       split evenly between the loss- and gain-of-function readings.

Walk ranks are the stored avoid-walk ranks (beta 2); only the boost is recomputed (lambda 0.3, the default, and 0.1).
Alpha would also change the walk's steering; that needs new walks and is not tested here.

    python tools/alpha_halfcredit.py

Writes results/alpha_halfcredit/summary.md and per_unit.tsv.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
import blend_walk as bw                                  # noqa: E402

VARIANTS = {"current": (0.0, 1.0), "alpha 1": (1.0, 1.0), "half": (0.0, 0.5), "alpha 1 + half": (1.0, 0.5),
            "alpha 0.5": (0.5, 1.0), "alpha 0.5 + half": (0.5, 0.5)}
LAMS = (0.3, 0.1)


def scores(A, rev, genes, x, deg, alpha, rw, common):
    """Per gene: best block score and whether that best reaction is reversible."""
    xv = np.zeros(A.shape[1])
    for m, v in x.items():
        xv[m] = v / deg[m] ** alpha if deg[m] else 0.0
    v = A @ xv
    v = np.where(rev, rw * np.abs(v), v)
    best, brev = {}, {}
    for k in np.flatnonzero(v > 1e-12):
        for e in genes[k]:
            if v[k] > best.get(e, 0.0):
                best[e], brev[e] = v[k], bool(rev[k])
    return pd.Series({e: best.get(e, 0.0) for e in common}), brev


def stats(r):
    r = pd.Series(r)
    return [int((r <= k).sum()) for k in (1, 10, 20, 50)] + [float(r.median())]


def main():
    os.chdir(ROOT)
    from signed_local import reaction_sides
    out = ROOT / "results/alpha_halfcredit"; out.mkdir(parents=True, exist_ok=True)
    U = ROOT / "results/reafect_bench/units"
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    n = len(common)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    av = pd.read_csv(ROOT / "results/avoid_walk/ranks.tsv.gz", sep="\t", index_col=0)
    bw._init()
    g, units = bw._W["graph"], bw._W["units"]
    A, rev, genes = bw.block_tables(g, reaction_sides(g), common)
    deg = np.asarray((A != 0).sum(axis=0)).ravel()                 # reactions per metabolite node
    rows = []
    for r in pu.itertuples():
        u = units[r.label]; x = bw.block_x(u)
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in common]
        pos = 1.0 - (av[f"{r.label}|avoid 2"].reindex(common).astype(float) - 1.0) / n
        row = {"label": r.label, "cluster": r.cluster}
        for name, (al, rw) in VARIANTS.items():
            b, brev = scores(A, rev, genes, x, deg, al, rw, common)
            if name == "current":
                c = [e for e in ce if b[e] > 0]
                row["causal best rxn"] = ("none" if not c else
                                          "reversible" if all(brev[e] for e in c) else "irreversible")
            for lam in LAMS:
                s = pd.Series(rankdata(-(pos * (1 + lam * b)).values, method="average"), index=common)
                row[f"{name} | l{lam:g}"] = min(s[e] for e in ce)
        rows.append(row)
        print(r.label, flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    L = ["# Alpha (hub split) and half credit (reversible reactions): boost step only", "",
         f"{len(d)} comparisons, {d.cluster.nunique()} studies, {n} genes. Walk: avoid walk beta 2 (stored ranks). "
         "No parameter tuned: alpha 1 and half = 0.5 are fixed by principle; alpha 0.5 is a sensitivity check.", "",
         "Causal gene's best block reaction (current score): " +
         ", ".join(f"{k} {v}" for k, v in d["causal best rxn"].value_counts().items()), ""]
    for lam in LAMS:
        base = d[f"current | l{lam:g}"]
        L += [f"## lambda {lam:g}", "", "| score | top 1 | top 10 | top 20 | top 50 | median | better / worse vs current |"
              " sign p | clusters better / worse |", "|---|---|---|---|---|---|---|---|---|"]
        for name in VARIANTS:
            col = d[f"{name} | l{lam:g}"]
            st = stats(col)
            bt, wt = int((col < base).sum()), int((col > base).sum())
            cm = d.groupby("cluster")[[f"current | l{lam:g}", f"{name} | l{lam:g}"]].median()
            cb = int((cm.iloc[:, 1] < cm.iloc[:, 0]).sum()); cw = int((cm.iloc[:, 1] > cm.iloc[:, 0]).sum())
            p = binomtest(bt, bt + wt).pvalue if bt + wt else 1.0
            L.append(f"| {name} | {st[0]} | {st[1]} | {st[2]} | {st[3]} | {st[4]:g} | {bt} / {wt} | {p:.2f} | "
                     f"{cb} / {cw} |")
        L.append("")
    L += ["## Rank changes by causal reaction type (lambda 0.3, median rank)", "",
          "| causal best rxn | n | " + " | ".join(VARIANTS) + " |", "|---|---|" + "---|" * len(VARIANTS)]
    for t, gdf in d.groupby("causal best rxn"):
        L.append(f"| {t} | {len(gdf)} | " + " | ".join(f"{gdf[f'{v} | l0.3'].median():g}" for v in VARIANTS) + " |")
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
