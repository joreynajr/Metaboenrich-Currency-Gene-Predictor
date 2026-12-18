"""Stoichiometry fix for the block score, boost step only.

Current:  score = sum x(substrates) - sum x(products)
Mean:     score = mean x(measured substrates) - mean x(measured products); a side with nothing measured counts 0.
          One-substrate, one-product reactions are unchanged; reactions with several metabolites on a side no
          longer gain from the count. No parameter.

Walk ranks are the stored avoid-walk ranks (beta 2); only the boost is recomputed (lambda 0.3 and 0.1). The steering
also sums x per side; testing the mean there needs new walks.

    python tools/side_mean.py

Writes results/side_mean/summary.md and per_unit.tsv.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import binomtest, rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
import blend_walk as bw                                  # noqa: E402

LAMS = (0.3, 0.1)


def gene_best(v, rev, genes, common):
    v = np.where(rev, np.abs(v), v)
    best = {}
    for k in np.flatnonzero(v > 1e-12):
        for e in genes[k]:
            best[e] = max(best.get(e, 0.0), v[k])
    return pd.Series({e: best.get(e, 0.0) for e in common})


def stats(r):
    r = pd.Series(r)
    return [int((r <= k).sum()) for k in (1, 10, 20, 50)] + [float(r.median())]


def main():
    os.chdir(ROOT)
    from signed_local import reaction_sides
    out = ROOT / "results/side_mean"; out.mkdir(parents=True, exist_ok=True)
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
    S = sp.csr_matrix((A > 0).astype(float)); P = sp.csr_matrix((A < 0).astype(float))
    multi = np.asarray((S.sum(axis=1) > 1) | (P.sum(axis=1) > 1)).ravel()
    rows = []
    for r in pu.itertuples():
        u = units[r.label]; x = bw.block_x(u)
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in common]
        xv = np.zeros(g.n); mv = np.zeros(g.n)
        for m, val in x.items():
            xv[m] = val
        mv[list(u["measured"])] = 1.0
        mv[list(x)] = 1.0
        ns, np_ = S @ mv, P @ mv
        ms = np.divide(S @ xv, ns, out=np.zeros_like(ns), where=ns > 0)
        mp = np.divide(P @ xv, np_, out=np.zeros_like(np_), where=np_ > 0)
        b = {"current": gene_best(A @ xv, rev, genes, common), "mean": gene_best(ms - mp, rev, genes, common)}
        pos = 1.0 - (av[f"{r.label}|avoid 2"].reindex(common).astype(float) - 1.0) / n
        row = {"label": r.label, "cluster": r.cluster,
               "causal b current": max(b["current"][e] for e in ce), "causal b mean": max(b["mean"][e] for e in ce),
               "genes with b changed": int((b["current"] - b["mean"]).abs().gt(1e-9).sum())}
        for name, bb in b.items():
            for lam in LAMS:
                s = pd.Series(rankdata(-(pos * (1 + lam * bb)).values, method="average"), index=common)
                row[f"{name} | l{lam:g}"] = min(s[e] for e in ce)
        rows.append(row)
        print(r.label, flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    chg = d[(d["causal b current"] - d["causal b mean"]).abs() > 1e-9]
    L = ["# Block score: sum vs mean per side (boost step only)", "",
         f"{len(d)} comparisons, {d.cluster.nunique()} studies, {n} genes. Walk: avoid walk beta 2 (stored ranks).",
         f"Reactions with several metabolites on a side: {int(multi.sum())} of {len(multi)}. Genes whose b changes, "
         f"median per comparison: {d['genes with b changed'].median():g}. Comparisons where the causal gene's b "
         f"changes: {len(chg)}.", ""]
    for lam in LAMS:
        base, new = d[f"current | l{lam:g}"], d[f"mean | l{lam:g}"]
        bt, wt = int((new < base).sum()), int((new > base).sum())
        cm = d.groupby("cluster")[[f"current | l{lam:g}", f"mean | l{lam:g}"]].median()
        cb = int((cm.iloc[:, 1] < cm.iloc[:, 0]).sum()); cw = int((cm.iloc[:, 1] > cm.iloc[:, 0]).sum())
        p = binomtest(bt, bt + wt).pvalue if bt + wt else 1.0
        L += [f"## lambda {lam:g}", "", "| score | top 1 | top 10 | top 20 | top 50 | median |", "|---|---|---|---|---|---|"]
        for nm, col in (("sum (current)", base), ("mean", new)):
            st = stats(col)
            L.append(f"| {nm} | {st[0]} | {st[1]} | {st[2]} | {st[3]} | {st[4]:g} |")
        L += ["", f"Mean vs sum: comparisons better / worse {bt} / {wt} (sign p {p:.2f}); studies better / worse "
              f"{cb} / {cw}.", ""]
    if len(chg):
        L += ["## Comparisons where the causal gene's b changes (lambda 0.3)", "",
              "| comparison | b sum | b mean | rank sum | rank mean |", "|---|---|---|---|---|"]
        for _, r in chg.iterrows():
            L.append(f"| {r['label']} | {r['causal b current']:.2f} | {r['causal b mean']:.2f} | "
                     f"{r['current | l0.3']:g} | {r['mean | l0.3']:g} |")
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
