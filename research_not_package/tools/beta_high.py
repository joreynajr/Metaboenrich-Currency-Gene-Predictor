"""Avoid steering at larger beta, with the boost, on the current (D46) block score.

Walks are rerun for beta in {0, 2, 3, 5, 10} with metaboenrich.blend.steered_prep (side means over measured
metabolites, exponent clipped at +-10), capped at 12 reactions as the stored runs; then boost with
lambda 0.3 and 0.1 on the D46 gene block score. Leave-one-study-out pick over beta at each lambda.

    python tools/beta_high.py [--workers 6]

Writes results/beta_high/: ranks.tsv.gz, per_unit.tsv, summary.md.
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
import blend_walk as bw                                  # noqa: E402

BETAS = (0.0, 2.0, 3.0, 5.0, 10.0)
LAMS = (0.3, 0.1)


def _ranks(s, common):
    s = s.reindex(common).astype(float)
    return pd.Series(rankdata(s.fillna(np.inf).values, method="average"), index=common)


def run(args):
    from metaboenrich.blend import steered_prep
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    label, common = args
    W = bw._W
    model, g, ws, ev, u = W["model"], W["graph"], W["ws"], W["ev"], W["units"][label]
    src, tgt, phi, ground = u["sources"], u["targets"], u["phi"], u["ground"]
    ground = [m for m in (ground or []) if m not in set(src) | set(tgt)]
    absorbers = tgt if tgt else (ground if src else [])
    out = {}
    if not src or not (tgt or ground):
        for b in BETAS:
            out[f"walk {b:g}"] = pd.Series(np.nan, index=common).pipe(_ranks, common)
        print(label, "no walk", flush=True)
        return label, out
    x = bw.block_x(u)
    for b in BETAS:
        prep = steered_prep(g, list(absorbers), x, b, ws, measured=u["measured"])
        res = absorbing_walk(g, src, tgt, phi, kappa=None, ground=ground, horizon=bw.CAP, prep=prep)
        rxn = reaction_table(node_table(g, res), g, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
        out[f"walk {b:g}"] = _ranks(ev.gene_ranks(rxn, rxn.final_score)[0], common)
    print(label, flush=True)
    return label, out


def stats(r):
    r = pd.Series(r)
    return [int((r <= k).sum()) for k in (1, 10, 20, 50)] + [float(r.median())]


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--workers", type=int, default=6)
    args = a.parse_args(argv)
    os.chdir(ROOT)
    from metaboenrich.blend import gene_block, reaction_sides
    out = ROOT / "results/beta_high"; out.mkdir(parents=True, exist_ok=True)
    U = ROOT / "results/reafect_bench/units"
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    n = len(common)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    with ProcessPoolExecutor(args.workers, initializer=bw._init) as ex:
        res = dict(ex.map(run, [(lab, common) for lab in pu.label]))
    bw._init()
    g, units = bw._W["graph"], bw._W["units"]
    sides = reaction_sides(g)
    shared, rows = {}, []
    for r in pu.itertuples():
        u = units[r.label]
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in common]
        b = gene_block(bw.block_x(u), sides, g, common, measured=u["measured"])
        row = {"label": r.label, "cluster": r.cluster}
        for c, s in res[r.label].items():
            shared[f"{r.label}|{c}"] = s
            row[c] = min(s[e] for e in ce)
            pos = 1.0 - (s - 1.0) / n
            for lam in LAMS:
                bs = pd.Series(rankdata(-(pos * (1 + lam * b)).values, method="average"), index=common)
                row[f"{c} + boost {lam:g}"] = min(bs[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    L = ["# Avoid steering at larger beta (D46 block score)", "",
         f"{len(d)} comparisons, {d.cluster.nunique()} studies, {n} genes; walk capped at 12 reactions. "
         "Judged on the test set.", "",
         "| beta | walk only | + boost lambda 0.3 | + boost lambda 0.1 |", "|---|---|---|---|"]
    fmt = lambda c: "{} / {} / {:g}".format(*[stats(d[c])[i] for i in (0, 1, 4)])
    for bt in BETAS:
        L.append(f"| {bt:g} | {fmt(f'walk {bt:g}')} | {fmt(f'walk {bt:g} + boost 0.3')} | "
                 f"{fmt(f'walk {bt:g} + boost 0.1')} |")
    L += ["", "Cells: top 1 / top 10 / median rank of the causal gene.", ""]
    for lam in LAMS:
        cols = [f"walk {bt:g} + boost {lam:g}" for bt in BETAS if bt > 0]
        pk = bw.loco(d, cols)
        d[f"LOCO beta, boost {lam:g}"] = [d.loc[k, pk[c]] for k, c in zip(d.index, d.cluster)]
        st = stats(d[f"LOCO beta, boost {lam:g}"])
        L.append(f"lambda {lam:g}: leave-one-study-out over beta > 0 picks {pd.Series(pk).value_counts().to_dict()}; "
                 f"top 1/10/20/50 {'/'.join(map(str, st[:4]))}, median {st[4]:g}.")
    L.append("")
    base = d["walk 2 + boost 0.3"]
    for bt in BETAS:
        if bt == 2.0:
            continue
        col = d[f"walk {bt:g} + boost 0.3"]
        w, l_ = int((col < base).sum()), int((col > base).sum())
        p = binomtest(w, w + l_).pvalue if w + l_ else 1.0
        L.append(f"beta {bt:g} vs beta 2 (boost 0.3): better / worse {w} / {l_}, sign p {p:.2f}")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
