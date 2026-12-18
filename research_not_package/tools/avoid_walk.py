"""Block-avoiding walk: walkers steer away from blocked reactions; genes scored on traffic or on traffic lost.

Block score as D38 N1 (x = +|log2FC| significant increase, -|log2FC| significant decrease, 0 otherwise; a reaction
direction scores x entering minus x leaving). At a metabolite, a walker picks the next reaction direction with
weight exp(-beta * score) (clipped at +-10), so directions showing the block pattern are disfavoured: a blocked
enzyme passes less flux. Walk capped at 12 reactions, sources = increased, as D41. Rules fixed before running,
beta = 0.5, 1, 2:
- avoid: genes ranked on the steered walk's traffic, as usual (expected to demote the blocked enzyme).
- loss: run the plain capped walk (beta = 0) and the steered walk; a reaction scores the traffic it loses,
  conductivity and bottleneck each max(0, plain - steered); final score = mean percentile of the two among
  reactions with a loss; a gene takes its best reaction.
Beta picked by leave-one-cluster-out (lowest mean log2 cluster-median rank on the other clusters). Compared with
the cluster sign test against the capped walk, boost 0.3 (D44) and Reafect. Judged on the test set.

    python tools/avoid_walk.py [--workers 6]

Writes results/avoid_walk/: ranks.tsv.gz, per_unit.tsv, summary.md.
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
import blend_walk as bw                                  # noqa: E402
from signed_walk import paired                           # noqa: E402

BETAS = (0.5, 1.0, 2.0)


def _ranks(s, common):
    s = s.reindex(common).astype(float)
    return pd.Series(rankdata(s.fillna(np.inf).values, method="average"), index=common)


def run(args):
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    label, common = args
    W = bw._W
    model, g, ws, ev, u = W["model"], W["graph"], W["ws"], W["ev"], W["units"][label]
    src, tgt, phi, ground = u["sources"], u["targets"], u["phi"], u["ground"]
    ground = [m for m in (ground or []) if m not in set(src) | set(tgt)]
    absorbers = tgt if tgt else (ground if src else [])
    out = {}
    if not src or not (tgt or ground):                         # as the stored cap-12 walk: no walk, all tied
        for b in BETAS:
            out[f"avoid {b:g}"] = out[f"loss {b:g}"] = pd.Series(np.nan, index=common).pipe(_ranks, common)
        print(label, "no walk", flush=True)
        return label, out
    x = bw.block_x(u)
    ends = set(src) | set(tgt)

    def walk(beta):
        prep = bw.guided_prep(g, ws, list(absorbers), x, -beta)
        res = absorbing_walk(g, src, tgt, phi, kappa=None, ground=ground, horizon=bw.CAP, prep=prep)
        return node_table(g, res)

    n0 = walk(0.0)
    for b in BETAS:
        nb = walk(b)
        rxn = reaction_table(nb, g, model, ends, ["conductivity", "bottleneck"])
        out[f"avoid {b:g}"] = _ranks(ev.gene_ranks(rxn, rxn.final_score)[0], common)
        nl = n0.copy()
        nl["conductivity"] = np.clip(n0.conductivity - nb.conductivity, 0, None)
        nl["bottleneck"] = np.clip(n0.bottleneck - nb.bottleneck, 0, None)
        rxn = reaction_table(nl, g, model, ends, ["conductivity", "bottleneck"])
        out[f"loss {b:g}"] = _ranks(ev.gene_ranks(rxn, rxn.final_score)[0], common)
    print(label, flush=True)
    return label, out


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/avoid_walk"))
    a.add_argument("--workers", type=int, default=6)
    a.add_argument("--only", nargs="*")
    args = a.parse_args(argv)
    os.chdir(ROOT)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    U = Path(args.units)
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    if args.only:
        pu = pu[pu.label.isin(args.only)]
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    n = len(common)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    blend = pd.read_csv(ROOT / "results/blend_walk/per_unit.tsv", sep="\t").set_index("label")
    with ProcessPoolExecutor(args.workers, initializer=bw._init) as ex:
        res = dict(ex.map(run, [(lab, common) for lab in pu.label]))
    shared, rows = {}, []
    for r in pu.itertuples():
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in common]
        row = {"label": r.label, "cluster": r.cluster, "causal_genes": r.causal_genes,
               "cap12": blend.loc[r.label, "cap12"], "boost 0.3": blend.loc[r.label, "boost 0.3"],
               "Reafect": r.reafect_common_rank}
        for c, s in res[r.label].items():
            shared[f"{r.label}|{c}"] = s
            row[c] = min(s[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    fams = {f: [f"{f} {b:g}" for b in BETAS] for f in ("avoid", "loss")}
    picks = {}
    for f, cs in fams.items():
        pk = bw.loco(d, cs)
        picks[f] = pd.Series(pk).value_counts().to_dict()
        d[f"{f} LOCO"] = [d.loc[k, pk[c]] for k, c in zip(d.index, d.cluster)]
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    show = ["cap12", *fams["avoid"], "avoid LOCO", *fams["loss"], "loss LOCO", "boost 0.3", "Reafect"]
    L = ["# MetaboCatalyst: block-avoiding walk", "",
         f"{len(d)} comparisons, {d.cluster.nunique()} studies, shared list of {n} genes; lower rank is better. "
         "Judged on the test set.", "",
         "| method | top 1 | top 10 | top 20 | top 50 | median |", "|---|---|---|---|---|---|"]
    for c in show:
        L.append(f"| {c} | " + " | ".join(str(int((d[c] <= k).sum())) for k in (1, 10, 20, 50)) + f" | {d[c].median():g} |")
    L += ["", f"Leave-one-cluster-out picks (clusters): {picks}", "",
          "| A vs B | comparisons A better / worse / tied | clusters A better / worse | p |", "|---|---|---|---|"]
    for f in fams:
        for o in ("cap12", "boost 0.3", "Reafect"):
            w, l, t, cw, cl, p = paired(d, f"{f} LOCO", o)
            L.append(f"| {f} LOCO vs {o} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
