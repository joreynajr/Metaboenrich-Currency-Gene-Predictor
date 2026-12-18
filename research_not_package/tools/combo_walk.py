"""Block-steered walk plus boost, and the steered walk with sources = decreased, both block polarities.

Block score as D38 N1 (loss-of-function polarity, LoF): x = +|log2FC| significant increase, -|log2FC| significant
decrease, 0 otherwise; a reaction scores substrate-side x minus product-side x in its allowed direction (reversible:
absolute value); a gene takes its best reaction. Gain-of-function polarity (GoF): the same with x negated (product up
/ substrate down). Steering as tools/avoid_walk.py: at a metabolite a walker picks the next reaction direction with
weight exp(-b * LoF score of that direction) ("avoid LoF") or exp(+b * ...) ("avoid GoF"), b = 0.5, 1, 2. Walk
capped at 12 reactions. Boost (D44): (1 - (walk rank - 1) / n) * (1 + 0.3 * block score). Rules fixed before
running:
A. sources = increased: boost (LoF block) on the avoid-LoF walk ranks stored in results/avoid_walk.
B. sources = decreased (targets = increased; ground absorbs if none increased): plain walk, avoid-LoF and avoid-GoF
   walks; each alone, + boost with the LoF block and + boost with the GoF block.
b picked per family by leave-one-cluster-out. Compared with the cluster sign test against the capped walk
(sources = increased), boost 0.3 (D44) and Reafect. The 4 gain-of-function comparisons are listed separately.
Judged on the test set.

    python tools/combo_walk.py [--workers 6]

Writes results/combo_walk/: ranks.tsv.gz, per_unit.tsv, summary.md.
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

BS = (0.5, 1.0, 2.0)
LAM = 0.3
STEER = {"plain": [0.0], "avoid LoF": [-b for b in BS], "avoid GoF": list(BS)}   # guided_prep beta


def _ranks(s, common):
    s = s.reindex(common).astype(float)
    return pd.Series(rankdata(s.fillna(np.inf).values, method="average"), index=common)


def run_dn(args):
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    label, common = args
    W = bw._W
    model, g, ws, ev, u = W["model"], W["graph"], W["ws"], W["ev"], W["units"][label]
    up, dn, phi, ground = u["sources"], u["targets"], u["phi"], u["ground"]
    src, tgt = dn, up
    ground = [m for m in (ground or []) if m not in set(src) | set(tgt)]
    absorbers = tgt if tgt else (ground if src else [])
    x = bw.block_x(u)
    out = {}
    for fam, betas in STEER.items():
        for beta in betas:
            key = f"dn {fam}" + ("" if fam == "plain" else f" {abs(beta):g}")
            if not src or not absorbers:
                out[key] = _ranks(pd.Series(np.nan, index=common), common)
                continue
            prep = bw.guided_prep(g, ws, list(absorbers), x, beta)
            res = absorbing_walk(g, src, tgt, phi, kappa=None, ground=ground, horizon=bw.CAP, prep=prep)
            rxn = reaction_table(node_table(g, res), g, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
            out[key] = _ranks(ev.gene_ranks(rxn, rxn.final_score)[0], common)
    print(label, flush=True)
    return label, out


def boost(rank, blk, n):
    return pd.Series(rankdata(-((1.0 - (rank - 1.0) / n) * (1 + LAM * blk)).values, method="average"),
                     index=rank.index)


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/combo_walk"))
    a.add_argument("--workers", type=int, default=6)
    a.add_argument("--only", nargs="*")
    args = a.parse_args(argv)
    os.chdir(ROOT)
    from signed_local import reaction_sides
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
    av = pd.read_csv(ROOT / "results/avoid_walk/ranks.tsv.gz", sep="\t", index_col=0)
    bw._init()
    g, units = bw._W["graph"], bw._W["units"]
    A, rev, genes = bw.block_tables(g, reaction_sides(g), common)
    with ProcessPoolExecutor(args.workers, initializer=bw._init) as ex:
        dn = dict(ex.map(run_dn, [(lab, common) for lab in pu.label]))
    shared, rows = {}, []
    for r in pu.itertuples():
        x = bw.block_x(units[r.label])
        lof = bw.block_scores(A, rev, genes, x, common)
        gof = bw.block_scores(A, rev, genes, {m: -v for m, v in x.items()}, common)
        cols = {}
        for b in BS:
            cols[f"up avoid LoF {b:g} + boost LoF"] = boost(av[f"{r.label}|avoid {b:g}"].reindex(common), lof, n)
        for k, s in dn[r.label].items():
            cols[k] = s
            cols[f"{k} + boost LoF"] = boost(s, lof, n)
            cols[f"{k} + boost GoF"] = boost(s, gof, n)
        ce = [e for e in (ens.get(s_) for s_ in r.causal_genes.split(";")) if e in common]
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation, "causal_genes": r.causal_genes,
               "cap12": blend.loc[r.label, "cap12"], "boost 0.3": blend.loc[r.label, "boost 0.3"],
               "Reafect": r.reafect_common_rank}
        for c, s in cols.items():
            shared[f"{r.label}|{c}"] = s
            row[c] = min(s[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    fams = {"up avoid LoF + boost LoF": [f"up avoid LoF {b:g} + boost LoF" for b in BS]}
    for fam in ("avoid LoF", "avoid GoF"):
        for suf in ("", " + boost LoF", " + boost GoF"):
            fams[f"dn {fam}{suf}"] = [f"dn {fam} {b:g}{suf}" for b in BS]
    picks = {}
    for f, cs in fams.items():
        pk = bw.loco(d, cs)
        picks[f] = pd.Series(pk).value_counts().to_dict()
        d[f"{f} LOCO"] = [d.loc[k, pk[c]] for k, c in zip(d.index, d.cluster)]
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    head = ["cap12", "boost 0.3", "Reafect", "up avoid LoF + boost LoF LOCO",
            "dn plain", "dn plain + boost LoF", "dn plain + boost GoF",
            *[f"{f} LOCO" for f in fams if f.startswith("dn")]]
    L = ["# MetaboCatalyst: steered walk + boost; sources = decreased with both block polarities", "",
         f"{len(d)} comparisons, {d.cluster.nunique()} studies, shared list of {n} genes; lower rank is better. "
         "Judged on the test set. LoF = substrate up / product down; GoF = the reverse.", "",
         "| method | top 1 | top 10 | top 20 | top 50 | median |", "|---|---|---|---|---|---|"]
    for c in head:
        L.append(f"| {c} | " + " | ".join(str(int((d[c] <= k).sum())) for k in (1, 10, 20, 50)) + f" | {d[c].median():g} |")
    L += ["", f"Leave-one-cluster-out picks (clusters): {picks}", "",
          "| A vs B | comparisons A better / worse / tied | clusters A better / worse | p |", "|---|---|---|---|"]
    for c in head[3:]:
        for o in ("cap12", "boost 0.3", "Reafect"):
            w, l, t, cw, cl, p = paired(d, c, o)
            L.append(f"| {c} vs {o} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    gofu = d[d.perturbation == "gene added or altered"]
    L += ["", "## Gain-of-function comparisons (causal-gene rank)", "",
          "| method | " + " | ".join(f"{a_} ({b_})" for a_, b_ in zip(gofu.label, gofu.causal_genes)) + " |",
          "|---|" + "---|" * len(gofu)]
    for c in head:
        L.append(f"| {c} | " + " | ".join(f"{v:g}" for v in gofu[c]) + " |")
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
