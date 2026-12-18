"""Numbers for the workflow methods note (docs/metabocatalyst.workflow.tex), from stored per-comparison ranks.

    python tools/workflow_summary.py        -> results/workflow_summary/{per_unit.tsv, summary.md}

Methods (causal gene's rank among the shared 1,060 genes; best causal gene counts):
  final          walk steered (beta 2) + EFS lift (lambda 0.3)     results/beta_high  "walk 2 + boost 0.3"
  steered walk   walk steered (beta 2), no lift                    results/beta_high  "walk 2"
  capped walk    walk capped at 12, no steering, no lift           results/beta_high  "walk 0"
  EFS alone      gene EFS (D46 mean per side), zeros tied at the bottom   computed here
  Reafect        Reafect on its own network, mapped to the shared list    results/blend_walk "Reafect"
Local: some causal gene has a reaction touching a metabolite measured in that comparison.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, rankdata

TOOLS = Path(__file__).resolve().parent
ROOT = TOOLS.parent
sys.path.insert(0, str(TOOLS)); sys.path.insert(0, str(ROOT))

METHODS = ["final", "steered walk", "capped walk", "EFS alone", "Reafect"]


def main():
    import blend_walk as bw
    from metaboenrich.blend import gene_block, reaction_sides
    os.chdir(ROOT)
    U = ROOT / "results/reafect_bench/units"
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    n = len(common)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    bh = pd.read_csv(ROOT / "results/beta_high/per_unit.tsv", sep="\t").set_index("label")
    bl = pd.read_csv(ROOT / "results/blend_walk/per_unit.tsv", sep="\t").set_index("label")
    bw._init()
    g, units = bw._W["graph"], bw._W["units"]
    sides = reaction_sides(g)
    m2r = {}
    for m, r in g.edges.tolist():
        m2r.setdefault(m, set()).add(r)
    rows = []
    for lab, r in bl.iterrows():
        u = units[lab]
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in set(common)]
        b = gene_block(bw.block_x(u), sides, g, common, measured=u["measured"])
        efs_rank = pd.Series(rankdata(-b.values, method="average"), index=common)
        touch = set().union(*(m2r.get(m, set()) for m in u["measured"]))
        local = any(e in g.reaction_genes[rx] for rx in touch for e in ce)
        rows.append({"label": lab, "cluster": r.cluster, "local": local,
                     "final": bh.loc[lab, "walk 2 + boost 0.3"], "steered walk": bh.loc[lab, "walk 2"],
                     "capped walk": bh.loc[lab, "walk 0"], "EFS alone": min(efs_rank[e] for e in ce),
                     "Reafect": r.Reafect, "causal b": max(b[e] for e in ce)})
    d = pd.DataFrame(rows)
    out = ROOT / "results/workflow_summary"; out.mkdir(parents=True, exist_ok=True)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)

    def row(s):
        s = s.astype(float)
        return [int((s <= k).sum()) for k in (1, 10, 20, 50)] + [float(np.median(s))]

    L = [f"# Workflow summary ({len(d)} comparisons, {d.cluster.nunique()} studies, {n} genes)", "",
         "| method | top 1 | top 10 | top 20 | top 50 | median |", "|---|---|---|---|---|---|"]
    for m in METHODS:
        L.append(f"| {m} | " + " | ".join(f"{v:g}" for v in row(d[m])) + " |")
    L += ["", "Sign test over studies (study median rank; ties dropped), final vs:", ""]
    cm = d.groupby("cluster")[METHODS].median()
    for m in METHODS[1:]:
        bet, wor = int((cm["final"] < cm[m]).sum()), int((cm["final"] > cm[m]).sum())
        L.append(f"- {m}: better {bet}, worse {wor}, p = {binomtest(bet, bet + wor).pvalue:.3g}")
    for lab, sub in (("local", d[d.local]), ("distant", d[~d.local])):
        L += ["", f"## {lab} ({len(sub)})", "", "| method | top 10 | top 50 | median |", "|---|---|---|---|"]
        for m in METHODS:
            v = row(sub[m])
            L.append(f"| {m} | {v[1]} | {v[3]} | {v[4]:g} |")
    dist = d[~d.local]
    L += ["", f"Distant, final vs capped walk: better {int((dist.final < dist['capped walk']).sum())}, "
          f"worse {int((dist.final > dist['capped walk']).sum())}, "
          f"median change {float(np.median(dist.final - dist['capped walk'])):g}",
          f"Causal gene has an EFS: {int((d['causal b'] > 0).sum())} of {len(d)}"]
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
