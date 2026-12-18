"""Which part of the method finds the causal gene: block pattern (level 1) or the walk (level 2).

Per comparison, genes on the shared list are split by evidence:
    level 1  a reaction of the gene shows the block pattern on significant metabolites (D38 N1 score > 0);
             ranked by that score. Split by whether the gene's best-scoring reaction is one-way or reversible.
    level 2  every other gene; ranked by the walk (sources = increased).
The causal gene is "caught" when it ranks in the top 10 of its own level. Chance = sum over comparisons of
10 / (genes in that level).

    python tools/report/evidence_levels.py

Writes results/evidence_levels/: 1_causal_gene_by_level.png/.svg, per_unit.tsv, summary.md.
"""
import argparse
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from method_agreement import INK, GREY, save
from selection_profile import ROOT

sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
BANDS = [("top 10", 10, "#08519c"), ("11-50", 50, "#6baed6"), ("below 50", np.inf, "#d9d9d9")]
ROWS = [("Level 1: block pattern", lambda d: d.level == 1),
        ("   one-way reaction", lambda d: (d.level == 1) & ~d.reversible),
        ("   reversible reaction", lambda d: (d.level == 1) & d.reversible),
        ("Level 2: the walk", lambda d: d.level == 2)]


def per_unit(units_dir):
    os.chdir(ROOT)
    from metaboenrich.daa import load_name_bridge
    from reafect_bench import _network
    from signed_local import reaction_sides
    from signed_walk import unit_inputs
    model, graph = _network()
    units = unit_inputs(model, graph, load_name_bridge("data/id_translation.csv"))
    sides = reaction_sides(graph)
    pu = pd.read_csv(units_dir / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(units_dir / "common_ranks.tsv.gz", sep="\t", index_col=0)
    common = set(cr.index)
    sym = pd.read_csv(units_dir / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    rows = []
    for r in pu.itertuples():
        u = units[r.label]
        x = {**{m: abs(u["phi"][m]) for m in u["sources"]}, **{m: -abs(u["phi"][m]) for m in u["targets"]}}
        best = {}                                         # gene -> (block score, best reaction reversible)
        for rx, (s, p, rev) in sides.items():
            v = sum(x.get(m, 0.0) for m in s) - sum(x.get(m, 0.0) for m in p)
            v = abs(v) if rev else v
            if v > 1e-12:
                for g in graph.reaction_genes[rx]:
                    if g in common and v > best.get(g, (0.0,))[0]:
                        best[g] = (v, rev)
        l1 = pd.Series({g: b[0] for g, b in best.items()}, dtype=float)
        r1 = pd.Series(rankdata(-l1.values, method="average"), index=l1.index)
        walk = cr[f"{r.label}|walk_up"].drop(index=l1.index)
        r2 = pd.Series(rankdata(walk.values, method="average"), index=walk.index)
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in common]
        cand = [(1, r1[e], best[e][1]) if e in r1.index else (2, r2[e], False) for e in ce]
        level, rank, rev = min(cand, key=lambda c: c[1])
        rows.append({"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation,
                     "causal_genes": r.causal_genes, "level": level, "reversible": rev, "rank within level": rank,
                     "level 1 genes": len(r1), "level 2 genes": len(r2),
                     "level size": len(r1) if level == 1 else len(r2)})
    return pd.DataFrame(rows)


def figure(d, out):
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    labels = []
    for i, (name, sel) in enumerate(ROWS):
        g = d[sel(d)]
        left, lo = 0, 0
        for band, hi, col in BANDS:
            n = int(((g["rank within level"] > lo) & (g["rank within level"] <= hi)).sum())
            ax.barh(i, n, left=left, color=col, edgecolor="white", linewidth=1.5, height=0.62)
            if n:
                ax.text(left + n / 2, i, str(n), ha="center", va="center", fontsize=7.5,
                        color="white" if band == "top 10" else INK)
            left, lo = left + n, hi
        chance = float((10 / g["level size"]).clip(upper=1).sum())
        ax.text(left + 0.8, i, f"{len(g)} comparisons; list of ~{g['level size'].median():.0f} genes; "
                f"top 10 by chance {chance:.1f}", va="center", fontsize=7, color=GREY)
        labels.append(name)
    ax.set_yticks(range(len(ROWS)), labels)
    ax.invert_yaxis()
    ax.set_xlim(0, 75)
    ax.set_xlabel("comparisons (75 in total)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in BANDS]
    ax.legend(handles, [f"causal gene {b} of its level" for b, _, _ in BANDS], loc="lower center",
              bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=7)
    fig.suptitle("Which part of the method finds the causal gene", y=1.08, fontsize=9)
    save(fig, out, "1_causal_gene_by_level")


def summary(d):
    L = ["# MetaboCatalyst: which part of the method finds the causal gene", "",
         "Each comparison's 1,060 shared-list genes are split by evidence. Level 1: a reaction of the gene shows the "
         "block pattern on significant metabolites (substrate up / product down, sides in the direction the network "
         "allows; reversible reactions by absolute value), ranked by that score. Level 2: every other gene, ranked by "
         "the walk (sources = increased). The causal gene is counted where it sits and by its rank within that level. "
         "Chance = the top-10 count expected if the level were ranked at random.", "",
         "| level | comparisons | top 1 | top 10 | top 50 | median rank in level | genes in level (median) | "
         "top 10 by chance |", "|---|---|---|---|---|---|---|---|"]
    for name, sel in ROWS:
        g = d[sel(d)]
        w = g["rank within level"]
        L.append(f"| {name.strip()} | {len(g)} ({g.cluster.nunique()} studies) | {int((w <= 1).sum())} | "
                 f"{int((w <= 10).sum())} | {int((w <= 50).sum())} | {w.median():g} | {g['level size'].median():.0f} | "
                 f"{(10 / g['level size']).clip(upper=1).sum():.1f} |")
    L += ["", "## By perturbation: comparisons in level 1 / level 2, and caught (top 10 of its level)", "",
          "| perturbation | n | in level 1 | caught in level 1 | in level 2 | caught in level 2 |", "|---|---|---|---|---|---|"]
    for k, g in d.groupby("perturbation"):
        a, b = g[g.level == 1], g[g.level == 2]
        L.append(f"| {k} | {len(g)} | {len(a)} | {int((a['rank within level'] <= 10).sum())} | {len(b)} | "
                 f"{int((b['rank within level'] <= 10).sum())} |")
    return "\n".join(L) + "\n"


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/evidence_levels"))
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    d = per_unit(Path(args.units))
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    figure(d, out)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
