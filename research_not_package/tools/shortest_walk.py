"""Walk on shortest routes only (D40) against the walk and Reafect.

Walkers take only steps one closer to the nearest target; everything else as the benchmark walk (sources =
increased). The ordinary walk is recomputed alongside as a check against the stored ranks.

    python tools/shortest_walk.py

Reads results/reafect_bench/units/ (shared list, Reafect ranks) and results/binned_calibrated/per_unit.tsv (D39 bin
of the causal gene); writes results/shortest_walk/: ranks.tsv.gz, per_unit.tsv, summary.md, 1_top_k.png/.svg.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools")); sys.path.insert(0, str(ROOT / "research_not_package/tools/report"))
from signed_walk import paired                           # noqa: E402

COLS = {"walk": "walk (stored)", "shortest": "walk, shortest routes only", "Reafect": "Reafect"}


def gene_ranks(labels):
    """Per comparison: universe gene ranks for the walk recomputed and for shortest routes."""
    os.chdir(ROOT)
    from correction_eval import Evaluator
    from metaboenrich.daa import load_name_bridge
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    from null_calibration import Calibrator
    from reafect_bench import _network
    from signed_walk import unit_inputs
    model, graph = _network()
    bridge = load_name_bridge("data/id_translation.csv")
    units = unit_inputs(model, graph, bridge)
    ev = Evaluator(model, graph, bridge, Calibrator(graph, None, "flow"), "walk", "increased")
    out = {}
    for label in labels:
        u = units[label]
        src, tgt, phi, ground = u["sources"], u["targets"], u["phi"], u["ground"]
        for v, shortest in (("recomputed", False), ("shortest", True)):
            if not src or not (tgt or ground):
                out[(label, v)] = pd.Series((1 + len(ev.universe)) / 2.0, index=ev.universe)
                continue
            res = absorbing_walk(graph, src, tgt, phi, kappa=None, ground=ground, shortest=shortest)
            rxn = reaction_table(node_table(graph, res), graph, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
            out[(label, v)] = ev.gene_ranks(rxn, rxn.final_score)[0]
        print(label, flush=True)
    return out


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--bins", default=str(ROOT / "results/binned_calibrated/per_unit.tsv"))
    a.add_argument("--out", default=str(ROOT / "results/shortest_walk"))
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    U = Path(args.units)
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    bins = pd.read_csv(args.bins, sep="\t").set_index("label")["bin"] if Path(args.bins).exists() else pd.Series(dtype=int)
    res = gene_ranks(list(pu.label))
    shared, rows = {}, []
    for r in pu.itertuples():
        ce = [ens[s] for s in r.causal_genes.split(";") if s in ens and ens[s] in cr.index]
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation, "causal_genes": r.causal_genes,
               "reafect_own": r.collection == "A_inborn_errors", "bin": bins.get(r.label, np.nan),
               "walk": r.walk_up_common_rank, "Reafect": r.reafect_common_rank}
        for v in ("recomputed", "shortest"):
            s = res[(r.label, v)].reindex(cr.index).astype(float)
            sr = pd.Series(rankdata(s.values, method="average"), index=cr.index)
            shared[f"{r.label}|{v}"] = sr
            row[v] = min(sr[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    figure(d, out)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def figure(d, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from method_agreement import INK, GREY, save
    ks = np.arange(1, 101)
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.9), sharey=False)
    for ax, (name, g) in zip(axes, (("All 75 comparisons", d), ("Without Reafect's own 15", d[~d.reafect_own]))):
        for col, colour in (("shortest", "#08519c"), ("walk", GREY), ("Reafect", "#d95f02")):
            y = [(g[col] <= k).sum() for k in ks]
            ax.plot(ks, y, color=colour, lw=2, label=f"{COLS[col]} ({y[9]} in top 10, {y[49]} in top 50)")
        for k in (10, 50):
            ax.axvline(k, color=GREY, lw=0.5, ls=":")
        ax.set_xlim(1, 100); ax.set_ylim(0, len(g))
        ax.set_title(f"{name} ({len(g)})", fontsize=8.5, loc="left")
        ax.set_xlabel("top k of the shared list (1,060 genes)")
        ax.legend(frameon=False, fontsize=6.5, loc="lower right")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("comparisons with the causal gene in the top k")
    save(fig, out, "1_top_k")
    plt.close(fig)


def summary(d):
    same = int((d.recomputed == d.walk).sum())
    L = ["# MetaboCatalyst: walk on shortest routes only (D40)", "",
         f"Shared list of 1,060 genes; lower rank is better. Walk recomputed here vs stored benchmark ranks: identical "
         f"causal rank in {same} of {len(d)} comparisons.", ""]
    for name, g in (("All comparisons", d), ("Without Reafect's own inborn-error groups", d[~d.reafect_own])):
        L += [f"## {name} ({len(g)} comparisons, {g.cluster.nunique()} studies)", "",
              "| ranking | top 1 | top 10 | top 20 | top 50 | median rank |", "|---|---|---|---|---|---|"]
        for c, lab in COLS.items():
            L.append(f"| {lab} | " + " | ".join(str(int((g[c] <= k).sum())) for k in (1, 10, 20, 50))
                     + f" | {g[c].median():g} |")
        L += ["", "| shortest routes vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
              "|---|---|---|---|"]
        for ref in ("walk", "Reafect"):
            w, l, t, cw, cl, p = paired(g, "shortest", ref)
            L.append(f"| {COLS[ref]} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
        L.append("")
    L += ["## By D39 bin of the causal gene (all comparisons): top 10 / top 50 / median", "",
          "| bin | n | walk | shortest routes | Reafect |", "|---|---|---|---|---|"]
    for b, g in d.groupby("bin"):
        L.append(f"| {int(b)} | {len(g)} | " + " | ".join(
            f"{int((g[c] <= 10).sum())} / {int((g[c] <= 50).sum())} / {g[c].median():g}" for c in ("walk", "shortest", "Reafect")) + " |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
