"""Walk with a step budget (D41): a cap of L reactions, or slack of s reactions over each source's shortest route.

Settings fixed in D41; the unbudgeted walk is recomputed alongside as a check. Leave-one-cluster-out picks a setting
per held-out cluster from the others, as D36.

    python tools/budget_walk.py [--workers 4]
    python tools/budget_walk.py --caps 2 4 6 8 10 12 14 16 20 24 32 48 --out results/budget_curve    (D42)

Writes results/budget_walk/: ranks.tsv.gz, per_unit.tsv, summary.md, 1_by_setting.png/.svg; with --caps, caps only
and 2_curve.png/.svg as well.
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
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools")); sys.path.insert(0, str(ROOT / "research_not_package/tools/report"))
from signed_walk import paired                           # noqa: E402

SETTINGS = {"walk": None, **{f"cap {L}": ("steps", L) for L in (2, 4, 6, 8, 12)},
            **{f"slack {s}": ("slack", s) for s in (1, 2, 4, 8)}}
_W = {}


def _init(caps=None):
    if caps:
        SETTINGS.clear()
        SETTINGS.update({"walk": None, **{f"cap {L}": ("steps", L) for L in caps}})
    os.chdir(ROOT)
    from correction_eval import Evaluator
    from metaboenrich.daa import load_name_bridge
    from null_calibration import Calibrator
    from reafect_bench import _network
    from signed_walk import unit_inputs
    model, graph = _network()
    bridge = load_name_bridge("data/id_translation.csv")
    _W.update(model=model, graph=graph, units=unit_inputs(model, graph, bridge),
              ev=Evaluator(model, graph, bridge, Calibrator(graph, None, "flow"), "walk", "increased"))


def run_unit(label):
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    g, model, ev, u = _W["graph"], _W["model"], _W["ev"], _W["units"][label]
    src, tgt, phi, ground = u["sources"], u["targets"], u["phi"], u["ground"]
    out = {}
    for name, hz in SETTINGS.items():
        if not src or not (tgt or ground):
            out[name] = pd.Series((1 + len(ev.universe)) / 2.0, index=ev.universe)
            continue
        res = absorbing_walk(g, src, tgt, phi, kappa=None, ground=ground, horizon=hz)
        rxn = reaction_table(node_table(g, res), g, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
        out[name] = ev.gene_ranks(rxn, rxn.final_score)[0]
    print(label, flush=True)
    return label, out


def loco(d, cols):
    """Per held-out cluster, the setting with the lowest mean log2 cluster-median rank on the other clusters."""
    cl = np.log2(d.groupby("cluster")[cols].median())
    pick = {c: cl.drop(index=c).mean().idxmin() for c in cl.index}
    return d.apply(lambda r: r[pick[r.cluster]], axis=1), pd.Series(pick).value_counts()


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/budget_walk"))
    a.add_argument("--workers", type=int, default=4)
    a.add_argument("--caps", type=int, nargs="+", help="caps only, in reactions (D42)")
    args = a.parse_args(argv)
    if args.caps:
        SETTINGS.clear()
        SETTINGS.update({"walk": None, **{f"cap {L}": ("steps", L) for L in args.caps}})
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    U = Path(args.units)
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    with ProcessPoolExecutor(args.workers, initializer=_init, initargs=(args.caps,)) as ex:
        res = dict(ex.map(run_unit, list(pu.label)))
    shared, rows = {}, []
    for r in pu.itertuples():
        ce = [ens[s] for s in r.causal_genes.split(";") if s in ens and ens[s] in cr.index]
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation,
               "reafect_own": r.collection == "A_inborn_errors", "stored walk": r.walk_up_common_rank,
               "Reafect": r.reafect_common_rank}
        for name in SETTINGS:
            s = res[r.label][name].reindex(cr.index).astype(float)
            sr = pd.Series(rankdata(s.values, method="average"), index=cr.index)
            shared[f"{r.label}|{name}"] = sr
            row[name] = min(sr[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    d["LOCO"], picks = loco(d, list(SETTINGS))
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    figure(d, out)
    if args.caps:
        curve(d, out, args.caps)
    (out / "summary.md").write_text(summary(d, picks), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def figure(d, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from method_agreement import INK, GREY, save
    names = [n for n in SETTINGS if n != "walk"]
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.8), sharey=True)
    for ax, (title, g) in zip(axes, (("All 75 comparisons", d), ("Without Reafect's own 15", d[~d.reafect_own]))):
        x = np.arange(len(names))
        for k, colour, off in ((10, "#08519c", -0.18), (50, "#6baed6", 0.18)):
            ax.bar(x + off, [(g[n] <= k).sum() for n in names], 0.34, color=colour, label=f"top {k}")
            ax.axhline((g.walk <= k).sum(), color=colour, lw=1, ls="--")
            ax.axhline((g.Reafect <= k).sum(), color="#d95f02", lw=1, ls=":" if k == 10 else "-.")
        ax.set_xticks(x, names, rotation=45, ha="right", fontsize=7)
        ax.set_title(f"{title}: dashed = walk, orange = Reafect", fontsize=8, loc="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("comparisons with the causal gene\nin the top 10 / top 50")
    axes[0].legend(frameon=False, fontsize=7, loc="upper left")
    save(fig, out, "1_by_setting")
    plt.close(fig)


def curve(d, out, caps):
    """D42: top 10, top 50, median and clusters better/worse than the uncapped walk, against the cap."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from method_agreement import INK, GREY, save
    caps = sorted(caps)
    x = list(range(len(caps))) + [len(caps) + 0.6]                # last point: no cap (the walk)
    labels = [str(c) for c in caps] + ["none"]
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.6))
    for name, g, colour in (("all 75", d, "#08519c"), ("without Reafect's own 15", d[~d.reafect_own], "#6baed6")):
        cols = [f"cap {c}" for c in caps] + ["walk"]
        axes[0].plot(x, [(g[c] <= 10).sum() for c in cols], "o-", color=colour, ms=3, label=name)
        axes[0].plot(x, [(g[c] <= 50).sum() for c in cols], "s--", color=colour, ms=3)
        axes[1].plot(x, [g[c].median() for c in cols], "o-", color=colour, ms=3)
        net = []
        for c in cols[:-1]:
            _, _, _, cw, cl, _ = paired(g, c, "walk")
            net.append(cw - cl)
        axes[2].plot(x[:-1], net, "o-", color=colour, ms=3)
    axes[0].set_ylabel("causal gene in top 10 (solid)\nor top 50 (dashed)")
    axes[1].set_ylabel("median rank (lower is better)")
    axes[2].set_ylabel("studies better minus worse\nthan the uncapped walk")
    axes[2].axhline(0, color=GREY, lw=0.6)
    axes[0].legend(frameon=False, fontsize=6.5)
    for ax in axes:
        ax.set_xticks(x, labels, fontsize=6.5)
        ax.set_xlabel("cap (reactions)")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    save(fig, out, "2_curve")
    plt.close(fig)


def summary(d, picks):
    cols = list(SETTINGS) + ["LOCO", "Reafect"]
    caps_only = all(n == "walk" or n.startswith("cap") for n in SETTINGS)
    L = ["# MetaboCatalyst: " + ("where the step cap stops helping (D42)" if caps_only else "walk with a step budget (D41)"), "",
         f"Shared list of 1,060 genes; lower rank is better. Unbudgeted walk recomputed vs stored ranks: identical in "
         f"{int((d.walk == d['stored walk']).sum())} of {len(d)}. Leave-one-cluster-out picks: "
         + ", ".join(f"{k} {v}" for k, v in picks.items()) + ".", ""]
    for name, g in (("All comparisons", d), ("Without Reafect's own inborn-error groups", d[~d.reafect_own])):
        L += [f"## {name} ({len(g)} comparisons, {g.cluster.nunique()} studies)", "",
              "| ranking | top 1 | top 10 | top 20 | top 50 | median | vs walk: clusters better / worse, p |",
              "|---|---|---|---|---|---|---|"]
        for c in cols:
            if c in ("walk", "Reafect"):
                vs = ""
            else:
                _, _, _, cw, cl, p = paired(g, c, "walk")
                vs = f"{cw} / {cl}, {p:.3g}"
            L.append(f"| {c} | " + " | ".join(str(int((g[c] <= k).sum())) for k in (1, 10, 20, 50))
                     + f" | {g[c].median():g} | {vs} |")
        _, _, _, cw, cl, p = paired(g, "LOCO", "Reafect")
        L += ["", f"LOCO vs Reafect: clusters {cw} / {cl}, p {p:.3g}.", ""]
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
