"""Dissipation (D36): does a walk that leaks with distance rank the causal gene better?

Every walk step survives with probability 1 - eps; a reaction step is two walk steps, so L (reaction steps until
half the walkers remain) sets eps = 1 - 0.5^(1 / 2L). Grid fixed in D36: L = 1, 2, 4, 8, 16 and no leak (L0).
Walk sources = increased, everything else as D33 V0. The honest estimate (LOCO) picks, for each cluster, the L
with the lowest mean log2 cluster-median rank on the other clusters.

    python tools/leak_walk.py [--workers 4]

Writes results/leak_walk/: per_unit.tsv, summary.md.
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
from signed_walk import paired                           # noqa: E402

HALF = [1, 2, 4, 8, 16]
VARIANTS = ["L0"] + [f"L{h}" for h in HALF]
EPS = {"L0": 0.0, **{f"L{h}": 1 - 0.5 ** (1 / (2 * h)) for h in HALF}}
LABEL = {"L0": "no leak (current)", **{f"L{h}": f"half after {h} reaction step{'s' * (h > 1)}" for h in HALF},
         "LOCO": "leak chosen per held-out cluster", "Reafect": "Reafect"}


def run_chunk(labels):
    os.chdir(ROOT)
    from correction_eval import Evaluator
    from metaboenrich.daa import load_name_bridge
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    from null_calibration import Calibrator
    from reafect_bench import _network
    from signed_walk import unit_inputs, variant
    model, graph = _network()
    bridge = load_name_bridge("data/id_translation.csv")
    units = unit_inputs(model, graph, bridge)
    ev = Evaluator(model, graph, bridge, Calibrator(graph, None, "flow"), "walk", "increased")
    out = {}
    for label in labels:
        src, tgt, w, kappa, ground = variant(units[label], "V0")
        if not src or not (tgt or ground):
            out[label] = None
            continue
        out[label] = {}
        for v in VARIANTS:
            res = absorbing_walk(graph, src, tgt, w, kappa=kappa, ground=ground, leak=EPS[v])
            rxn = reaction_table(node_table(graph, res), graph, model, set(src) | set(tgt),
                                 ["conductivity", "bottleneck"])
            out[label][v] = ev.gene_ranks(rxn, rxn.final_score)[0]
        print(label, flush=True)
    return out


def loco(d):
    """Per held-out cluster, the variant with the lowest mean log2 cluster-median rank on the other clusters."""
    cl = np.log2(d.groupby("cluster")[VARIANTS].median())
    pick = {c: cl.drop(index=c).mean().idxmin() for c in cl.index}
    return d.apply(lambda r: r[pick[r.cluster]], axis=1), pd.Series(pick).value_counts()


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/leak_walk"))
    a.add_argument("--workers", type=int, default=4)
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    pu = pd.read_csv(Path(args.units) / "per_unit.tsv", sep="\t")
    common = list(pd.read_csv(Path(args.units) / "common_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0]).index)
    res = {}
    with ProcessPoolExecutor(args.workers) as ex:
        for r in ex.map(run_chunk, [list(pu.label[i::args.workers]) for i in range(args.workers)]):
            res.update(r)

    sym = pd.read_csv(Path(args.units) / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    cg = ROOT / "results/walk_up_vs_reafect/genes.xlsx"
    near = (pd.read_excel(cg, sheet_name="causal gene per comparison").drop_duplicates("comparison")
            .set_index("comparison")["uses a changed metabolite"] if cg.exists() else pd.Series(dtype=bool))
    rows = []
    for r in pu.itertuples():
        ce = [ens[s] for s in r.causal_genes.split(";") if s in ens]
        x = res[r.label]
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation, "causal_genes": r.causal_genes,
               "uses a changed metabolite": near.get(r.label, np.nan), "Reafect": r.reafect_common_rank,
               "stored walk_up": r.walk_up_common_rank}
        for v in VARIANTS:
            if x is None:
                row[v] = r.walk_up_common_rank
                continue
            s = x[v].reindex(common).astype(float)
            sr = pd.Series(rankdata(s.values, method="average"), index=common)
            row[v] = min(sr[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    d["LOCO"], picks = loco(d)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    (out / "summary.md").write_text(summary(d, picks), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def summary(d, picks):
    cols = VARIANTS + ["LOCO", "Reafect"]
    L = ["# MetaboCatalyst: a walk that leaks with distance (D36)", "",
         f"{len(d)} comparisons, shared list of 1,060 genes, walk sources = increased. Grid fixed in D36 before running. "
         "Lower rank is better.", "",
         f"No-leak walk recomputed vs the stored head-to-head ranks: identical in {int((d.L0 == d['stored walk_up']).sum())} "
         f"of {len(d)}. Per-step leak: " + ", ".join(f"{v} {EPS[v]:.3f}" for v in VARIANTS[1:]) + ".", "",
         "Leave-one-cluster-out picks (clusters): " + ", ".join(f"{k} {v}" for k, v in picks.items()) + ".", "",
         "## Causal gene in the top k", "", "| ranking | top 1 | top 10 | top 50 | median rank |", "|---|---|---|---|---|"]
    for c_ in cols:
        L.append(f"| {LABEL[c_]} | " + " | ".join(str(int((d[c_] <= k).sum())) for k in (1, 10, 50))
                 + f" | {d[c_].median():g} |")
    L += ["", "## Against no leak (the D36 rule) and against Reafect", "",
          "| ranking | vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
          "|---|---|---|---|---|"]
    for v in VARIANTS[1:] + ["LOCO"]:
        w, l, t, cw, cl, p = paired(d, v, "L0")
        L.append(f"| {LABEL[v]} | no leak | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    for v in VARIANTS + ["LOCO"]:
        w, l, t, cw, cl, p = paired(d, v, "Reafect")
        L.append(f"| {LABEL[v]} | Reafect | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    for col in ["perturbation", "uses a changed metabolite"]:
        L += ["", f"## By {col}: top 10 / top 50", "",
              f"| {col} | n | " + " | ".join(LABEL[c_] for c_ in cols) + " |", "|---|---|" + "---|" * len(cols)]
        for k, g in d.groupby(col):
            L.append(f"| {k} | {len(g)} | " + " | ".join(f"{int((g[c_] <= 10).sum())} / {int((g[c_] <= 50).sum())}"
                                                       for c_ in cols) + " |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
