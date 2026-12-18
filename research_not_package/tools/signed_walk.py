"""Walk with signed effect size (D33): does giving the walk Reafect's input help?

Variants, fixed in D33 before running (walk sources = increased; everything else as the benchmark):
    V0  sources = significant increases, weight |log2FC|; targets = significant decreases, full absorption
    V1  as V0, weight |z|
    V2  sources = every measured z > 0, weight z; targets = significant decreases, full absorption
    V3  sources = every z > 0, weight z; targets = every z < 0, absorption 1 - exp(-kappa |z|), kappa = ln 2 / 1.96
z = sign(log2FC) * Phi^-1(1 - p/2), as Reafect is fed (reafect_bench.z_from_p).

    python tools/signed_walk.py [--workers 4]

Reads the registry units (null_calibration.registry_units) and results/reafect_bench/units/ (shared list, Reafect
ranks); writes results/signed_walk/: ranks.tsv.gz (every gene, per unit and variant, on the shared list),
per_unit.tsv, summary.md.
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, rankdata, wilcoxon

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
VARIANTS = ["V0", "V1", "V2", "V3"]
KAPPA = np.log(2) / 1.96
LABEL = {"V0": "V0 current", "V1": "V1 z weights", "V2": "V2 all increases, z", "V3": "V3 all changes, z, partial"}


def unit_inputs(model, graph, bridge):
    """Registry units with each one's full DAA table (every measured metabolite, log2FC and p)."""
    import null_calibration as NC
    tables, real = [], NC.load_daa

    def capture(*a, **k):
        out = real(*a, **k)
        tables.append(out[0])
        return out
    NC.load_daa = capture
    try:
        units = NC.registry_units(model, graph, bridge, "increased")[0]
    finally:
        NC.load_daa = real
    assert len(units) == len(tables)
    for u, t in zip(units, tables):
        t = t.assign(node=t.met_id.map(graph.index)).dropna(subset=["node"]).astype({"node": int})
        assert set(t[t.role == "source"].node) == set(u["sources"])          # same rows the benchmark used
        u["daa"] = t
    return {u["label"]: u for u in units}


def variant(u, v):
    from reafect_bench import z_from_p
    t = u["daa"]
    z = pd.Series(z_from_p(t.log2fc, t.p), index=t.node)
    if v in ("V0", "V1"):
        src, tgt = list(u["sources"]), list(u["targets"])
        w = {n: (abs(z[n]) if v == "V1" else u["phi"][n]) for n in src + tgt}
        kappa = None
    else:
        src = z.index[z > 0].tolist()
        tgt = list(u["targets"]) if v == "V2" else z.index[z < 0].tolist()
        w = {n: abs(z[n]) for n in src + tgt}
        kappa = KAPPA if v == "V3" else None
    ground = None
    if src and not tgt:                                     # one-sided: measured non-sources absorb, as now
        ground = [n for n in u["measured"] if n not in set(src)]
    return src, tgt, w, kappa, ground


def run_one(args):
    v, labels = args
    os.chdir(ROOT)
    from correction_eval import Evaluator
    from metaboenrich.daa import load_name_bridge
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    from null_calibration import Calibrator
    from reafect_bench import _network
    model, graph = _network()
    bridge = load_name_bridge("data/id_translation.csv")
    units = unit_inputs(model, graph, bridge)
    ev = Evaluator(model, graph, bridge, Calibrator(graph, None, "flow"), "walk", "increased")
    U = len(ev.universe)
    cols = {}
    for label in labels:
        u = units[label]
        src, tgt, w, kappa, ground = variant(u, v)
        if not src or not (tgt or ground):
            cols[label] = pd.Series((1 + U) / 2.0, index=ev.universe)
            continue
        res = absorbing_walk(graph, src, tgt, w, kappa=kappa, ground=ground)
        nodes = node_table(graph, res)
        rxn = reaction_table(nodes, graph, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
        cols[label] = ev.gene_ranks(rxn, rxn.final_score)[0]
        print(v, label, len(src), len(tgt), flush=True)
    return v, cols


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/signed_walk"))
    a.add_argument("--workers", type=int, default=4)
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    pu = pd.read_csv(Path(args.units) / "per_unit.tsv", sep="\t")
    common = pd.read_csv(Path(args.units) / "common_ranks.tsv.gz", sep="\t", index_col=0)
    with ProcessPoolExecutor(min(args.workers, len(VARIANTS))) as ex:
        res = dict(ex.map(run_one, [(v, list(pu.label)) for v in VARIANTS]))

    # shared-list ranks, as reafect_bench rerank: average ranks over the common genes
    shared, rows = {}, []
    sym = pd.read_csv(Path(args.units) / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    for r in pu.itertuples():
        ce = [ens[s] for s in r.causal_genes.split(";") if s in ens]
        row = {"label": r.label, "cluster": r.cluster, "primary": r.primary, "perturbation": r.perturbation,
               "causal_genes": r.causal_genes, "Reafect": r.reafect_common_rank, "stored walk_up": r.walk_up_common_rank}
        for v in VARIANTS:
            s = res[v][r.label].reindex(common.index).astype(float)
            sr = pd.Series(rankdata(s.values, method="average"), index=common.index)
            shared[f"{r.label}|{v}"] = sr
            row[v] = min(sr[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def paired(d, a, b):
    """a vs b: comparisons a ranks higher / b higher / tied; cluster medians the same; sign test on clusters."""
    w, l = int((d[a] < d[b]).sum()), int((d[a] > d[b]).sum())
    cl = d.groupby("cluster")[[a, b]].median()
    cw, clo = int((cl[a] < cl[b]).sum()), int((cl[a] > cl[b]).sum())
    p = binomtest(cw, cw + clo).pvalue if cw + clo else np.nan
    return w, l, len(d) - w - l, cw, clo, p


def summary(d):
    L = ["# MetaboCatalyst: walk with signed effect size (D33)", "",
         f"{len(d)} comparisons, shared list of 1,060 genes, walk sources = increased. Variants fixed in D33 before "
         "running. Ranks: lower is better.", "",
         f"V0 recomputed vs the stored head-to-head walk ranks: identical in {int((d.V0 == d['stored walk_up']).sum())} "
         f"of {len(d)} comparisons, so the variants differ from the benchmark only in what D33 changes.", "",
         "## Causal gene in the top k", "", "| ranking | top 1 | top 10 | top 50 | median rank |", "|---|---|---|---|---|"]
    for c_ in VARIANTS + ["Reafect"]:
        L.append(f"| {LABEL.get(c_, c_)} | {(d[c_] <= 1).sum()} | {(d[c_] <= 10).sum()} | {(d[c_] <= 50).sum()} | "
                 f"{d[c_].median():g} |")
    L += ["", "## Each variant against V0 (the D33 rule) and against Reafect", "",
          "| variant | vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
          "|---|---|---|---|---|"]
    for v in VARIANTS[1:]:
        w, l, t, cw, cl, p = paired(d, v, "V0")
        L.append(f"| {LABEL[v]} | V0 | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    for v in VARIANTS:
        w, l, t, cw, cl, p = paired(d, v, "Reafect")
        L.append(f"| {LABEL[v]} | Reafect | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    L += ["", "## By perturbation, top 10 (walk variants and Reafect)", "",
          "| perturbation | n | " + " | ".join(LABEL[v] for v in VARIANTS) + " | Reafect |",
          "|---|---|" + "---|" * (len(VARIANTS) + 1)]
    for k, g in d.groupby("perturbation"):
        L.append(f"| {k} | {len(g)} | " + " | ".join(str(int((g[c_] <= 10).sum())) for c_ in VARIANTS + ["Reafect"]) + " |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
