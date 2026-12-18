"""Negative evidence from the mirrored walk (D35): does subtracting contradicting traffic help?

Per reaction, up = net forward traffic of the walk with sources = increased (D33 V0), down = the same for the
mirrored walk (sources = decreased, targets = increased; same metabolites and weights). Variants, fixed in D35:
    S0  the walk's final score (V0)
    S1  |up|                                     (control: same quantity as S2, no subtraction)
    S2  one-way |up| - |down|; reversible |up - down|
    S3  S0, but a one-way reaction with |down| > |up| is unscored
Reactions scoring <= 0 are unscored. No increased or no decreased metabolites: no mirrored run, S2 = S1, S3 = S0.

    python tools/net_evidence_walk.py [--workers 4]

Writes results/net_evidence_walk/: per_unit.tsv, summary.md.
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

VARIANTS = ["S0", "S1", "S2", "S3"]
LABEL = {"S0": "S0 current", "S1": "S1 net traffic, up only", "S2": "S2 up minus down", "S3": "S3 current + veto"}


def run_chunk(args):
    labels, common = args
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
        nodes = node_table(graph, absorbing_walk(graph, src, tgt, w, kappa=kappa, ground=ground))
        rxn0 = reaction_table(nodes, graph, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
        r = nodes[nodes.is_reaction].copy()
        r["up"] = r.net_forward.fillna(0.0)
        mirrored = bool(src and tgt)
        if mirrored:
            dn = node_table(graph, absorbing_walk(graph, tgt, src, w, kappa=kappa))
            r["down"] = dn.net_forward.reindex(r.index).fillna(0.0)
        else:
            r["down"] = 0.0
        rev = np.array([bool(graph.reversible.get(i, False)) for i in r.index])
        up, down = r.up.abs(), r.down.abs()
        oneway_clash = int(((np.sign(r.up) * np.sign(r.down) < 0) & ~rev).sum())   # should be 0
        score = {"S1": up, "S2": pd.Series(np.where(rev, (r.up - r.down).abs(), up - down), index=r.index)}
        ranks = {"S0": ev.gene_ranks(rxn0, rxn0.final_score)[0]}
        for v, s in score.items():
            t = r[s > 1e-12]
            ranks[v] = ev.gene_ranks(t, s[t.index])[0]
        veto = r.index[~rev & (down > up)]
        k = rxn0.drop(index=veto, errors="ignore")
        ranks["S3"] = ev.gene_ranks(k, k.final_score)[0]
        out[label] = {"ranks": ranks, "mirrored": mirrored, "vetoed": int(rxn0.index.isin(veto).sum()),
                      "oneway_clash": oneway_clash}
        print(label, flush=True)
    return out


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/net_evidence_walk"))
    a.add_argument("--workers", type=int, default=4)
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    pu = pd.read_csv(Path(args.units) / "per_unit.tsv", sep="\t")
    common = list(pd.read_csv(Path(args.units) / "common_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0]).index)
    chunks = [list(pu.label[i::args.workers]) for i in range(args.workers)]
    res = {}
    with ProcessPoolExecutor(args.workers) as ex:
        for r in ex.map(run_chunk, [(c_, common) for c_ in chunks]):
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
               "stored walk_up": r.walk_up_common_rank,
               "mirrored": None if x is None else x["mirrored"], "vetoed reactions": None if x is None else x["vetoed"],
               "one-way clashes": None if x is None else x["oneway_clash"]}
        for v in VARIANTS:
            if x is None:
                row[v] = r.walk_up_common_rank
                continue
            full = x["ranks"][v]
            s = full.reindex(common).astype(float)
            sr = pd.Series(rankdata(s.values, method="average"), index=common)
            row[v] = min(sr[e] for e in ce)
            tail = (full == full.max()).sum() > 1                         # unscored genes share the tail rank
            row[f"{v} causal scored"] = any(not (tail and full[e] == full.max()) for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def topk(g, c_):
    return " | ".join(str(int((g[c_] <= k).sum())) for k in (1, 10, 50)) + f" | {g[c_].median():g}"


def summary(d):
    L = ["# MetaboCatalyst: negative evidence from the mirrored walk (D35)", "",
         f"{len(d)} comparisons, shared list of 1,060 genes, walk sources = increased. Variants fixed in D35 before "
         "running. Lower rank is better.", "",
         f"S0 recomputed vs the stored head-to-head walk ranks: identical in {int((d.S0 == d['stored walk_up']).sum())} "
         f"of {len(d)}. Mirrored run in {int((d.mirrored == True).sum())} comparisons (the rest are one-sided: S2 = S1, "
         f"S3 = S0). One-way reactions with traffic in opposite directions in the two runs: "
         f"{int(d['one-way clashes'].fillna(0).sum())} (should be 0). Scored reactions vetoed by S3: median "
         f"{d['vetoed reactions'].median():g} per comparison.", "",
         "## Causal gene in the top k", "", "| ranking | top 1 | top 10 | top 50 | median rank |", "|---|---|---|---|---|"]
    for c_ in VARIANTS + ["Reafect"]:
        L.append(f"| {LABEL.get(c_, c_)} | {topk(d, c_)} |")
    L += ["", "## Against S0 (the D35 rule), S2 against S1, and against Reafect", "",
          "| variant | vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
          "|---|---|---|---|---|"]
    for v, ref in [("S1", "S0"), ("S2", "S0"), ("S3", "S0"), ("S2", "S1")] + [(v, "Reafect") for v in VARIANTS]:
        w, l, t, cw, cl, p = paired(d, v, ref)
        L.append(f"| {LABEL[v]} | {LABEL.get(ref, ref)} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    for col in ["perturbation", "uses a changed metabolite"]:
        L += ["", f"## By {col}: top 10 / top 50", "",
              f"| {col} | n | " + " | ".join(LABEL.get(c_, c_) for c_ in VARIANTS + ["Reafect"]) + " |",
              "|---|---|" + "---|" * (len(VARIANTS) + 1)]
        for k, g in d.groupby(col):
            L.append(f"| {k} | {len(g)} | " + " | ".join(f"{int((g[c_] <= 10).sum())} / {int((g[c_] <= 50).sum())}"
                                                       for c_ in VARIANTS + ["Reafect"]) + " |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
