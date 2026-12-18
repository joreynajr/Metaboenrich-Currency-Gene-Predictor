"""Consolidating the walk's gene step after scoring (D34).

The walk (sources = increased, D33 V0) is run unchanged; only the step from reaction scores to the ranking differs:
    C0  gene = its best reaction's score (scoring.gene_table; must reproduce V0)
    C1  a gene's scored reactions grouped into families (same gene set, same Human-GEM subsystem); family = mean
        score of its members; gene = its best family
    C2  genes on the shared list whose best reaction is the same become one ranked entry
    C3  C1 scores, then genes whose best family is the same become one entry
C0/C1 are ranked on the shared gene list (D30) against Reafect's gene ranks; C2/C3 rank entries against Reafect's own
EC ranks (one entry per EC, 1-based).

    python tools/gene_consolidation.py [--workers 4]

Writes results/gene_consolidation/: per_unit.tsv, moves.tsv, summary.md.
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

GENE_LEVEL, ENTRY_LEVEL = ["C0", "C1"], ["C2", "C3"]
LABEL = {"C0": "C0 current", "C1": "C1 reaction families", "C2": "C2 merged genes", "C3": "C3 both"}


def gene_step(rxn, graph, family, mode):
    """Per gene: best score (best reaction, or best family mean), total current, and the key it was picked by.
    rxn must be in reaction_table order (best first), as scoring.gene_table iterates it."""
    best, total, key, fam = {}, {}, {}, {}
    order = []
    for i, r in zip(rxn.index, rxn.itertuples()):
        for g in graph.reaction_genes[i]:
            if g not in total:
                order.append(g)
                total[g], best[g], key[g] = 0.0, -1.0, None
            total[g] += r.accumulated_current
            if mode == "reaction":
                if r.final_score > best[g]:
                    best[g], key[g] = r.final_score, ("rxn", i)
            else:
                fam.setdefault(g, {}).setdefault(family[i], []).append(r.final_score)
    if mode == "family":
        for g in order:
            k, v = max(((k, np.mean(v)) for k, v in fam[g].items()), key=lambda kv: kv[1])
            best[g], key[g] = v, ("fam", k)
    d = pd.DataFrame({"gene": order, "best": [best[g] for g in order], "total": [total[g] for g in order],
                      "key": [key[g] for g in order]})
    return d.sort_values(["best", "total"], ascending=False, kind="mergesort").reset_index(drop=True)


def gene_level(d, universe, common):
    """Shared-list ranks as the benchmark: scored genes 1..n over the universe, tail mid-rank, re-ranked on the
    shared list with average ranks."""
    uni = set(universe)
    scored = [g for g in d.gene if g in uni]
    rank = {g: i + 1 for i, g in enumerate(scored)}
    tail = (len(scored) + 1 + len(universe)) / 2.0
    s = pd.Series({g: rank.get(g, tail) for g in universe}).reindex(common).astype(float)
    return pd.Series(rankdata(s.values, method="average"), index=common)


def entry_level(d, common):
    """Genes on the shared list picked by the same key form one entry; entries ranked by score; unscored just
    below the last scored entry."""
    d = d[d.gene.isin(set(common))]
    if d.empty:                                          # nothing scored: all tied, as C0 (not rank 1)
        return pd.Series((len(common) + 1) / 2.0, index=common), 0
    first = d.drop_duplicates("key")                     # d is sorted best first, so this is entry order
    erank = {k: i + 1 for i, k in enumerate(first.key)}
    r = {g: erank[k] for g, k in zip(d.gene, d.key)}
    return pd.Series({g: r.get(g, len(first) + 1) for g in common}, dtype=float), len(first)


def run_chunk(args):
    labels, common = args
    os.chdir(ROOT)
    from correction_eval import Evaluator
    from metaboenrich.daa import load_name_bridge
    from metaboenrich.gem import load_subsystems
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    from null_calibration import Calibrator
    from reafect_bench import _network
    from signed_walk import unit_inputs, variant
    model, graph = _network()
    bridge = load_name_bridge("data/id_translation.csv")
    units = unit_inputs(model, graph, bridge)
    ev = Evaluator(model, graph, bridge, Calibrator(graph, None, "flow"), "walk", "increased")
    subsys = load_subsystems("data/Human-GEM.yml")
    family = {}
    for i in np.flatnonzero(graph.is_reaction):
        rid = graph.reactions_of(i)[0]
        s = (subsys.get(rid) or subsys.get(f"R_{rid}") or subsys.get(rid.removeprefix("R_")) or ["(none)"])[0]
        family[i] = (tuple(sorted(graph.reaction_genes[i])), s)
    out = {}
    for label in labels:
        src, tgt, w, kappa, ground = variant(units[label], "V0")
        if not src or not (tgt or ground):
            out[label] = None
            continue
        res = absorbing_walk(graph, src, tgt, w, kappa=kappa, ground=ground)
        rxn = reaction_table(node_table(graph, res), graph, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
        ref = ev.gene_ranks(rxn, rxn.final_score)[0]
        d0, d1 = gene_step(rxn, graph, family, "reaction"), gene_step(rxn, graph, family, "family")
        c0 = gene_level(d0, ev.universe, common)
        check = pd.Series(rankdata(ref.reindex(common).values, method="average"), index=common)
        assert np.allclose(c0.values, check.values), label           # C0 reproduces the benchmark's gene step
        e2, n2 = entry_level(d0, common)
        e3, n3 = entry_level(d1, common)
        out[label] = {"C0": c0, "C1": gene_level(d1, ev.universe, common), "C2": e2, "C3": e3,
                      "entries C2": n2, "entries C3": n3}
        print(label, flush=True)
    return out


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/gene_consolidation"))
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
    rows = []
    for r in pu.itertuples():
        ce = [ens[s] for s in r.causal_genes.split(";") if s in ens]
        x = res[r.label]
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation, "causal_genes": r.causal_genes,
               "Reafect gene": r.reafect_common_rank,
               "Reafect EC": r.reafect_causal_ec_rank + 1 if r.causal_scored_by_reafect else r.reafect_n_enzymes + 1,
               "stored walk_up": r.walk_up_common_rank}
        for v in GENE_LEVEL + ENTRY_LEVEL:
            row[v] = r.walk_up_common_rank if x is None else min(x[v][e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    mv = d.assign(**{f"{v} - C0": d[v] - d.C0 for v in ["C1", "C2", "C3"]}).sort_values("C1 - C0")
    mv.to_csv(out / "moves.tsv", sep="\t", index=False)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def summary(d):
    L = ["# MetaboCatalyst: consolidating the walk's gene step (D34)", "",
         f"{len(d)} comparisons, walk sources = increased, reaction scores unchanged. C0 reproduces the benchmark's "
         f"gene ranks in every comparison (checked). Lower rank is better.", "",
         "## Causal gene in the top k", "", "| ranking | level | top 1 | top 10 | top 50 | median rank |",
         "|---|---|---|---|---|---|"]
    for c_, lev in [("C0", "genes"), ("C1", "genes"), ("Reafect gene", "genes"), ("C2", "entries"),
                    ("C3", "entries"), ("Reafect EC", "entries (ECs)")]:
        L.append(f"| {LABEL.get(c_, c_)} | {lev} | {(d[c_] <= 1).sum()} | {(d[c_] <= 10).sum()} | "
                 f"{(d[c_] <= 50).sum()} | {d[c_].median():g} |")
    L += ["", "## Against C0 (the D34 rule) and against Reafect at the same level", "",
          "| variant | vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
          "|---|---|---|---|---|"]
    for v in ["C1", "C2", "C3"]:
        w, l, t, cw, cl, p = paired(d, v, "C0")
        L.append(f"| {LABEL[v]} | C0 | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    for v, ref in [("C0", "Reafect gene"), ("C1", "Reafect gene"), ("C2", "Reafect EC"), ("C3", "Reafect EC")]:
        w, l, t, cw, cl, p = paired(d, v, ref)
        L.append(f"| {LABEL[v]} | {ref} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    L += ["", "## By perturbation, top 10", "",
          "| perturbation | n | C0 | C1 | Reafect gene | C2 | C3 | Reafect EC |", "|---|---|---|---|---|---|---|---|"]
    for k, g in d.groupby("perturbation"):
        L.append(f"| {k} | {len(g)} | " + " | ".join(str(int((g[c_] <= 10).sum())) for c_ in
                                                     ["C0", "C1", "Reafect gene", "C2", "C3", "Reafect EC"]) + " |")
    L += ["", "## Causal genes that move most under C1 (rank C1 - C0; negative = better)", "",
          "| comparison | causal gene | C0 | C1 | C2 | C3 |", "|---|---|---|---|---|---|"]
    m = d.assign(diff=d.C1 - d.C0).sort_values("diff")
    for r in pd.concat([m.head(8), m.tail(8)]).itertuples():
        L.append(f"| {r.label} | {r.causal_genes} | {r.C0:g} | {r.C1:g} | {r.C2:g} | {r.C3:g} |")
    f = d[d.causal_genes == "FASN"]
    L += ["", f"FASN ({len(f)} comparisons): median rank C0 {f.C0.median():g}, C1 {f.C1.median():g}, "
              f"C2 {f.C2.median():g}, C3 {f.C3.median():g}."]
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
