"""The walk on Reafect's own network (D43) against the walk on Human-GEM and Reafect rerun on the same network.

Each KEGG map Reafect prepares is its own network (arcs as Reafect's edges); the benchmark walk's sources, targets,
weights and ground are translated to KEGG compounds and the walk runs inside every map that holds them. Per map,
traffic is scaled by the weight of its sources that reach a target; a gene takes its best reaction over all maps.

    python tools/reafect_bench.py reafect-download / reafect-update / reafect-prepare / reafect-abc / reafect-units
        --reafect R --work W                         (Reafect's Python: maps rebuilt, Reafect rerun on them)
    python tools/kegg_walk.py --reafect R --work W [--workers 4]

Reads W/Maps and W/Results_units, results/reafect_bench/units/ (shared list, stored ranks) and
results/binned_calibrated/per_unit.tsv (D39 bins); writes results/kegg_walk/: ranks.tsv.gz, per_unit.tsv,
summary.md, 1_top_k.png/.svg.
"""
import argparse
import os
import pickle
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools")); sys.path.insert(0, str(ROOT / "research_not_package/tools/report"))
from reafect_bench import _ec_genes, _maps_to_prepare, notebook_tables, reafect_unit_ranks   # noqa: E402
from signed_walk import paired                                                                # noqa: E402

COLS = {"kegg": "walk on Reafect's maps", "walk": "walk on Human-GEM", "Reafect": "Reafect (rerun)"}
_W = {}


def is_reaction(x):
    """Reafect's own test for a reaction node."""
    return ("R" in x and "RM_" not in x) or "RR_" in x


def map_graph(edges, rxn_genes):
    """One map as a Graph: compound and reaction nodes, Reafect's directed edges as arcs."""
    from metaboenrich.network import Graph
    clean = lambda x: x.replace("dr:", "").replace(" rn:", "_")
    arcs = [(clean(a), clean(b), f) for a, b, f in edges]
    ids = sorted({x for a, b, _ in arcs for x in (a, b)})
    index = {x: i for i, x in enumerate(ids)}
    side, rev = {}, {}
    for a, b, f in arcs:
        r, m = (b, a) if is_reaction(b) else (a, b)
        rev[r] = rev.get(r, False) or f == "rv"
        if f == "nrm":                                    # 'nrm' defines up- and downstream, as Reafect reads it
            side[(m, r)] = "substrate" if r == b else "product"
        else:
            side.setdefault((m, r), "product" if r == b else "substrate")
    pairs = sorted(side)
    rx = np.array([is_reaction(x) for x in ids])
    return Graph(node_ids=ids, node_names=ids, is_reaction=rx,
                 edges=np.array([[index[m], index[r]] for m, r in pairs], dtype=np.int64).reshape(-1, 2),
                 arcs=np.array([[index[a], index[b]] for a, b, _ in arcs], dtype=np.int64).reshape(-1, 2),
                 reaction_genes={index[r]: rxn_genes(r) for r in ids if is_reaction(r)}, index=index,
                 edge_side=[side[p] for p in pairs], reversible={index[r]: v for r, v in rev.items()})


def _init(reafect, work):
    os.chdir(ROOT)
    from metaboenrich.daa import load_name_bridge
    from reafect_bench import _network
    from signed_walk import unit_inputs
    model, graph = _network()
    units = unit_inputs(model, graph, load_name_bridge("data/id_translation.csv"))
    gm = pd.read_csv("data/Human-GEM_metabolites.tsv", sep="\t", dtype=str).dropna(subset=["metKEGGID"])
    kegg = {**gm.drop_duplicates("metsNoComp").set_index("metsNoComp").metKEGGID.to_dict(),
            **gm.drop_duplicates("mets").set_index("mets").metKEGGID.to_dict()}
    ns = notebook_tables(reafect)
    er = pd.concat([pd.read_csv(Path(reafect) / "Databases" / "kegg_enzyme_with_reaction.csv")[["enzyme", "R"]],
                    ns["custom_reactions_with_enzyme"][["enzyme", "R"]]]).drop_duplicates()
    pattern = {ec: "|".join(g.R.astype(str)) for ec, g in er.groupby("enzyme")}
    pattern = {ec: s for ec, s in pattern.items() if len(s) > 4}          # Reafect's own guard
    ec_genes = _ec_genes(reafect)
    cache = {}

    def rxn_genes(r):                                     # Reafect: an EC matches a reaction its R list is found in
        if r not in cache:
            ecs = [ec for ec, s in pattern.items() if re.search(s, r)]
            cache[r] = sorted({g for ec in ecs for g in ec_genes.get(ec, [])})
        return cache[r]

    maps = {n: map_graph(pickle.load(open(Path(work) / "Maps" / f"{n}.pickle", "rb")), rxn_genes)
            for n in sorted(_maps_to_prepare(work))}
    _W.update(graph=graph, units=units, kegg=kegg, maps=maps)


def to_kegg(nodes, graph, kegg):
    """Our metabolite nodes -> KEGG compound (first id when Human-GEM lists several)."""
    out = {}
    for n in nodes:
        mid = graph.node_ids[n]
        k = kegg.get(mid) or kegg.get(mid[:-1])
        if isinstance(k, str) and k:
            out[n] = k.split(";")[0].strip()
    return out


def run_unit(label):
    """All (map, reaction) rows the walk scores for one comparison, with each reaction's genes."""
    from metaboenrich.walk import absorbing_walk
    g, u, kegg = _W["graph"], _W["units"][label], _W["kegg"]
    k = to_kegg(set(u["sources"]) | set(u["targets"]) | set(u["measured"]), g, kegg)
    src, tgt = {}, {}
    for n in u["sources"]:
        if n in k:
            src[k[n]] = max(src.get(k[n], 0.0), float(u["phi"].get(n, 0.0)))
    for n in u["targets"]:
        if n in k and k[n] not in src:
            tgt[k[n]] = max(tgt.get(k[n], 0.0), float(u["phi"].get(n, 0.0)))
    measured = {k[n] for n in u["measured"] if n in k}
    rows, info = [], {"sources_kegg": len(src), "targets_kegg": len(tgt), "maps_run": 0}
    for name, mg in _W["maps"].items():
        S = [mg.index[c] for c in src if c in mg.index]
        T = [mg.index[c] for c in tgt if c in mg.index]
        ground = None if u["ground"] is None else [mg.index[c] for c in measured - set(src) if c in mg.index]
        if not S or not (T or ground):
            continue
        phi = {mg.index[c]: v for c, v in {**src, **tgt}.items() if c in mg.index}
        res = absorbing_walk(mg, S, T, phi, kappa=None, ground=ground)
        w = [phi[s] for s in S]
        scale = res.walk_info["walk_success_fraction"] * (sum(w) if sum(w) > 0 else len(S))
        if scale <= 0:
            continue
        info["maps_run"] += 1
        for i in np.flatnonzero(mg.is_reaction & (res.conductivity > 0)):
            rows.append((name, mg.node_ids[i], res.conductivity[i] * scale, res.bottleneck[i],
                         ";".join(mg.reaction_genes[i])))
    print(label, info["maps_run"], len(rows), flush=True)
    return label, pd.DataFrame(rows, columns=["map", "R", "traffic", "bottleneck", "genes"]), info


def gene_scores(rows, ens_of):
    """Final score pooled over all (map, reaction) rows; each gene its best reaction."""
    if rows.empty:
        return pd.Series(dtype=float)
    rows = rows.assign(final=(rows.traffic.rank(pct=True) + rows.bottleneck.rank(pct=True)) / 2)
    best = {}
    for f, gs in zip(rows.final, rows.genes):
        for s in filter(None, gs.split(";")):
            e = ens_of.get(s)
            if e is not None:
                best[e] = max(best.get(e, 0.0), f)
    return pd.Series(best)


def shared_rank(values, common, best_high):
    """Rank on the shared list, 1 = best; genes without a value share the tail mid-rank."""
    v = pd.Series(values, dtype=float).reindex(common)
    v = (-v if best_high else v).fillna(np.inf)
    return pd.Series(rankdata(v.values, method="average"), index=common)


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--reafect", required=True, help="Reafect clone")
    a.add_argument("--work", required=True, help="Reafect working folder with the rebuilt maps and the rerun")
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--bins", default=str(ROOT / "results/binned_calibrated/per_unit.tsv"))
    a.add_argument("--out", default=str(ROOT / "results/kegg_walk"))
    a.add_argument("--workers", type=int, default=4)
    args = a.parse_args(argv)
    reafect, work = str(Path(args.reafect).resolve()), str(Path(args.work).resolve())
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    U = Path(args.units)
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0)
    common = list(cr.index)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens_of = {}
    for e, s in sym.items():
        ens_of.setdefault(s, e)
    ens_of.setdefault("MUT", ens_of.get("MMUT"))
    ec_genes = _ec_genes(reafect)
    bins = pd.read_csv(args.bins, sep="\t").set_index("label")["bin"]
    with ProcessPoolExecutor(args.workers, initializer=_init, initargs=(reafect, work)) as ex:
        res = {lab: (rows, info) for lab, rows, info in ex.map(run_unit, list(pu.label))}
    shared, rows, allrows = {}, [], []
    for r in pu.itertuples():
        ce = [ens_of[s] for s in r.causal_genes.split(";") if s in ens_of and ens_of[s] in cr.index]
        kr, info = res[r.label]
        allrows.append(kr.assign(label=r.label))
        x = reafect_unit_ranks(work, r.label, ec_genes, ens_of)
        ranks = {"kegg": shared_rank(gene_scores(kr, ens_of), common, True),
                 "Reafect": shared_rank(x["gene_rank"] if x else {}, common, False)}
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation, "causal_genes": r.causal_genes,
               "reafect_own": r.collection == "A_inborn_errors", "bin": bins.get(r.label, np.nan),
               "walk": r.walk_up_common_rank, "Reafect stored": r.reafect_common_rank, **info}
        for c, s in ranks.items():
            shared[f"{r.label}|{c}"] = s
            row[c] = min(s[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    pd.concat(allrows).to_csv(out / "reaction_rows.tsv.gz", sep="\t", index=False)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    figure(d, out)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def figure(d, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from method_agreement import GREY, save
    ks = np.arange(1, 101)
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.9))
    for ax, (name, g) in zip(axes, (("All 75 comparisons", d), ("Without Reafect's own 15", d[~d.reafect_own]))):
        for col, colour in (("kegg", "#08519c"), ("walk", GREY), ("Reafect", "#d95f02")):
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
    same = int((d.Reafect == d["Reafect stored"]).sum())
    L = ["# MetaboCatalyst: the walk on Reafect's own network (D43)", "",
         f"Shared list of 1,060 genes; lower rank is better. Reafect rerun on the rebuilt maps vs its stored ranks: "
         f"identical causal rank in {same} of {len(d)} comparisons. Maps the walk ran in per comparison: median "
         f"{d.maps_run.median():g}; sources as KEGG compounds: median {d.sources_kegg.median():g}.", ""]
    for name, g in (("All comparisons", d), ("Without Reafect's own inborn-error groups", d[~d.reafect_own])):
        L += [f"## {name} ({len(g)} comparisons, {g.cluster.nunique()} studies)", "",
              "| ranking | top 1 | top 10 | top 20 | top 50 | median rank |", "|---|---|---|---|---|---|"]
        for c, lab in COLS.items():
            L.append(f"| {lab} | " + " | ".join(str(int((g[c] <= k).sum())) for k in (1, 10, 20, 50))
                     + f" | {g[c].median():g} |")
        L += ["", "| pair | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
              "|---|---|---|---|"]
        for x, y in (("kegg", "walk"), ("kegg", "Reafect"), ("walk", "Reafect")):
            w, l, t, cw, cl, p = paired(g, x, y)
            L.append(f"| {COLS[x]} vs {COLS[y]} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
        L.append("")
    L += ["## By D39 bin of the causal gene (all comparisons): top 10 / top 50 / median", "",
          "| bin | n | " + " | ".join(COLS.values()) + " |", "|---|---|---|---|---|"]
    for b, g in d.groupby("bin"):
        L.append(f"| {int(b)} | {len(g)} | " + " | ".join(
            f"{int((g[c] <= 10).sum())} / {int((g[c] <= 50).sum())} / {g[c].median():g}" for c in COLS) + " |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
