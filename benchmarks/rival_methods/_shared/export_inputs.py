"""Export the shared benchmark inputs from the MetaboCatalyst repo (read-only use of the repo).

    <repo>/.venv/Scripts/python.exe export_inputs.py

Writes, next to this script:
  units.tsv            one row per comparison (75): label, cluster, perturbation, causal symbols, causal Ensembl ids
  metabolites/<label>.tsv   every measured metabolite in the network: node, met_id, name, log2fc, p, z, role
  genes.tsv            the shared 1,060-gene universe (Ensembl, symbol) used by the Reafect head-to-head
  gene_reactions.tsv   gene -> reaction node (MetaboCatalyst network: Human-GEM, three-rule currency pruning)
  edges.tsv            metabolite node, reaction node, side (substrate/product), reaction reversible
  reaction_subsystems.tsv   reaction node -> Human-GEM subsystem (pathway)
  node_names.tsv       node -> id, name
  ranks_ours.tsv       causal-gene-independent full ranks in the 1,060 universe, per comparison:
                       MetaboCatalyst (walk 2 + boost 0.3), current flow, Reafect (from the earlier head-to-head)
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "tools"))


def main():
    import blend_walk as bw
    from metaboenrich.gem import load_subsystems
    from reafect_bench import z_from_p
    os.chdir(REPO)
    U = REPO / "results/reafect_bench/units"
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    pd.DataFrame({"ensembl": common, "symbol": [sym.get(e, e) for e in common]}).to_csv(
        OUT / "genes.tsv", sep="\t", index=False)
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    bw._init()
    g, units = bw._W["graph"], bw._W["units"]
    bl = pd.read_csv(REPO / "results/blend_walk/per_unit.tsv", sep="\t")
    rows = []
    (OUT / "metabolites").mkdir(exist_ok=True)
    for _, r in bl.iterrows():
        u = units[r.label]
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in set(common)]
        rows.append({"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation,
                     "causal_genes": r.causal_genes, "causal_ensembl": ";".join(ce)})
        t = u["daa"].copy()
        t["z"] = z_from_p(t.log2fc, t.p)
        t = t.loc[t.z.abs().sort_values(ascending=False).index].drop_duplicates("node")
        t = t[t.node.isin(set(u["measured"]))]
        t["name"] = [g.node_names[n] for n in t.node]
        t[["node", "met_id", "name", "log2fc", "p", "z", "role"]].to_csv(
            OUT / "metabolites" / f"{r.label}.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(OUT / "units.tsv", sep="\t", index=False)
    cs = set(common)
    pd.DataFrame([(e, r) for r, es in g.reaction_genes.items() for e in es if e in cs],
                 columns=["ensembl", "reaction"]).to_csv(OUT / "gene_reactions.tsv", sep="\t", index=False)
    pd.DataFrame({"metabolite": g.edges[:, 0], "reaction": g.edges[:, 1], "side": g.edge_side,
                  "reversible": [bool(g.reversible.get(int(r), False)) for r in g.edges[:, 1]]}).to_csv(
        OUT / "edges.tsv", sep="\t", index=False)
    pd.DataFrame({"node": range(g.n), "id": g.node_ids, "name": g.node_names,
                  "is_reaction": g.is_reaction}).to_csv(OUT / "node_names.tsv", sep="\t", index=False)
    subs = load_subsystems(REPO / "data/Human-GEM.yml")
    srows = []
    for r in np.flatnonzero(g.is_reaction):
        base = [g.base_reaction.get(int(r), g.node_ids[r])] + list(g.merged_copies.get(int(r), []))
        for b in base:
            for s in subs.get(b, []):
                srows.append((int(r), s))
    pd.DataFrame(sorted(set(srows)), columns=["reaction", "subsystem"]).to_csv(
        OUT / "reaction_subsystems.tsv", sep="\t", index=False)
    bh = pd.read_csv(REPO / "results/beta_high/ranks.tsv.gz", sep="\t", index_col=0).reindex(common)
    cr = pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).reindex(common)
    n = len(common)
    out = {}
    for lab in bl.label:
        w = bh[f"{lab}|walk 2"]
        out[f"{lab}|MetaboCatalyst"] = final_rank(bw, g, units[lab], w, common, n)
        out[f"{lab}|Current flow"] = cr[f"{lab}|flow"]
        out[f"{lab}|Reafect"] = cr[f"{lab}|reafect"]
    pd.DataFrame(out, index=common).rename_axis("ensembl").to_csv(OUT / "ranks_ours.tsv.gz", sep="\t")
    print("wrote", OUT)


def final_rank(bw, g, u, walk_rank, common, n, lam=0.3):
    from metaboenrich.blend import gene_block, reaction_sides
    b = gene_block(bw.block_x(u), reaction_sides(g), g, common, measured=u["measured"])
    fs = (1 - (walk_rank - 1) / n) * (1 + lam * b)
    return pd.Series(rankdata(-fs.values, method="average"), index=common)


if __name__ == "__main__":
    main()
