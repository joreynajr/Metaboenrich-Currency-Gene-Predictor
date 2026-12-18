"""One-hop that rewards a block pattern (D38), alone and fused with the walk.

A reaction scores substrate-side sum of x minus product-side sum of x, sides read in the direction the network
allows (backward-only reactions swap them); reversible reactions take |score|. A gene takes its best reaction;
genes scoring <= 0 have no local rank. Variants fixed in D38:
    N1  x = +|log2FC| for a significant increase, -|log2FC| for a significant decrease (the walk's inputs)
    N2  x = z = sign(log2FC) * Phi^-1(1 - p/2) for every measured metabolite (Reafect's input)
Each fused with the stored walk ranks by D37's F1 (better rank) and F2 (reciprocal rank fusion).

    python tools/signed_local.py

Writes results/signed_local/: per_unit.tsv, summary.md.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
from fusion_walk import fuse                             # noqa: E402
from signed_walk import paired                           # noqa: E402

LABEL = {"walk": "walk (sources = increased)", "neighbour": "one-hop neighbour (D37)",
         "N1": "N1 block pattern, hits", "N2": "N2 block pattern, every z",
         "N1 F1": "N1 + walk, better rank", "N1 F2": "N1 + walk, rank fusion",
         "N2 F1": "N2 + walk, better rank", "N2 F2": "N2 + walk, rank fusion", "Reafect": "Reafect"}
COLS = list(LABEL)


def reaction_sides(graph):
    """Per reaction: substrate and product metabolites in the direction the network allows, and reversibility."""
    arcset = set(map(tuple, np.asarray(graph.arcs).reshape(-1, 2).tolist()))
    fwd, bwd, sub, prod = {}, {}, {}, {}
    for (m, r), side in zip(graph.edges.tolist(), graph.edge_side):
        into, out = (m, r) in arcset, (r, m) in arcset
        if side == "product":
            into, out = out, into
            prod.setdefault(r, []).append(m)
        else:
            sub.setdefault(r, []).append(m)
        fwd[r] = fwd.get(r, False) or into
        bwd[r] = bwd.get(r, False) or out
    out = {}
    for r in set(sub) | set(prod):
        s, p = sub.get(r, []), prod.get(r, [])
        if bwd.get(r) and not fwd.get(r):                     # runs backward only: products are consumed
            s, p = p, s
        out[r] = (s, p, bool(fwd.get(r) and bwd.get(r)))
    return out


def local_ranks(x, sides, graph, common):
    """Shared-list local ranks: scored genes 1..n by best reaction score, the rest tied below (D37 convention)."""
    best = {}
    for r, (s, p, rev) in sides.items():
        v = sum(x.get(m, 0.0) for m in s) - sum(x.get(m, 0.0) for m in p)
        v = abs(v) if rev else v
        if v > 1e-12:
            for g in graph.reaction_genes[r]:
                best[g] = max(best.get(g, 0.0), v)
    sc = pd.Series({g: best.get(g, 0.0) for g in common})
    n = int((sc > 0).sum())
    r = pd.Series(rankdata(-sc.values, method="average"), index=common)
    return r.where(sc > 0, (n + 1 + len(common)) / 2.0), n


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/signed_local"))
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    os.chdir(ROOT)
    from metaboenrich.daa import load_name_bridge
    from reafect_bench import _network, z_from_p
    from signed_walk import unit_inputs
    model, graph = _network()
    units = unit_inputs(model, graph, load_name_bridge("data/id_translation.csv"))
    sides = reaction_sides(graph)

    pu = pd.read_csv(Path(args.units) / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(Path(args.units) / "common_ranks.tsv.gz", sep="\t", index_col=0)
    common = list(cr.index)
    sym = pd.read_csv(Path(args.units) / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    cg = ROOT / "results/walk_up_vs_reafect/genes.xlsx"
    near = (pd.read_excel(cg, sheet_name="causal gene per comparison").drop_duplicates("comparison")
            .set_index("comparison")["uses a changed metabolite"] if cg.exists() else pd.Series(dtype=bool))
    rows = []
    for r in pu.itertuples():
        u = units[r.label]
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in cr.index]
        x1 = {**{m: abs(u["phi"][m]) for m in u["sources"]}, **{m: -abs(u["phi"][m]) for m in u["targets"]}}
        t = u["daa"].assign(z=lambda d: z_from_p(d.log2fc, d.p))
        t = t.loc[t.z.abs().sort_values(ascending=False).index].drop_duplicates("node")   # one z per node
        x2 = dict(zip(t.node, t.z))
        walk = cr[f"{r.label}|walk_up"]
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation, "causal_genes": r.causal_genes,
               "uses a changed metabolite": near.get(r.label, np.nan), "walk": min(walk[e] for e in ce),
               "neighbour": min(cr[f"{r.label}|neighbour"][e] for e in ce), "Reafect": r.reafect_common_rank}
        for v, x in (("N1", x1), ("N2", x2)):
            loc, n = local_ranks(x, sides, graph, common)
            f1, f2, _ = fuse(walk, loc)
            row.update({v: min(loc[e] for e in ce), f"{v} F1": min(f1[e] for e in ce),
                        f"{v} F2": min(f2[e] for e in ce), f"{v} genes ranked": n})
        rows.append(row)
        print(r.label, flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def summary(d):
    L = ["# MetaboCatalyst: one-hop that rewards a block pattern (D38)", "",
         f"{len(d)} comparisons, shared list of 1,060 genes. Rules fixed in D38 before running. Lower rank is better.",
         "", f"Genes given a local rank per comparison (median): N1 {d['N1 genes ranked'].median():g}, "
         f"N2 {d['N2 genes ranked'].median():g} (D37 neighbour: 121).", "",
         "## Causal gene in the top k", "", "| ranking | top 1 | top 10 | top 50 | median rank |", "|---|---|---|---|---|"]
    for c_ in COLS:
        L.append(f"| {LABEL[c_]} | " + " | ".join(str(int((d[c_] <= k).sum())) for k in (1, 10, 50))
                 + f" | {d[c_].median():g} |")
    L += ["", "## Against the walk (the D38 rule) and against Reafect", "",
          "| ranking | vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
          "|---|---|---|---|---|"]
    for v in ["N1 F1", "N1 F2", "N2 F1", "N2 F2"]:
        for ref in ["walk", "Reafect"]:
            w, l, t, cw, cl, p = paired(d, v, ref)
            L.append(f"| {LABEL[v]} | {LABEL[ref]} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    for col in ["perturbation", "uses a changed metabolite"]:
        L += ["", f"## By {col}: top 10 / top 50 / median", "",
              f"| {col} | n | " + " | ".join(LABEL[c_] for c_ in COLS) + " |", "|---|---|" + "---|" * len(COLS)]
        for k, g in d.groupby(col):
            L.append(f"| {k} | {len(g)} | " + " | ".join(
                f"{int((g[c_] <= 10).sum())} / {int((g[c_] <= 50).sum())} / {g[c_].median():g}" for c_ in COLS) + " |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
