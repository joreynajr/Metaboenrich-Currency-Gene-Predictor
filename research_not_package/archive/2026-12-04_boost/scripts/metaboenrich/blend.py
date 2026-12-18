"""Block score and boost: local evidence folded into the walk's gene ranking (D44).

Block score (D38 N1). Each significant metabolite gets x = +|log2FC| if it increased and -|log2FC| if it
decreased; every other metabolite 0. A reaction node scores

    block(r) = sum of x over its substrates - sum of x over its products

with substrates and products read in the direction the network allows (a backward-only reaction swaps them);
a reversible reaction takes |block(r)|. A positive score is the footprint of a block at r: substrate up and/or
product down. A gene takes its best reaction; genes with no positive reaction score 0.

Boost. With the walk's gene ranks over a gene universe of n genes (unscored genes tied at the bottom),

    position(g) = 1 - (walk rank(g) - 1) / n
    boost(g)    = position(g) * (1 + lam * block(g)),   lam = 0.3

and genes are ranked by boost, highest first. Block evidence only lifts a gene; a gene with evidence on both
the walk and its own reaction rises above genes with only one.
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

LAMBDA = 0.3


def reaction_sides(graph):
    """Per reaction node: (substrates, products, reversible) in the direction the network allows."""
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


def block_x(sources, targets, phi, sources_are="increased"):
    """x per metabolite node: +|log2FC| for an increase, -|log2FC| for a decrease. phi: {node: |log2FC|}."""
    up, down = (sources, targets) if sources_are == "increased" else (targets, sources)
    return {**{m: abs(phi[m]) for m in up}, **{m: -abs(phi[m]) for m in down}}


def reaction_block(x, sides):
    """{reaction node: block score} for every reaction node with a positive score."""
    out = {}
    for r, (s, p, rev) in sides.items():
        v = sum(x.get(m, 0.0) for m in s) - sum(x.get(m, 0.0) for m in p)
        v = abs(v) if rev else v
        if v > 1e-12:
            out[r] = v
    return out


def gene_block(x, sides, graph, universe):
    """pd.Series over `universe`: each gene's best reaction block score (0 if none)."""
    best = {}
    for r, v in reaction_block(x, sides).items():
        for g in graph.reaction_genes[r]:
            best[g] = max(best.get(g, 0.0), v)
    return pd.Series({g: best.get(g, 0.0) for g in universe}, dtype=float)


def boost(walk_rank, block, lam=LAMBDA):
    """Boost scores and ranks. walk_rank: pd.Series of the walk's gene ranks over the universe (1 = best,
    unscored genes tied at the bottom); block: gene block scores on the same index.
    Returns a DataFrame with position, block score, boost score and boost rank (1 = best, ties averaged)."""
    n = len(walk_rank)
    block = block.reindex(walk_rank.index).fillna(0.0)
    position = 1.0 - (walk_rank.astype(float) - 1.0) / n
    score = position * (1.0 + lam * block)
    rank = pd.Series(rankdata(-score.values, method="average"), index=walk_rank.index)
    return pd.DataFrame({"walk_rank": walk_rank, "position": position, "block_score": block,
                         "boost_score": score, "boost_rank": rank})
