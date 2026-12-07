"""Block score and boost: local evidence folded into the walk's gene ranking (D44).

Block score (D38 N1). Each significant metabolite gets x = +|log2FC| if it increased and -|log2FC| if it
decreased; every other metabolite 0. A reaction node scores

    block(r) = mean x over its measured substrates - mean x over its measured products

(D46: a mean, not a sum, so a reaction with several products is not scored up for the count; an unmeasured
metabolite is left out rather than counted as unchanged; a side with nothing measured counts 0), with substrates and products read in the direction the network allows (a backward-only reaction swaps them);
a reversible reaction takes |block(r)|. A positive score is the footprint of a block at r: substrate up and/or
product down. A gene takes its best reaction; genes with no positive reaction score 0.

Boost. With the walk's gene ranks over a gene universe of n genes (unscored genes tied at the bottom),

    position(g) = 1 - (walk rank(g) - 1) / n
    boost(g)    = position(g) * (1 + lam * block(g)),   lam = 0.3

and genes are ranked by boost, highest first. Block evidence only lifts a gene; a gene with evidence on both
the walk and its own reaction rises above genes with only one.

Avoid steering (under test, after D44). Before the walk, the block score also steers walkers: at a metabolite a
walker picks the next reaction direction with weight exp(-beta * block score of that direction), so a blocked
reaction passes fewer walkers. beta = 0 is the plain walk. Default AVOID_BETA = 2: with the boost, top-1 hits
rise from 7 to 9-10 for any beta from 2 to 10 and the top 10 is flat (19-21); 2 is the smallest value giving the
full effect (tools/beta_high.py). Not a sharply determined parameter.

Polarity. Loss of function (LoF), the main list: sources = increased, block = substrate up / product down.
Gain of function (GoF), the mirror list: sources = decreased, x negated (block = product up / substrate down),
steering and boost the same. The GoF list is built in but not yet evaluated (only 3 gain-of-function studies).
"""
import dataclasses

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.stats import rankdata

LAMBDA = 0.3
AVOID_BETA = 2.0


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


def gof_x(x):
    """Gain-of-function polarity: x negated, so the block score reads product up / substrate down."""
    return {m: -v for m, v in x.items()}


def _measured(x, measured):
    """Measured metabolite nodes; without a list, the metabolites with a block value."""
    return set(x) if measured is None else set(measured) | set(x)


def side_mean(x, mets, measured):
    """Mean block value over the measured metabolites in `mets` (0 if none is measured)."""
    vals = [x.get(m, 0.0) for m in mets if m in measured]
    return sum(vals) / len(vals) if vals else 0.0


def steered_prep(graph, targets, x, beta, ws=None, measured=None):
    """prepare_walk for full absorption at `targets`, with a walker's choice of reaction direction at a metabolite
    weighted by exp(-beta * block score of that direction) (mean x of the side entered minus mean x of the side left,
    over measured metabolites; clipped at +-10). measured: measured metabolite nodes (default: those with a value).
    Pass the result to absorbing_walk(..., prep=...) with the same targets (or ground, when the ground absorbs)."""
    from .walk import prepare_walk, walk_states
    ws = walk_states(graph) if ws is None else ws
    targets = list(targets)
    prep = prepare_walk(graph, targets, {t: 1.0 for t in targets}, ws=ws)
    if beta == 0:
        return prep
    side = np.array([s != "product" for s in graph.edge_side])                 # edge on the substrate side
    em, er = graph.edges[:, 0], graph.edges[:, 1]
    meas = _measured(x, measured)
    xm = np.array([x.get(int(m), 0.0) for m in em])
    mm = np.array([int(m) in meas for m in em], float)
    sx, px_, sn, pn = (np.zeros(graph.n) for _ in range(4))
    np.add.at(sx, er, np.where(side, xm, 0.0)); np.add.at(sn, er, np.where(side, mm, 0.0))
    np.add.at(px_, er, np.where(side, 0.0, xm)); np.add.at(pn, er, np.where(side, 0.0, mm))
    vf = (np.divide(sx, sn, out=np.zeros_like(sx), where=sn > 0)               # forward block score per reaction
          - np.divide(px_, pn, out=np.zeros_like(px_), where=pn > 0))
    entry = ws.arc_sign > 0                                                     # metabolite -> reaction direction
    score = np.where(side[ws.arc_edge], vf[er[ws.arc_edge]], -vf[er[ws.arc_edge]])
    w = np.where(entry, np.exp(np.clip(-beta * score, -10, 10)), 1.0)
    W = np.bincount(ws.arc_u, weights=w, minlength=ws.n_states)
    live = np.zeros(ws.n_states, bool)
    live[prep.live_idx] = True
    q = (1.0 - prep.absorb[prep.au]) * w[live[ws.arc_u] & live[ws.arc_v]] / W[prep.au]
    nl = len(prep.live_idx)
    h, lu = np.zeros(ws.n_states), None
    if nl:
        Q = sp.csc_matrix((q, (prep.pos[prep.au], prep.pos[prep.av])), shape=(nl, nl))
        lu = splu((sp.identity(nl, format="csc") - Q).tocsc())
        h[prep.live_idx] = lu.solve(prep.absorb[prep.live_idx])
    return dataclasses.replace(prep, q=q, h=h, lu=lu)


def reaction_block(x, sides, measured=None):
    """{reaction node: block score} for every reaction node with a positive score.
    measured: measured metabolite nodes (default: those with a block value)."""
    meas = _measured(x, measured)
    out = {}
    for r, (s, p, rev) in sides.items():
        v = side_mean(x, s, meas) - side_mean(x, p, meas)
        v = abs(v) if rev else v
        if v > 1e-12:
            out[r] = v
    return out


def gene_block(x, sides, graph, universe, measured=None):
    """pd.Series over `universe`: each gene's best reaction block score (0 if none)."""
    best = {}
    for r, v in reaction_block(x, sides, measured).items():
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
