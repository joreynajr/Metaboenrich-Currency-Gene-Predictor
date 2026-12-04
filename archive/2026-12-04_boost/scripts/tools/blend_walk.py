"""Three ways to put the block score and the walk capped at 12 into one list, head to head.

Block score as D38 N1: x = +|log2FC| for a significant increase, -|log2FC| for a significant decrease, 0 otherwise;
a reaction scores substrate-side x minus product-side x in the direction the network allows (reversible: absolute
value); a gene takes its best reaction. Walk = D41 cap 12 (stored ranks, results/budget_curve). Rules fixed before
running; each has a 3-value grid:
- guided: block-guided walk. A walker on a metabolite picks the next reaction direction with weight
  exp(beta * score of that direction), score = x entering minus x leaving (block pattern > 0, contradicted < 0;
  beta * score clipped at +-10); reaction -> product steps unchanged. Then the walk capped at 12 as before.
  beta = 0.5, 1, 2 (beta = 0 is the plain walk).
- boost: gene score = (1 - (cap-12 rank - 1) / n genes) * (1 + lambda * block score). lambda = 0.1, 0.3, 1.
- switch: one list per comparison. If the comparison's largest block score has permutation p <= alpha (B = 500
  shuffles of x over the measured metabolites, Phipson-Smyth p, seed fixed per comparison), block-scored genes come
  first by block score, then the rest by cap-12 rank; otherwise the cap-12 list. alpha = 0.01, 0.05, 0.2.
Honest estimate per method: leave-one-cluster-out, picking the grid value with the lowest mean log2 cluster-median
rank on the other clusters (as D41). Head to head with the cluster sign test (two-sided, p < 0.05): each method
against cap 12, the three against each other, against block + cap 12 by better rank (two lists, two chances) and
against Reafect. Judged on the test set, so nothing here is a default until confirmed on new comparisons.

    python tools/blend_walk.py [--workers 6]

Writes results/blend_walk/: ranks.tsv.gz, per_unit.tsv, summary.md.
"""
import argparse
import dataclasses
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "tools"))
from signed_walk import paired                           # noqa: E402

BETAS, LAMBDAS, ALPHAS, B = (0.5, 1.0, 2.0), (0.1, 0.3, 1.0), (0.01, 0.05, 0.2), 500
CAP = ("steps", 12)
_W = {}


def block_x(u):
    return {**{m: abs(u["phi"][m]) for m in u["sources"]}, **{m: -abs(u["phi"][m]) for m in u["targets"]}}


def guided_prep(graph, ws, targets, x, beta):
    """prepare_walk for full absorption at `targets`, with walker choices at metabolites weighted by the block
    pattern of the reaction direction entered."""
    from metaboenrich.walk import prepare_walk
    prep = prepare_walk(graph, targets, {t: 1.0 for t in targets}, ws=ws)
    side = np.array([s != "product" for s in graph.edge_side])                 # edge is on the substrate side
    em, er = graph.edges[:, 0], graph.edges[:, 1]
    xm = np.array([x.get(int(m), 0.0) for m in em])
    vf = np.zeros(graph.n)                                                      # forward block score per reaction
    np.add.at(vf, er, np.where(side, xm, -xm))
    entry = ws.arc_sign > 0                                                     # metabolite -> reaction direction
    score = np.where(side[ws.arc_edge], vf[er[ws.arc_edge]], -vf[er[ws.arc_edge]])
    w = np.where(entry, np.exp(np.clip(beta * score, -10, 10)), 1.0)
    W = np.bincount(ws.arc_u, weights=w, minlength=ws.n_states)
    keep_w = w[_kept(ws, prep)]
    q = (1.0 - prep.absorb[prep.au]) * keep_w / W[prep.au]
    nl = len(prep.live_idx)
    h = np.zeros(ws.n_states); lu = None
    if nl:
        Q = sp.csc_matrix((q, (prep.pos[prep.au], prep.pos[prep.av])), shape=(nl, nl))
        lu = splu((sp.identity(nl, format="csc") - Q).tocsc())
        h[prep.live_idx] = lu.solve(prep.absorb[prep.live_idx])
    return dataclasses.replace(prep, q=q, h=h, lu=lu)


def _kept(ws, prep):
    """Mask of walk arcs prepare_walk kept (both ends live), in ws order."""
    live = np.zeros(ws.n_states, bool); live[prep.live_idx] = True
    return live[ws.arc_u] & live[ws.arc_v]


def _init():
    os.chdir(ROOT)
    from correction_eval import Evaluator
    from metaboenrich.daa import load_name_bridge
    from metaboenrich.walk import walk_states
    from null_calibration import Calibrator
    from reafect_bench import _network
    from signed_walk import unit_inputs
    model, g = _network()
    bridge = load_name_bridge("data/id_translation.csv")
    _W.update(model=model, graph=g, ws=walk_states(g), units=unit_inputs(model, g, bridge),
              ev=Evaluator(model, g, bridge, Calibrator(g, None, "flow"), "walk", "increased"))


def run_guided(args):
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    label, common, betas = args
    model, g, ws, ev, u = _W["model"], _W["graph"], _W["ws"], _W["ev"], _W["units"][label]
    src, tgt, phi, ground = u["sources"], u["targets"], u["phi"], u["ground"]
    ground = [m for m in (ground or []) if m not in set(src) | set(tgt)]
    absorbers = tgt if tgt else (ground if src else [])
    out = {}
    for beta in betas:
        if not src or not (tgt or ground):                     # as the stored cap-12 walk
            s = pd.Series(np.nan, index=common)
        else:
            prep = guided_prep(g, ws, list(absorbers), block_x(u), beta)
            res = absorbing_walk(g, src, tgt, phi, kappa=None, ground=ground, horizon=CAP, prep=prep)
            rxn = reaction_table(node_table(g, res), g, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
            s = ev.gene_ranks(rxn, rxn.final_score)[0].reindex(common).astype(float)
        out[beta] = pd.Series(rankdata(s.fillna(np.inf).values, method="average"), index=common)
    print(label, flush=True)
    return label, out


def block_tables(graph, sides, common):
    """Sparse reaction x metabolite matrix of the block score, reversible mask, and reaction -> shared-list genes."""
    rows, cols, vals, rev, rx = [], [], [], [], []
    cset = set(common)
    for k, (r, (s, p, rv)) in enumerate(sorted(sides.items())):
        rx.append(r); rev.append(rv)
        for m in s:
            rows.append(k); cols.append(m); vals.append(1.0)
        for m in p:
            rows.append(k); cols.append(m); vals.append(-1.0)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(len(rx), graph.n))
    genes = [[e for e in graph.reaction_genes[r] if e in cset] for r in rx]
    return A, np.array(rev), genes


def block_scores(A, rev, genes, x, common):
    xv = np.zeros(A.shape[1])
    for m, v in x.items():
        xv[m] = v
    v = A @ xv
    v = np.where(rev, np.abs(v), v)
    best = {}
    for k in np.flatnonzero(v > 1e-12):
        for e in genes[k]:
            best[e] = max(best.get(e, 0.0), v[k])
    return pd.Series({e: best.get(e, 0.0) for e in common})


def switch_p(A, rev, genes, x, measured, seed):
    """Permutation p of the largest block score among reactions with a shared-list gene."""
    elig = np.array([bool(gs) for gs in genes])
    meas = np.array(sorted(measured))
    vals = np.array([x.get(m, 0.0) for m in meas])
    def top(V):
        V = np.where(rev[:, None], np.abs(V), V)
        return V[elig].max(axis=0)
    X = np.zeros((A.shape[1], 1)); X[meas, 0] = vals
    obs = top(A @ X)[0]
    rng = np.random.default_rng(seed)
    X = np.zeros((A.shape[1], B))
    for b in range(B):
        X[meas, b] = rng.permutation(vals)
    null = top(A @ X)
    return obs, (1 + int((null >= obs - 1e-12).sum())) / (B + 1)


def loco(d, cols):
    """Per held-out cluster, the column with the lowest mean log2 cluster-median rank on the other clusters."""
    cm = d.groupby("cluster")[cols].median().apply(np.log2)
    return {c: cm.drop(c).mean().idxmin() for c in cm.index}


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/blend_walk"))
    a.add_argument("--workers", type=int, default=6)
    a.add_argument("--only", nargs="*", help="labels to run (check)")
    a.add_argument("--check", action="store_true", help="beta = 0 must reproduce the stored cap-12 ranks")
    args = a.parse_args(argv)
    os.chdir(ROOT)
    from fusion_walk import fuse
    from signed_local import local_ranks, reaction_sides
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    _init()
    g, units = _W["graph"], _W["units"]
    U = Path(args.units)
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    if args.only:
        pu = pu[pu.label.isin(args.only)]
    cr = pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0)
    common = list(cr.index); n = len(common)
    bc = pd.read_csv(ROOT / "results/budget_curve/ranks.tsv.gz", sep="\t", index_col=0)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    sides = reaction_sides(g)
    A, rev, genes = block_tables(g, sides, common)
    if args.check:
        for lab in pu.label:
            r0 = run_guided((lab, common, (0.0,)))[1][0.0]
            st = bc[f"{lab}|cap 12"].reindex(common)
            print(lab, 'spearman vs stored cap 12', round(r0.corr(st, method='spearman'), 6))
        return
    with ProcessPoolExecutor(args.workers, initializer=_init) as ex:
        guided = dict(ex.map(run_guided, [(lab, common, BETAS) for lab in pu.label]))
    shared, rows = {}, []
    for i, r in enumerate(pu.itertuples()):
        u = units[r.label]; x = block_x(u)
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in cr.index]
        cap = bc[f"{r.label}|cap 12"].reindex(common).astype(float)
        blk = block_scores(A, rev, genes, x, common)
        brank = local_ranks(x, sides, g, common)[0]
        assert (rankdata(-blk.values, method="average")[blk.values > 0] == brank.values[blk.values > 0]).all()
        cols = {"cap12": cap, "best F1": fuse(cap, brank)[0], "block": brank}
        for beta in BETAS:
            cols[f"guided {beta:g}"] = guided[r.label][beta]
        pct = 1.0 - (cap - 1.0) / n
        for lam in LAMBDAS:
            cols[f"boost {lam:g}"] = pd.Series(rankdata(-(pct * (1 + lam * blk)).values, method="average"), index=common)
        obs, p = switch_p(A, rev, genes, x, set(u["measured"]), seed=i) if x else (0.0, 1.0)
        first = pd.Series(np.where(blk > 0, -blk.values - 1e6, cap.values), index=common)
        block_first = pd.Series(rankdata(first.values, method="average"), index=common)
        for al in ALPHAS:
            cols[f"switch {al:g}"] = block_first if p <= al else cap
        row = {"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation, "causal_genes": r.causal_genes,
               "block top score": obs, "block p": p, "Reafect": r.reafect_common_rank}
        for c, s in cols.items():
            shared[f"{r.label}|{c}"] = s
            row[c] = min(s[e] for e in ce)
        rows.append(row)
    d = pd.DataFrame(rows)
    fams = {"guided": [f"guided {b:g}" for b in BETAS], "boost": [f"boost {l:g}" for l in LAMBDAS],
            "switch": [f"switch {a:g}" for a in ALPHAS]}
    picks = {}
    for f, cs in fams.items():
        pk = loco(d, cs)
        picks[f] = pd.Series(pk).value_counts().to_dict()
        d[f"{f} LOCO"] = [d.loc[k, pk[c]] for k, c in zip(d.index, d.cluster)]
    pd.DataFrame(shared).rename_axis("ensembl_id").to_csv(out / "ranks.tsv.gz", sep="\t")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    show = ["cap12", *[c for cs in fams.values() for c in cs], "guided LOCO", "boost LOCO", "switch LOCO",
            "best F1", "block", "Reafect"]
    L = ["# MetaboCatalyst: block score and walk capped at 12 in one list", "",
         f"{len(d)} comparisons, {d.cluster.nunique()} studies, shared list of {n} genes; lower rank is better. "
         "Judged on the test set. 'best F1' gives each gene the better of two ranks (two chances).", "",
         "| method | top 1 | top 10 | top 20 | top 50 | median |", "|---|---|---|---|---|---|"]
    for c in show:
        L.append(f"| {c} | " + " | ".join(str(int((d[c] <= k).sum())) for k in (1, 10, 20, 50)) + f" | {d[c].median():g} |")
    L += ["", f"Leave-one-cluster-out picks (clusters): {picks}", "",
          f"Switch: comparisons with block p <= 0.01 / 0.05 / 0.2: "
          + " / ".join(str(int((d['block p'] <= a_).sum())) for a_ in ALPHAS), "",
          "| A vs B | comparisons A better / worse / tied | clusters A better / worse | p |", "|---|---|---|---|"]
    pairs = [(f"{f} LOCO", o) for f in fams for o in ("cap12", "best F1", "Reafect")]
    pairs += [("guided LOCO", "boost LOCO"), ("guided LOCO", "switch LOCO"), ("boost LOCO", "switch LOCO")]
    pairs += [(c, "cap12") for cs in fams.values() for c in cs]
    for x_, y_ in pairs:
        w, l, t, cw, cl, p = paired(d, x_, y_)
        L.append(f"| {x_} vs {y_} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
