"""Sensitivity check: MetaboCatalyst with Reafect's truncation curve applied to |log2FC|.

Same rule as the Reafect check: T(v) = v^0.75 * a + v * (1 - a), a = 1 / (1 + e^(2 - v)), applied to every
|log2FC| MetaboCatalyst uses: the walk's release weights (phi) and the EFS inputs (x = +-|log2FC|, which also
steer the walk). Everything else is the final workflow: steered walk beta 2, capped at 12 reactions, combined
with the EFS at lambda 0.3. Settings are not re-tuned. The untruncated run is recomputed too and checked against
the stored ranks (results/beta_high, "walk 2").

    <repo>/.venv/Scripts/python.exe run_truncated.py [--workers 4]
Writes ranks.tsv.gz (columns <label>|plain, <label>|truncated; final ranks in the 1,060-gene universe)
and check.txt.
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "tools"))
import blend_walk as bw                     # noqa: E402

HERE = Path(__file__).resolve().parent
SH = HERE.parents[1] / "_shared"
BETA, LAM = 2.0, 0.3


def T(v):
    v = np.abs(np.asarray(v, float))
    a = 1 / (1 + np.exp(2 - v))
    return v ** 0.75 * a + v * (1 - a)


def truncated(u):
    return {**u, "phi": {k: float(T(v)) for k, v in u["phi"].items()}}


def walk_and_block(u, common):
    from metaboenrich.blend import gene_block, reaction_sides, steered_prep
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    from beta_high import _ranks
    W = bw._W
    model, g, ws, ev = W["model"], W["graph"], W["ws"], W["ev"]
    src, tgt, phi, ground = u["sources"], u["targets"], u["phi"], u["ground"]
    ground = [m for m in (ground or []) if m not in set(src) | set(tgt)]
    absorbers = tgt if tgt else (ground if src else [])
    x = bw.block_x(u)
    if not src or not (tgt or ground):
        w = _ranks(pd.Series(np.nan, index=common), common)
    else:
        prep = steered_prep(g, list(absorbers), x, BETA, ws, measured=u["measured"])
        res = absorbing_walk(g, src, tgt, phi, kappa=None, ground=ground, horizon=bw.CAP, prep=prep)
        rxn = reaction_table(node_table(g, res), g, model, set(src) | set(tgt), ["conductivity", "bottleneck"])
        w = _ranks(ev.gene_ranks(rxn, rxn.final_score)[0], common)
    b = gene_block(x, reaction_sides(g), g, common, measured=u["measured"])
    n = len(common)
    final = pd.Series(rankdata(-((1 - (w - 1) / n) * (1 + LAM * b)).values, method="average"), index=common)
    return w, final


def run(args):
    label, common = args
    u = bw._W["units"][label]
    w0, f0 = walk_and_block(u, common)
    _, f1 = walk_and_block(truncated(u), common)
    print(label, flush=True)
    return label, w0, f0, f1


def main():
    a = argparse.ArgumentParser(); a.add_argument("--workers", type=int, default=4)
    args = a.parse_args()
    import os; os.chdir(REPO)
    common = pd.read_csv(SH / "genes.tsv", sep="\t").ensembl.tolist()
    labels = pd.read_csv(SH / "units.tsv", sep="\t").label.tolist()
    with ProcessPoolExecutor(args.workers, initializer=bw._init) as ex:
        res = list(ex.map(run, [(l, common) for l in labels]))
    stored = pd.read_csv(REPO / "results/beta_high/ranks.tsv.gz", sep="\t", index_col=0).reindex(common)
    ours = pd.read_csv(SH / "ranks_ours.tsv.gz", sep="\t", index_col=0).reindex(common)
    out, bad = {}, []
    for label, w0, f0, f1 in res:
        out[f"{label}|plain"], out[f"{label}|truncated"] = f0, f1
        if not (np.allclose(w0.values, stored[f"{label}|walk 2"].values)
                and np.allclose(f0.values, ours[f"{label}|MetaboCatalyst"].values)):
            bad.append(label)
    pd.DataFrame(out, index=common).rename_axis("ensembl").to_csv(HERE / "ranks.tsv.gz", sep="\t")
    msg = f"plain rerun matches stored ranks in {len(labels) - len(bad)} of {len(labels)} comparisons; differ: {bad}"
    (HERE / "check.txt").write_text(msg + "\n"); print(msg)


if __name__ == "__main__":
    main()
