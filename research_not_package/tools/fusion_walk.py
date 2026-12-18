"""Local evidence and the walk side by side, neither above the other (D37).

From the stored shared-list ranks: walk = walk_up, local = one-hop neighbour (genes touching no hit have no local
rank). Rules fixed in D37:
    F1  order by min(walk rank, local rank), ties by the other rank
    F2  reciprocal rank fusion 1/(60 + walk) + 1/(60 + local), local term 0 without a local rank

    python tools/fusion_walk.py

Writes results/fusion_walk/: per_unit.tsv, summary.md.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))
from signed_walk import paired                           # noqa: E402

K = 60
COLS = ["walk", "local", "F1", "F2", "Reafect"]
LABEL = {"walk": "walk (sources = increased)", "local": "one-hop neighbour", "F1": "F1 better rank",
         "F2": "F2 reciprocal rank fusion", "Reafect": "Reafect"}


def fuse(walk, nb):
    """F1 and F2 ranks over the shared list; nb tied at its maximum = no local rank."""
    local = nb.where(nb < nb.max(), np.inf) if (nb == nb.max()).sum() > 1 else nb
    best, other = np.minimum(walk, local), np.maximum(walk, local)
    order = pd.DataFrame({"b": best, "o": other}).sort_values(["b", "o"])
    key = order.groupby(["b", "o"], sort=False).ngroup()                 # equal (b, o) share a rank
    f1 = pd.Series(rankdata(key.values, method="average"), index=order.index).reindex(walk.index)
    rrf = 1.0 / (K + walk) + np.where(np.isfinite(local), 1.0 / (K + local), 0.0)
    f2 = pd.Series(rankdata(-rrf, method="average"), index=walk.index)
    return f1, f2, int(np.isfinite(local).sum())


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/fusion_walk"))
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    pu = pd.read_csv(Path(args.units) / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(Path(args.units) / "common_ranks.tsv.gz", sep="\t", index_col=0)
    sym = pd.read_csv(Path(args.units) / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    cg = ROOT / "results/walk_up_vs_reafect/genes.xlsx"
    near = (pd.read_excel(cg, sheet_name="causal gene per comparison").drop_duplicates("comparison")
            .set_index("comparison")["uses a changed metabolite"] if cg.exists() else pd.Series(dtype=bool))
    rows = []
    for r in pu.itertuples():
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in cr.index]
        walk, nb = cr[f"{r.label}|walk_up"], cr[f"{r.label}|neighbour"]
        f1, f2, n_local = fuse(walk, nb)
        rows.append({"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation,
                     "causal_genes": r.causal_genes, "uses a changed metabolite": near.get(r.label, np.nan),
                     "genes with a local rank": n_local, "walk": min(walk[e] for e in ce),
                     "local": min(nb[e] for e in ce), "F1": min(f1[e] for e in ce), "F2": min(f2[e] for e in ce),
                     "Reafect": r.reafect_common_rank, "stored walk_up": r.walk_up_common_rank})
    d = pd.DataFrame(rows)
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    (out / "summary.md").write_text(summary(d), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def summary(d):
    L = ["# MetaboCatalyst: local evidence and the walk side by side (D37)", "",
         f"{len(d)} comparisons, shared list of 1,060 genes. Rules fixed in D37 before running. Lower rank is better.",
         "", f"Walk ranks match the stored head-to-head in {int((d.walk == d['stored walk_up']).sum())} of {len(d)}. "
         f"Genes with a local rank (touch a hit): median {d['genes with a local rank'].median():g} per comparison.", "",
         "## Causal gene in the top k", "", "| ranking | top 1 | top 10 | top 50 | median rank |", "|---|---|---|---|---|"]
    for c_ in COLS:
        L.append(f"| {LABEL[c_]} | " + " | ".join(str(int((d[c_] <= k).sum())) for k in (1, 10, 50))
                 + f" | {d[c_].median():g} |")
    L += ["", "## Against the walk (the D37 rule), the neighbour and Reafect", "",
          "| ranking | vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |",
          "|---|---|---|---|---|"]
    for v in ["F1", "F2"]:
        for ref in ["walk", "local", "Reafect"]:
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
