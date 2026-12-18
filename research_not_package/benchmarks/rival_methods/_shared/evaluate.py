"""Score every method on the same 75 comparisons and the same 1,060-gene universe, and write the comparison.

    python evaluate.py      (after export_inputs.py and each method's run script)
Writes ../results/: per_unit.tsv (causal gene's best rank per method), summary.tsv, sign_tests.tsv, coverage.tsv.
Rank: each method's full gene list re-ranked inside the shared universe (average ties); genes a method cannot
score tie at the bottom, the same penalty for every method (as in the Reafect head-to-head).
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, rankdata

SH = Path(__file__).resolve().parent
TOP = SH.parent
RES = TOP / "results"
OURS = ["MetaboCatalyst", "Current flow"]
RIVALS = ["Reafect", "Reporter (piano)", "MetaboRank (MetExplore)", "Pathway ORA (MetaboAnalyst)"]
METHODS = OURS + RIVALS


def universe_rank(scored, genes, key_cols, ascending):
    """Average ranks over `genes`; `scored` is indexed by ensembl with sort keys; unscored tie at the end."""
    s = scored.reindex(genes)
    ok = s[key_cols[0]].notna()
    order = s[ok].sort_values(key_cols, ascending=ascending)
    keys = list(map(tuple, order[key_cols].values))
    pos = np.arange(1, len(order) + 1, dtype=float)
    r = pd.Series(pos, index=order.index)
    i = 0                                        # average ranks over identical keys
    while i < len(keys):
        j = i
        while j + 1 < len(keys) and keys[j + 1] == keys[i]:
            j += 1
        r.iloc[i:j + 1] = pos[i:j + 1].mean()
        i = j + 1
    n_ok, n = ok.sum(), len(genes)
    return r.reindex(genes).fillna((n_ok + 1 + n) / 2), set(order.index)


def main():
    RES.mkdir(exist_ok=True)
    units = pd.read_csv(SH / "units.tsv", sep="\t")
    genes = pd.read_csv(SH / "genes.tsv", sep="\t").ensembl.tolist()
    ours = pd.read_csv(SH / "ranks_ours.tsv.gz", sep="\t", index_col=0)
    rep = pd.read_csv(TOP / "reporter_piano" / "reporter_scores.tsv.gz", sep="\t")
    mr = pd.read_csv(TOP / "metexplore_metaborank" / "metaborank_scores.tsv.gz", sep="\t")
    ora = pd.read_csv(TOP / "pathway_enrichment" / "ora_scores.tsv.gz", sep="\t")
    rows, cov = [], []
    for u in units.itertuples():
        ce = u.causal_ensembl.split(";")
        rk = {m: ours[f"{u.label}|{m}"] for m in ("MetaboCatalyst", "Current flow", "Reafect")}
        sc = {}
        rk["Reporter (piano)"], sc["Reporter (piano)"] = universe_rank(
            rep[rep.label == u.label].set_index("ensembl"), genes, ["p_nondir", "stat"], [True, False])
        rk["MetaboRank (MetExplore)"], sc["MetaboRank (MetExplore)"] = universe_rank(
            mr[mr.label == u.label].set_index("ensembl"), genes, ["score"], [True])
        rk["Pathway ORA (MetaboAnalyst)"], sc["Pathway ORA (MetaboAnalyst)"] = universe_rank(
            ora[ora.label == u.label].set_index("ensembl"), genes, ["p", "hits"], [True, False])
        rows.append({"label": u.label, "cluster": u.cluster, "perturbation": u.perturbation,
                     "causal_genes": u.causal_genes, **{m: min(rk[m][e] for e in ce) for m in METHODS}})
        cov.append({"label": u.label, "causal_genes": u.causal_genes,
                    **{m: any(e in sc[m] for e in ce) for m in sc}})
    d = pd.DataFrame(rows); d.to_csv(RES / "per_unit.tsv", sep="\t", index=False)
    c = pd.DataFrame(cov); c.to_csv(RES / "coverage.tsv", sep="\t", index=False)
    subsets = {"all": d, "inherited defects": d[d.perturbation == "inherited defect"],
               "other perturbations": d[d.perturbation != "inherited defect"]}
    summ, sign = [], []
    for sname, s in subsets.items():
        for m in METHODS:
            v = s[m].astype(float)
            summ.append({"subset": sname, "comparisons": len(s), "studies": s.cluster.nunique(), "method": m,
                         "top 1": int((v <= 1).sum()), "top 10": int((v <= 10).sum()),
                         "top 20": int((v <= 20).sum()), "top 50": int((v <= 50).sum()),
                         "median rank": float(np.median(v)), "mean percentile": float((100 * v / len(genes)).mean())})
        cm = s.groupby("cluster")[METHODS].median()
        for a in OURS:
            for b in METHODS:
                if a == b or (a == "Current flow" and b == "MetaboCatalyst"):
                    continue
                w, l = int((cm[a] < cm[b]).sum()), int((cm[a] > cm[b]).sum())
                sign.append({"subset": sname, "ours": a, "vs": b, "studies better": w, "studies worse": l,
                             "tied": len(cm) - w - l, "p (two-sided sign test)": binomtest(w, w + l).pvalue if w + l else 1.0})
    pd.DataFrame(summ).to_csv(RES / "summary.tsv", sep="\t", index=False)
    pd.DataFrame(sign).to_csv(RES / "sign_tests.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False)); print(pd.DataFrame(sign).to_string(index=False))
    print(c[[k for k in c.columns if k not in ("label", "causal_genes")]].sum())


if __name__ == "__main__":
    main()
