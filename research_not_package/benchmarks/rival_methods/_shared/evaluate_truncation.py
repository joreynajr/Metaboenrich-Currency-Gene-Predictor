"""Truncation sensitivity check: Reafect and MetaboCatalyst with and without Reafect's z-score truncation curve.

Reafect: 'stored' = the head-to-head run (KEGG downloaded November); 'rerun' = Reafect on the KEGG maps rebuilt
2026-12-03 (D43), the same maps the truncated run used, so rerun vs truncated isolates the truncation.
MetaboCatalyst: plain vs |log2FC| truncated (metabocatalyst/truncation_test).

    python evaluate_truncation.py   -> ../results/truncation_per_unit.tsv, truncation_summary.md
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

SH = Path(__file__).resolve().parent
TOP = SH.parent
COLS = {"Reafect (stored)": ("ours", "Reafect"), "Reafect (rerun, Dec KEGG)": ("rf", "original"),
        "Reafect truncated": ("rf", "truncated"), "MetaboCatalyst": ("mc", "plain"),
        "MetaboCatalyst truncated": ("mc", "truncated")}


def main():
    u = pd.read_csv(SH / "units.tsv", sep="\t")
    src = {"ours": pd.read_csv(SH / "ranks_ours.tsv.gz", sep="\t", index_col=0),
           "rf": pd.read_csv(TOP / "reafect/truncation_test/ranks.tsv.gz", sep="\t", index_col=0),
           "mc": pd.read_csv(TOP / "metabocatalyst/truncation_test/ranks.tsv.gz", sep="\t", index_col=0)}
    rows = []
    for r in u.itertuples():
        ce = r.causal_ensembl.split(";")
        rows.append({"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation,
                     **{m: min(src[k].loc[e, f"{r.label}|{c}"] for e in ce) for m, (k, c) in COLS.items()}})
    d = pd.DataFrame(rows)
    d.to_csv(TOP / "results/truncation_per_unit.tsv", sep="\t", index=False)
    subsets = {"all": d, "inherited defects": d[d.perturbation == "inherited defect"],
               "other perturbations": d[d.perturbation != "inherited defect"]}
    L = ["# Truncation sensitivity check", "", "Cells: top 1 / top 10 / top 50 / median rank (1,060 genes).", "",
         "| method | " + " | ".join(f"{k} ({len(s)})" for k, s in subsets.items()) + " |",
         "|---|" + "---|" * len(subsets)]
    for m in COLS:
        cells = []
        for s in subsets.values():
            v = s[m]
            cells.append(f"{(v <= 1).sum()} / {(v <= 10).sum()} / {(v <= 50).sum()} / {v.median():g}")
        L.append(f"| {m} | " + " | ".join(cells) + " |")
    L += ["", "Study-level sign tests (A better - A worse, two-sided p):", "",
          "| A vs B | " + " | ".join(subsets) + " |", "|---|" + "---|" * len(subsets)]
    pairs = [("Reafect truncated", "Reafect (rerun, Dec KEGG)"), ("Reafect (rerun, Dec KEGG)", "Reafect (stored)"),
             ("MetaboCatalyst truncated", "MetaboCatalyst"), ("MetaboCatalyst", "Reafect truncated"),
             ("MetaboCatalyst truncated", "Reafect truncated"), ("MetaboCatalyst", "Reafect (rerun, Dec KEGG)")]
    for a, b in pairs:
        cells = []
        for s in subsets.values():
            cm = s.groupby("cluster")[[a, b]].median()
            w, l = int((cm[a] < cm[b]).sum()), int((cm[a] > cm[b]).sum())
            cells.append(f"{w}-{l}, p = {binomtest(w, w + l).pvalue:.2g}" if w + l else "all tied")
        L.append(f"| {a} vs {b} | " + " | ".join(cells) + " |")
    ch = {m: int((d[m] != d[b]).sum()) for m, b in (("Reafect truncated", "Reafect (rerun, Dec KEGG)"),
                                                    ("MetaboCatalyst truncated", "MetaboCatalyst"))}
    L += ["", f"Comparisons where truncation changed the causal gene's rank: Reafect {ch['Reafect truncated']}, "
          f"MetaboCatalyst {ch['MetaboCatalyst truncated']} (of {len(d)})."]
    (TOP / "results/truncation_summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
