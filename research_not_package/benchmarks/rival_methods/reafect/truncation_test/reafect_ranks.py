"""Gene ranks in the shared 1,060-gene universe from a Reafect work dir, exactly as the head-to-head
(tools/reafect_bench.py units-compare: best EC rank per gene, re-ranked with average ties, unscored genes tied at
the tail). Checked by rebuilding the original run (reafect_work_d43) and comparing with the stored ranks.

    <repo>/.venv/Scripts/python.exe reafect_ranks.py
Writes ranks.tsv.gz (columns <label>|original, <label>|truncated) and check.txt.
"""
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
from reafect_bench import _ec_genes, reafect_unit_ranks     # noqa: E402

EXT = Path(tempfile.gettempdir()) / "ext"          # Reafect clone, its venv and work dirs (outside the repo)
HERE = Path(__file__).resolve().parent
SH = HERE.parents[1] / "_shared"


def main():
    common = pd.read_csv(SH / "genes.tsv", sep="\t").ensembl.tolist()
    labels = pd.read_csv(SH / "units.tsv", sep="\t").label.tolist()
    sym = pd.read_csv(REPO / "results/reafect_bench/units/ours_ranks.tsv.gz", sep="\t", index_col=0,
                      usecols=[0, 1]).symbol
    ens_of = {}
    for e, s in sym.items():
        ens_of.setdefault(s, e)
    ens_of.setdefault("MUT", ens_of.get("MMUT"))
    ec_genes = _ec_genes(str(EXT / "Reafect"))
    out = {}
    for tag, work in (("original", EXT / "reafect_work_d43"), ("truncated", EXT / "reafect_work_trunc")):
        for lab in labels:
            x = reafect_unit_ranks(work, lab, ec_genes, ens_of)
            v = pd.Series(x["gene_rank"] if x else {}, dtype=float).reindex(common).fillna(np.inf)
            out[f"{lab}|{tag}"] = pd.Series(rankdata(v.values, method="average"), index=common)
    d = pd.DataFrame(out, index=common).rename_axis("ensembl")
    d.to_csv(HERE / "ranks.tsv.gz", sep="\t")
    stored = pd.read_csv(SH / "ranks_ours.tsv.gz", sep="\t", index_col=0).reindex(common)
    bad = [l for l in labels if not np.allclose(d[f"{l}|original"], stored[f"{l}|Reafect"])]
    msg = f"original rebuilt = stored Reafect ranks in {len(labels) - len(bad)} of {len(labels)}; differ: {bad}"
    (HERE / "check.txt").write_text(msg + "\n"); print(msg)


if __name__ == "__main__":
    main()
