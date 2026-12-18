"""Pathway over-representation analysis, as in MetaboAnalyst pathway analysis / mummichog's pathway step on
annotated metabolites, turned into a gene ranking.

Pathways: Human-GEM subsystems (metabolites of each subsystem's reactions in the MetaboCatalyst network).
Universe: the comparison's measured metabolites. Hits: its significant metabolites (the same increased and
decreased calls MetaboCatalyst uses). One-sided hypergeometric p per pathway. A gene takes the smallest p of
the pathways its reactions belong to (ties broken by the pathway's hit count). Genes in no pathway with a
measured metabolite cannot be scored. Mummichog's m/z-level matching is not used: the inputs are already
identified metabolites.

    python run_pathway_ora.py        (needs pandas, scipy)
Writes ora_scores.tsv.gz: label, ensembl, p, hits, pathway.
"""
from pathlib import Path

import pandas as pd
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
SH = HERE.parent / "_shared"


def main():
    units = pd.read_csv(SH / "units.tsv", sep="\t")
    ed = pd.read_csv(SH / "edges.tsv", sep="\t")
    gr = pd.read_csv(SH / "gene_reactions.tsv", sep="\t")
    rs = pd.read_csv(SH / "reaction_subsystems.tsv", sep="\t")
    pmets = rs.merge(ed, on="reaction").groupby("subsystem").metabolite.apply(set)
    gpath = gr.merge(rs, on="reaction")[["ensembl", "subsystem"]].drop_duplicates()
    out = []
    for lab in units.label:
        m = pd.read_csv(SH / "metabolites" / f"{lab}.tsv", sep="\t")
        U = set(m.node); H = set(m.node[m.role.isin(["source", "target"])])
        rows = []
        for s, ms in pmets.items():
            K = len(ms & U)
            if K == 0:
                continue
            k = len(ms & H)
            rows.append((s, hypergeom.sf(k - 1, len(U), K, len(H)) if k else 1.0, k))
        pp = pd.DataFrame(rows, columns=["subsystem", "p", "hits"])
        t = gpath.merge(pp, on="subsystem").sort_values(["p", "hits"], ascending=[True, False])
        t = t.drop_duplicates("ensembl").rename(columns={"subsystem": "pathway"})
        out.append(t.assign(label=lab))
        print(lab, len(pp), flush=True)
    pd.concat(out)[["label", "ensembl", "p", "hits", "pathway"]].to_csv(HERE / "ora_scores.tsv.gz", sep="\t",
                                                                          index=False)


if __name__ == "__main__":
    main()
