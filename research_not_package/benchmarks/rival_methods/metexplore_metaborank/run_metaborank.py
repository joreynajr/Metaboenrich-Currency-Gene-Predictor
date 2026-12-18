"""MetaboRank-style network propagation (Frainay et al. 2019, MetExplore group), adapted to rank genes.

Personalized PageRank (damping 0.85) on the directed metabolite-reaction graph (MetaboCatalyst network:
Human-GEM, currency metabolites pruned, as MetExplore removes side compounds; reversible reactions both ways),
restarting at the comparison's significant metabolites (the same increased/decreased calls MetaboCatalyst
uses, uniform weights). As in MetaboRank, PageRank (forward) and CheiRank (PageRank on the reversed graph)
are both computed; a gene takes its best reaction under each, and its score is the mean of the two ranks.

    python run_metaborank.py         (needs pandas, networkx, scipy)
Writes metaborank_scores.tsv.gz: label, ensembl, pagerank, cheirank, score (lower = better).
"""
from pathlib import Path

import networkx as nx
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
SH = HERE.parent / "_shared"


def main():
    units = pd.read_csv(SH / "units.tsv", sep="\t")
    ed = pd.read_csv(SH / "edges.tsv", sep="\t")
    gr = pd.read_csv(SH / "gene_reactions.tsv", sep="\t")
    G = nx.DiGraph()
    for m, r, side, rev in ed.itertuples(index=False):
        a, b = (("m", m), ("r", r))
        G.add_edge(a, b) if side == "substrate" else G.add_edge(b, a)
        if rev:
            G.add_edge(b, a) if side == "substrate" else G.add_edge(a, b)
    R = G.reverse(copy=True)
    out = []
    for lab in units.label:
        m = pd.read_csv(SH / "metabolites" / f"{lab}.tsv", sep="\t")
        seeds = m.node[m.role.isin(["source", "target"])].tolist() or m.node.tolist()
        pers = {("m", int(s)): 1.0 for s in seeds if ("m", int(s)) in G}
        pr = nx.pagerank(G, alpha=0.85, personalization=pers, max_iter=500, tol=1e-10)
        cr = nx.pagerank(R, alpha=0.85, personalization=pers, max_iter=500, tol=1e-10)
        t = gr.assign(pr=[pr.get(("r", r), 0.0) for r in gr.reaction],
                      cr=[cr.get(("r", r), 0.0) for r in gr.reaction]).groupby("ensembl")[["pr", "cr"]].max()
        t["score"] = (rankdata(-t.pr) + rankdata(-t.cr)) / 2
        out.append(t.reset_index().assign(label=lab).rename(columns={"pr": "pagerank", "cr": "cheirank"}))
        print(lab, flush=True)
    pd.concat(out)[["label", "ensembl", "pagerank", "cheirank", "score"]].to_csv(
        HERE / "metaborank_scores.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    main()
