# MetExplore - MetaboRank network propagation (Frainay et al. 2019) - RUN (reimplemented)

MetExplore is a web platform; its propagation method, MetaboRank, is a personalized PageRank from the
measured "fingerprint" metabolites, combined with CheiRank (PageRank on the reversed graph). Reimplemented in
Python (networkx) on the same pruned Human-GEM network (MetExplore also removes side compounds); seeds = the
significant metabolites, damping 0.85. MetaboRank ranks metabolites; here reactions are ranked the same way and a
gene takes its best reaction; final score = mean of its PageRank and CheiRank ranks.
Not run: MetExplore's subnetwork extraction (lightest paths / Steiner tree) - it returns a subnetwork, not a
ranking. Script: `run_metaborank.py` -> `metaborank_scores.tsv.gz`.
