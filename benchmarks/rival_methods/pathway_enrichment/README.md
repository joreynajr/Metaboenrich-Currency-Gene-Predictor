# Pathway enrichment (MetaboAnalyst pathway analysis / mummichog) - RUN (reimplemented ORA)

Mummichog's distinctive step works on unannotated m/z peaks; our inputs are already identified metabolites, so the
applicable part is pathway over-representation, as in MetaboAnalyst. Hypergeometric test per Human-GEM subsystem
(universe = measured metabolites; hits = significant ones). A gene gets the best p of its pathways, so all genes
in a pathway tie: the method can say "this pathway", not "this enzyme". MetaboAnalyst's topology "impact" and
KEGG pathway set were not used (Human-GEM subsystems instead, so pathways and genes come from the same model).
Script: `run_pathway_ora.py` -> `ora_scores.tsv.gz`.
