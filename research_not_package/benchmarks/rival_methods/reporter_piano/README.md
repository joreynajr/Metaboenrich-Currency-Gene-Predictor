# Reporter features (piano; Patil & Nielsen 2005) - RUN

Tool: Bioconductor `piano` 2.30 `runGSA(geneSetStat = "reporter", signifMethod = "nullDist")`, unmodified.
Classic use goes gene p-values -> reporter metabolites. Here it is run the other way, which piano allows: features
= measured metabolites (their DAA p-values), sets = candidate genes (the measured metabolites on each gene's
reactions). Score: background-corrected Stouffer Z; rank by non-directional p, then Z.
Limit: only genes with a measured metabolite on one of their reactions can be scored (causal gene scorable in
49 of 75 comparisons). Directional variants (up/down) were not used.
Script: `run_reporter.R` -> `reporter_scores.tsv.gz`.
