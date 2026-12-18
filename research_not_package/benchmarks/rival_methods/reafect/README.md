# Reafect (Bongaerts et al. 2022)

Already benchmarked in the repo (`tools/reafect_bench.py`; earlier report copied here as
`earlier_head_to_head_report.md`). Reafect is "all rights reserved", so none of its code is copied here: it was
run from its own clone (`%TEMP%\ext\Reafect`, own venv) on KEGG ids converted from our tables.
Reproduction on its own published data passed first (top-5% rate 78% vs 81% published, Bongaerts; 75% vs 74%,
Miller). Input: KEGG z-scores, all measured metabolites. It scores the causal gene in 61 of 75 comparisons.
Its ranks enter this benchmark via `_shared/export_inputs.py` (column `<unit>|Reafect`).

## Truncation check (truncation_test/)
`prepare_truncated.py` passes our z inputs through Reafect's notebook truncation into a new work dir
(`%TEMP%\ext\reafect_work_trunc`, KEGG maps from the December rebuild, D43); Reafect then ran unchanged
(`tools/reafect_bench.py reafect-units`, 0 failures). `reafect_ranks.py` builds the 1,060-gene ranks for the
untruncated December rerun and the truncated run. Note (check.txt): the December rerun differs slightly from the
stored November ranks (new KEGG download); the causal gene's rank is equal in 46 of 75. Result: truncation
changes nothing overall (13-13 studies). Summary: `../results/truncation_summary.md`.
