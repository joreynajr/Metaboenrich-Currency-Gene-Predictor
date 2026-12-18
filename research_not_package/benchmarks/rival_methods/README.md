# MetaboCatalyst vs rival methods (list from Joaquin)

Report: `MetaboCatalyst_rival_benchmark.pdf` (source `.tex` alongside). Numbers: `results/`.

Same test set for every method: 75 comparisons (52 studies) with a known causal gene, the same metabolite
calls, the same 1,060-gene ranking universe as the earlier Reafect head-to-head.

Order to rerun (repo Python = `<repo>/.venv/Scripts/python.exe`; R 4.6.1 with piano in `%TEMP%\ext\Rlib`):
1. `_shared/export_inputs.py` (repo Python): test units, metabolite tables, network, our ranks, Reafect ranks
2. `reporter_piano/run_reporter.R`, `metexplore_metaborank/run_metaborank.py`,
   `pathway_enrichment/run_pathway_ora.py`
3. `_shared/evaluate.py` -> `results/`
4. Truncation check: `reafect/truncation_test/`, `metabocatalyst/truncation_test/`, then `_shared/evaluate_truncation.py`

Each method folder has a README: what the tool needs, what was run, or why it could not be run on this data.
