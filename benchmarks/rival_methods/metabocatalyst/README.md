# MetaboCatalyst (final workflow)

Steered walk (beta 2, capped at 12 reactions) combined with the Enzyme Function Score (lambda 0.3), as in
`docs/metabocatalyst.workflow.tex` . Code lives in the repo
(`metaboenrich/`, `tools/blend_walk.py`, `tools/beta_high.py`); the walk ranks are the stored
`results/beta_high/ranks.tsv.gz` ("walk 2"), and `_shared/export_inputs.py` applies the EFS combination.
Check: reproduces the methods note (top 1 / 10 / 50 = 9 / 21 / 36, median 65).

## Truncation check (truncation_test/)
`run_truncated.py` applies Reafect's truncation curve to every |log2FC| (walk weights and EFS), settings fixed;
the untruncated rerun matches the stored ranks in 75 of 75 (check.txt). Truncation is slightly worse (7-19
studies, p = 0.029), so the workflow stays as is. Summary: `../results/truncation_summary.md`.
