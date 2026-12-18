# Truncation sensitivity check

Cells: top 1 / top 10 / top 50 / median rank (1,060 genes).

| method | all (75) | inherited defects (18) | other perturbations (57) |
|---|---|---|---|
| Reafect (stored) | 3 / 22 / 34 / 107 | 2 / 7 / 10 / 21.5 | 1 / 15 / 24 / 223.5 |
| Reafect (rerun, Dec KEGG) | 3 / 22 / 33 / 108 | 2 / 7 / 10 / 21 | 1 / 15 / 23 / 227 |
| Reafect truncated | 2 / 23 / 33 / 98 | 1 / 7 / 10 / 34 | 1 / 16 / 23 / 232 |
| MetaboCatalyst | 9 / 21 / 36 / 65 | 3 / 7 / 9 / 59 | 6 / 14 / 27 / 65 |
| MetaboCatalyst truncated | 9 / 19 / 35 / 67 | 3 / 7 / 9 / 64.5 | 6 / 12 / 26 / 67 |

Study-level sign tests (A better - A worse, two-sided p):

| A vs B | all | inherited defects | other perturbations |
|---|---|---|---|
| Reafect truncated vs Reafect (rerun, Dec KEGG) | 13-13, p = 1 | 5-5, p = 1 | 9-8, p = 1 |
| Reafect (rerun, Dec KEGG) vs Reafect (stored) | 6-17, p = 0.035 | 2-6, p = 0.29 | 5-11, p = 0.21 |
| MetaboCatalyst truncated vs MetaboCatalyst | 7-19, p = 0.029 | 1-4, p = 0.38 | 6-15, p = 0.078 |
| MetaboCatalyst vs Reafect truncated | 29-21, p = 0.32 | 9-8, p = 1 | 21-13, p = 0.23 |
| MetaboCatalyst truncated vs Reafect truncated | 28-23, p = 0.58 | 8-9, p = 1 | 21-14, p = 0.31 |
| MetaboCatalyst vs Reafect (rerun, Dec KEGG) | 29-20, p = 0.25 | 8-8, p = 1 | 22-12, p = 0.12 |

Comparisons where truncation changed the causal gene's rank: Reafect 34, MetaboCatalyst 32 (of 75).
