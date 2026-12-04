# MetaboCatalyst: block score and walk capped at 12 in one list

75 comparisons, 52 studies, shared list of 1060 genes; lower rank is better. Judged on the test set. 'best F1' gives each gene the better of two ranks (two chances).

| method | top 1 | top 10 | top 20 | top 50 | median |
|---|---|---|---|---|---|
| cap12 | 3 | 15 | 17 | 30 | 113 |
| guided 0.5 | 3 | 11 | 15 | 29 | 119 |
| guided 1 | 4 | 11 | 15 | 27 | 121 |
| guided 2 | 4 | 13 | 16 | 28 | 138 |
| boost 0.1 | 7 | 21 | 27 | 34 | 68 |
| boost 0.3 | 7 | 21 | 26 | 35 | 72 |
| boost 1 | 7 | 21 | 26 | 34 | 77 |
| switch 0.01 | 3 | 15 | 17 | 30 | 113 |
| switch 0.05 | 3 | 15 | 17 | 30 | 113 |
| switch 0.2 | 2 | 15 | 17 | 30 | 113 |
| guided LOCO | 3 | 11 | 15 | 27 | 121 |
| boost LOCO | 7 | 21 | 26 | 35 | 72 |
| switch LOCO | 3 | 15 | 17 | 30 | 113 |
| best F1 | 6 | 20 | 26 | 34 | 69 |
| block | 4 | 19 | 23 | 27 | 540 |
| Reafect | 3 | 22 | 28 | 34 | 107 |

Leave-one-cluster-out picks (clusters): {'guided': {'guided 1': 51, 'guided 0.5': 1}, 'boost': {'boost 0.3': 52}, 'switch': {'switch 0.05': 51, 'switch 0.01': 1}}

Switch: comparisons with block p <= 0.01 / 0.05 / 0.2: 2 / 4 / 5

| A vs B | comparisons A better / worse / tied | clusters A better / worse | p |
|---|---|---|---|
| guided LOCO vs cap12 | 22 / 34 / 19 | 17 / 23 | 0.43 |
| guided LOCO vs best F1 | 38 / 32 / 5 | 28 / 20 | 0.312 |
| guided LOCO vs Reafect | 35 / 38 / 2 | 22 / 28 | 0.48 |
| boost LOCO vs cap12 | 27 / 42 / 6 | 17 / 32 | 0.0444 |
| boost LOCO vs best F1 | 44 / 12 / 19 | 31 / 8 | 0.000294 |
| boost LOCO vs Reafect | 42 / 30 / 3 | 27 / 22 | 0.568 |
| switch LOCO vs cap12 | 0 / 3 / 72 | 0 / 3 | 0.25 |
| switch LOCO vs best F1 | 44 / 23 / 8 | 31 / 14 | 0.0161 |
| switch LOCO vs Reafect | 35 / 38 / 2 | 22 / 28 | 0.48 |
| guided LOCO vs boost LOCO | 31 / 41 / 3 | 22 / 27 | 0.568 |
| guided LOCO vs switch LOCO | 23 / 33 / 19 | 18 / 22 | 0.636 |
| boost LOCO vs switch LOCO | 30 / 39 / 6 | 20 / 29 | 0.253 |
| guided 0.5 vs cap12 | 20 / 33 / 22 | 14 / 23 | 0.188 |
| guided 1 vs cap12 | 22 / 34 / 19 | 17 / 23 | 0.43 |
| guided 2 vs cap12 | 23 / 34 / 18 | 16 / 23 | 0.337 |
| boost 0.1 vs cap12 | 27 / 36 / 12 | 17 / 27 | 0.174 |
| boost 0.3 vs cap12 | 27 / 42 / 6 | 17 / 32 | 0.0444 |
| boost 1 vs cap12 | 27 / 44 / 4 | 17 / 32 | 0.0444 |
| switch 0.01 vs cap12 | 0 / 2 / 73 | 0 / 2 | 0.5 |
| switch 0.05 vs cap12 | 1 / 3 / 71 | 1 / 3 | 0.625 |
| switch 0.2 vs cap12 | 1 / 4 / 70 | 1 / 4 | 0.375 |
