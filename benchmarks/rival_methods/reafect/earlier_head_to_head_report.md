# Reafect on our test set (D26)

Reafect (Bongaerts et al. 2022, doi 10.1016/j.ymgme.2022.05.002; a, b, c = 0.85, 0.35, 0.75) against our rankings on the D26 test set: 75 testable comparisons (units) in 52 clusters (results/data_figures/units.tsv, testable == True). Percentile 0 is best. Cluster = median percentile of its units.

## Reafect input

- One z per metabolite, keyed by KEGG compound. A (inborn errors): the group z of group_daa (mean patient z x sqrt(patients measured)), uncapped. B, C, D: z = sign(log2FC) x Phi^-1(1 - p/2), p floored at 1e-16 (|z| <= 8.29). This z is a test statistic, not a per-patient deviation: it grows with sample size and, where the table's p is from a t-test on few samples, is not the z-score scale Reafect was tuned on.
- All measured metabolites with a KEGG id, significant or not; one z per compound (largest |z|). No Bongaerts truncation: the notebook truncates only the Bongaerts per-patient file, not Miller's.
- KEGG id: the table's KEGG column; else the Human-GEM metabolite (published mapping met_id, HMDB, ChEBI, name) and its metKEGGID (data/Human-GEM_metabolites.tsv); else a KEGG id from the name bridge (data/id_translation.csv); else an unambiguous loose name match.
- Measured metabolites per unit (median 148); with a KEGG id: median 84% (range 25-100%); distinct KEGG compounds in Reafect's KEGG modules: median 85 (range 2-186). Per unit: per_unit.tsv.

## Coverage of our causal genes by Reafect

- Causal gene's EC in Reafect's KEGG modules: 67 of 75 units (46 of 52 clusters); A: 15 of 15, B-D: 52 of 60.
- Causal EC scored by Reafect in that unit: 61 of 75 units (44 of 52 clusters); A: 15 of 15, B-D: 46 of 60.
- Unscored causal genes count as Reafect's tail: own-universe percentile 100, common-universe tail mid-rank. Tables are given on all units and on the units where Reafect scores the causal gene. Per gene: coverage.tsv.
- Reafect runs that failed or produced no table: 0 units.

## Universes

- **Own**: Reafect = 0-based rank of the causal EC among the ECs it scored for the unit / number scored (as published); ours = causal gene's best rank / 2,191 network genes.
- **Common**: 1,060 genes = genes Reafect scored (via EC -> gene, Reafect's kegg_enzyme_with_gene_symbol) in at least one unit and in our network, plus every unit's causal genes in our network (so a causal gene Reafect cannot score is still ranked, in its tail). Every method re-ranked within it; unscored genes share the tail mid-rank.

## Results

Cells: median percentile (share of units or clusters with the causal gene in the top 10%). Mean, top 1% and top 5%, and per collection: summary.tsv.

### Common universe, units (all units)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 75 | 10.1 (49%) | 13.2 (45%) | 33.3 (21%) | 25.5 (36%) | 50.6 (40%) |
| primary | 48 | 26.5 (38%) | 12.9 (46%) | 27.1 (25%) | 31.6 (25%) | 51.6 (29%) |
| non-primary | 27 | 1.4 (70%) | 15.4 (44%) | 45.0 (15%) | 3.6 (56%) | 4.2 (59%) |
| A (inborn errors) | 15 | 1.5 (60%) | 2.7 (73%) | 15.4 (27%) | 15.8 (47%) | 50.7 (47%) |
| B-D (rest) | 60 | 19.9 (47%) | 21.5 (38%) | 35.3 (20%) | 31.6 (33%) | 50.4 (38%) |


### Common universe, clusters (all units)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 52 | 8.1 (50%) | 14.1 (48%) | 34.2 (21%) | 20.2 (38%) | 33.3 (37%) |
| primary | 36 | 18.3 (42%) | 9.3 (53%) | 26.8 (22%) | 26.3 (31%) | 50.7 (28%) |
| non-primary | 16 | 2.5 (69%) | 27.1 (38%) | 44.4 (19%) | 5.8 (56%) | 3.8 (56%) |
| A (inborn errors) | 15 | 1.5 (60%) | 2.7 (73%) | 15.4 (27%) | 15.8 (47%) | 50.7 (47%) |
| B-D (rest) | 37 | 21.1 (46%) | 28.6 (38%) | 39.4 (19%) | 30.9 (35%) | 32.0 (32%) |


### Own universe, units (all units)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 75 | 18.8 (45%) | 8.6 (52%) | 24.0 (28%) | 17.9 (41%) | 50.3 (43%) |
| primary | 48 | 35.5 (33%) | 8.2 (54%) | 19.7 (31%) | 23.8 (31%) | 51.0 (33%) |
| non-primary | 27 | 4.0 (67%) | 11.2 (48%) | 32.7 (22%) | 2.2 (59%) | 3.3 (59%) |
| A (inborn errors) | 15 | 1.7 (60%) | 1.6 (73%) | 11.9 (40%) | 8.9 (53%) | 50.4 (47%) |
| B-D (rest) | 60 | 25.3 (42%) | 14.8 (47%) | 24.6 (25%) | 23.8 (38%) | 50.2 (42%) |


### Own universe, clusters (all units)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 52 | 18.4 (46%) | 9.3 (50%) | 26.7 (25%) | 13.8 (44%) | 30.3 (38%) |
| primary | 36 | 22.2 (36%) | 6.9 (56%) | 18.3 (28%) | 19.1 (39%) | 50.7 (31%) |
| non-primary | 16 | 4.0 (69%) | 23.4 (38%) | 32.1 (19%) | 4.2 (56%) | 2.8 (56%) |
| A (inborn errors) | 15 | 1.7 (60%) | 1.6 (73%) | 11.9 (40%) | 8.9 (53%) | 50.4 (47%) |
| B-D (rest) | 37 | 29.1 (41%) | 21.0 (41%) | 29.8 (19%) | 23.8 (41%) | 30.1 (35%) |


### Common universe, units (causal scored by Reafect)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 61 | 3.1 (61%) | 9.0 (52%) | 25.1 (26%) | 15.8 (44%) | 13.0 (48%) |
| primary | 36 | 8.1 (50%) | 7.7 (56%) | 18.1 (33%) | 21.4 (33%) | 50.7 (36%) |
| non-primary | 25 | 1.4 (76%) | 13.2 (48%) | 36.9 (16%) | 3.0 (60%) | 3.1 (64%) |
| A (inborn errors) | 15 | 1.5 (60%) | 2.7 (73%) | 15.4 (27%) | 15.8 (47%) | 50.7 (47%) |
| B-D (rest) | 46 | 3.1 (61%) | 12.9 (46%) | 25.4 (26%) | 17.3 (43%) | 11.9 (48%) |


### Common universe, clusters (causal scored by Reafect)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 44 | 3.8 (59%) | 9.2 (55%) | 26.3 (25%) | 15.4 (45%) | 23.3 (43%) |
| primary | 29 | 6.2 (52%) | 6.4 (62%) | 15.9 (28%) | 16.8 (38%) | 50.6 (34%) |
| non-primary | 15 | 1.8 (73%) | 26.3 (40%) | 32.8 (20%) | 2.4 (60%) | 2.9 (60%) |
| A (inborn errors) | 15 | 1.5 (60%) | 2.7 (73%) | 15.4 (27%) | 15.8 (47%) | 50.7 (47%) |
| B-D (rest) | 29 | 3.9 (59%) | 15.7 (45%) | 30.5 (24%) | 15.1 (45%) | 14.9 (41%) |


### Own universe, units (causal scored by Reafect)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 61 | 4.7 (56%) | 6.2 (59%) | 18.6 (33%) | 9.5 (51%) | 11.3 (49%) |
| primary | 36 | 18.4 (44%) | 4.8 (64%) | 12.3 (39%) | 14.5 (42%) | 50.7 (39%) |
| non-primary | 25 | 3.8 (72%) | 9.4 (52%) | 24.1 (24%) | 1.6 (64%) | 2.6 (64%) |
| A (inborn errors) | 15 | 1.7 (60%) | 1.6 (73%) | 11.9 (40%) | 8.9 (53%) | 50.4 (47%) |
| B-D (rest) | 46 | 4.8 (54%) | 8.4 (54%) | 20.1 (30%) | 12.2 (50%) | 10.3 (50%) |


### Own universe, clusters (causal scored by Reafect)

| Subset | n | Reafect | Walk, sources = increased | Walk, sources = decreased | Current flow (raw) | One-hop neighbour |
|---|---|---|---|---|---|---|
| all | 44 | 5.3 (55%) | 6.4 (57%) | 17.9 (30%) | 9.6 (52%) | 19.9 (45%) |
| primary | 29 | 18.1 (45%) | 4.4 (66%) | 11.9 (34%) | 10.6 (48%) | 50.3 (38%) |
| non-primary | 15 | 4.0 (73%) | 21.0 (40%) | 29.8 (20%) | 1.5 (60%) | 2.6 (60%) |
| A (inborn errors) | 15 | 1.7 (60%) | 1.6 (73%) | 11.9 (40%) | 8.9 (53%) | 50.4 (47%) |
| B-D (rest) | 29 | 5.7 (52%) | 11.2 (48%) | 22.4 (24%) | 9.7 (52%) | 12.5 (45%) |


## Paired: Reafect vs walk, sources = increased (common universe)

| Rows | Subset | Level | Pairs | Reafect better | Walk better | Ties | Sign test p |
|---|---|---|---|---|---|---|---|
| all units | all | unit | 75 | 39 | 34 | 2 | 0.64 |
| all units | all | cluster | 52 | 29 | 21 | 2 | 0.322 |
| all units | primary | unit | 48 | 17 | 29 | 2 | 0.104 |
| all units | primary | cluster | 36 | 15 | 19 | 2 | 0.608 |
| all units | non-primary | unit | 27 | 22 | 5 | 0 | 0.00151 |
| all units | non-primary | cluster | 16 | 14 | 2 | 0 | 0.00418 |
| all units | A (inborn errors) | unit | 15 | 6 | 8 | 1 | 0.791 |
| all units | A (inborn errors) | cluster | 15 | 6 | 8 | 1 | 0.791 |
| all units | B-D (rest) | unit | 60 | 33 | 26 | 1 | 0.435 |
| all units | B-D (rest) | cluster | 37 | 23 | 13 | 1 | 0.132 |
| causal scored by Reafect | all | unit | 61 | 35 | 24 | 2 | 0.193 |
| causal scored by Reafect | all | cluster | 44 | 26 | 16 | 2 | 0.164 |
| causal scored by Reafect | primary | unit | 36 | 14 | 20 | 2 | 0.392 |
| causal scored by Reafect | primary | cluster | 29 | 13 | 14 | 2 | 1 |
| causal scored by Reafect | non-primary | unit | 25 | 21 | 4 | 0 | 0.000911 |
| causal scored by Reafect | non-primary | cluster | 15 | 13 | 2 | 0 | 0.00739 |
| causal scored by Reafect | A (inborn errors) | unit | 15 | 6 | 8 | 1 | 0.791 |
| causal scored by Reafect | A (inborn errors) | cluster | 15 | 6 | 8 | 1 | 0.791 |
| causal scored by Reafect | B-D (rest) | unit | 46 | 29 | 16 | 1 | 0.0725 |
| causal scored by Reafect | B-D (rest) | cluster | 29 | 20 | 8 | 1 | 0.0357 |

Two-sided sign test, ties dropped. Against the other methods: paired.tsv.

## Our ranks: reproduction

Full gene ranks recomputed (ours_ranks.tsv.gz; correction_eval's reference path: Ranker.run for A, the gene step on the unit's sources and targets otherwise). Causal ranks that differ from the results/correction_eval_d26_* rankings.tsv: Walk, sources = increased 6 (absent there: 2), Walk, sources = decreased 0 (absent there: 4), Current flow (raw) 2 (absent there: 4), One-hop neighbour 0 (absent there: 2). A unit with no sources in an orientation has no ranking there: all genes share the mid-rank.

## Not comparable / caveats

- Reafect was built for per-patient z-scores against a reference population; our units are group comparisons (patients vs controls, knockout vs wild type, inhibitor vs vehicle) in plasma, CSF, urine, cells and tissue. KEGG modules cover core metabolism only.
- Reafect ranks EC numbers; gene ranks take the best EC of the gene. Several genes share an EC.
- Reafect ran unmodified from its clone (C:\Users\DMONTE~1\AppData\Local\Temp/ext/reafect), KEGG downloaded in 2026, a shim restores ElementTree.getchildren for Python >= 3.9.
