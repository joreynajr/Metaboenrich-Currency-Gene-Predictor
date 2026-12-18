# Changelog

Network counts are for the analysis network (stage 5): metabolite nodes /
reaction nodes / edges. The reasons behind each change are in
[research_not_package/docs/decisions.md](research_not_package/docs/decisions.md).

## Unreleased

- **Export the 3-rule network**: `python -m metaboenrich.export_network --network three-rule`
  writes the network `--mode boost` runs on (nodes, edges, GraphML, `network_info.json`
  with inputs' hashes and the edge hash a boost run's `summary.json` records). Replaces
  `tools/export_three_rule.py`.
- **Benchmark data ships with the package**, xz-compressed without loss, in
  `metaboenrich/benchmark_data/` (2.4 MB instead of 8.5 MB; the CTD source and
  the uncompressed copies moved to `research_not_package/data/benchmark/`).
  `benchmarks/get_benchmark_data.py` now writes the compressed copies.
- Research material the package doesn't use (scripts in `tools/`, predictions, archive,
  handoff notes, internal docs) moved to `research_not_package/`.

## null-calibration branch (2026-12-04)

- **Block score per side is a mean** (D46): mean x over the measured
  substrates minus mean x over the measured products (was a sum), in the
  boost and the steering. Unchanged for one-to-one reactions; test set
  unchanged (top 10 21 of 75, median 65).
- New scripts `tools/side_mean.py`, `tools/alpha_halfcredit.py`,
  `tools/block_score_figures.py` (figures 6 and 7 in `results/figures`).
- **Block-avoiding walk** (D45): in `--mode boost` the block score also
  steers walkers away from blocked reactions, weight exp(-beta × block
  score); `--avoid-beta` (default 2; 0 = the D44 walk). Test set: top 10 21
  of 75, median 65 (D44 boost 21, 72).
- **Gain-of-function list** (D45): every `--mode boost` run also writes
  `gof_genes.tsv` and `gof_reactions.tsv`, the mirror analysis (sources =
  decreased, block read as product up / substrate down). Not yet evaluated.
- New benchmark scripts `tools/avoid_walk.py` and `tools/combo_walk.py`.
- **Boost** (`metaboenrich/blend.py`, D44): the walk capped at 12 reactions
  on the 3-rule network, its gene ranking lifted by each gene's local block
  score: walk position × (1 + 0.3 × block score). Opt-in:
  `python -m metaboenrich --mode boost` (sources = increased, cap 12 and
  lambda 0.3 by default; `--walk-cap`, `--boost-lambda`). `genes.tsv` gains
  walk_rank, position, block_score, boost_score, boost_rank. Other modes
  unchanged. Test set: top 10 21 of 75, median 72 (Reafect 22, 107).
- **Archive** `archive/2026-12-04_boost/` (`tools/archive_boost.py`): the
  exact network with walk directions, per-comparison inputs, scripts,
  results, environment and a self-check (boost recomputed from the archived
  inputs matches in 75 of 75).

## three-rule-revision branch (2026-10-28)

Revision of 3-rule pruning after the audit of 27 October (`handoff/`).

- **Rule 3 formula fallback** (`formula_loaded_forms`): a partner with no
  SMILES joins a carrier's loaded forms when its formula contains the
  carrier's, the difference plus water is a metabolite in the model, and it is
  named after the carrier. Cholesterol 33 → 66 loaded forms, CoA 157 → 172.
  3,808 metabolites / 7,676 reaction nodes / 15,938 edges; largest hub
  glutamate (122), cholesterol 144 → 45.
- **Compartment copies merged** (`build_graph(merge_duplicates=True)`, on for
  the 3-rule stages): 1,102 groups of reactions identical once compartments
  are merged; nodes carrying the same links become one, with the union of
  genes and directions (`graph.merged_copies`). Genes, reactions and
  metabolite-to-metabolite steps unchanged. 3,808 metabolites / 6,099
  reaction nodes / 12,754 edges; largest hub CO2 (103).
- **Carbon balance** (`carbon_balance`, `carbon_unbalanced`): carbon in and
  out per reaction from formulas and stoichiometry; the rules audit flags the
  unbalanced ones, and a carbon-count rule must exclude them. 21 of the
  network's reactions, not the 301 in the audit's `carbon_balance_audit.csv`,
  which counted every coefficient as 1 and only the first C of a formula.
  Network unchanged.
- **Rule 4, carbon budget** (`carbon_budget`, `carbon_budget_pairs`, applied
  in the final stage after the safeguard): a pair no whole-molecule carbon
  assignment of its reaction can use is removed, unless KEGG RCLASS lists it
  or it is the reaction's last pair. 48 links (transaminase cross-pairs,
  ATP → aminoacyl-tRNA, CoA → AMP); the 9 wrong flags in the chemistry
  review (`handoff/rule4_reviewed.csv`) are all kept. Rules audit: Links tab
  gains 'carbon budget' and the Rule 4 fate. 3,808 metabolites / 6,066
  reaction nodes / 12,688 edges.
- **Safeguard pick switch** (`rescue_pick` in `carbon_method_pairs` /
  `carbon_method_rules`, `structure.RESCUE_PICK`; default "rarest", network
  unchanged): "carbon" keeps the pair sharing the most carbons, "central" the
  pair whose metabolites keep the most links. Group benchmark median 140.5
  (rarest) / 134.0 (carbon) / 131.5 (central); central restores twice as many
  hub couples (ATP/ADP, acetyl-CoA/CoA).
- **Lipid merge experiment** (`fatty_acyl_coas`, `lipid_merge`, stage set
  `lipid_merge`; the three_rule stages are not changed): the final network with
  fatty acyl-CoAs (C13-C21 / C22+, or C12+), acyl-[ACP] and 1-acylglycerol-3P
  C12+ merged. Non-fatty CoAs (bile acid, leukotriene, retinoyl) never merge;
  acylcarnitines never merge. Close to neutral on the benchmark (median 136-137);
  emptied reactions come back through NAD(P)/FAD couples. Report and the
  gene-score bias it found (best-of-k scoring favours many-node genes) in
  `handoff/report_lipid_lumping_test.md`.

## flip-orientation branch (2026-10-19)

Network unchanged (3,958 / 6,377 / 16,356; edge-list SHA-256 `942cd8ac…`).
Results are reported at group level only, and the walk under both
orientations (decision D21).

- **`--levels` default** on `python -m metaboenrich.benchmark` is now
  `group`. `--levels patient` still runs one analysis per patient on their
  z-scores alone, for reference only: a single person is not a differential
  analysis.
- **Reports are group-only.** Patient medians, shares of patients in the
  top k and patient rows are removed. Cohort sizes stay. Walk results are
  shown side by side as "sources = up" (`--sources increased`) and
  "sources = down" (`--sources decreased`, the default). Group level, 20
  primary disorders, median rank of the causal gene among 2,302 genes: current
  flow 88.5 (either orientation); walk 48 with sources = up, 284 with
  sources = down (over the 19 it can score).
- **Sources = up reruns** (`results/bench_rw_up/`, current code) match the
  archived 2026-10-01 runs exactly.
- **Docs updated**: README, `docs/benchmark.md`, `docs/decisions.md` (D21),
  both pipeline maps, both methods notes (PDFs rebuilt), `docs/report.html`
  (edited by hand) and `tools/report/build_report.py` (group-only),
  `docs/index.html`.

## flip-orientation branch (2026-10-16)

Network unchanged (3,958 / 6,377 / 16,356; edge-list SHA-256 `942cd8ac…`).
Significant decreases are now the sources by default (decision D20).

- **Orientation option** `--sources {decreased,increased}` on
  `python -m metaboenrich`, `python -m metaboenrich.benchmark` and
  `benchmarks/published_predictions.py`. Default `decreased`: significant
  log2FC < 0 are the sources, log2FC > 0 the targets. `increased` is the old
  behaviour and the protocol's §1.3 definition. `summary.json` and
  `run_info.json` record `"orientation"`; runs without it used `increased`.
- **Current flow unchanged** (swapping sides only flips the sign of each
  current). Example DAA: `genes.tsv` and `reactions.tsv` identical (max
  difference 2e-15). Benchmark: raw and leave-one-out ranks identical for all
  21 disorders; raw ranks identical for all 166 patients, one leave-one-out
  rank differs by a float tie. Source/target counts are swapped. Directed
  mode (`--mode directed`) is not symmetric and changes; no stored output
  used it.
- **Absorbing walk** changes and is much worse on the inborn-error benchmark:
  group median 284 over the 19 disorders it can score (was 48), top 100 6 of
  20 (was 13); patient median 459 (was 67), top 10 5.6% (was 28.1%).
  Isovaleric aciduria can no longer be scored by the walk at group level.
- **Blind predictions**: `predictions/published_v2` rebuilds the 111 units of
  `published_v1` (sealed, unchanged) under the new orientation. All 66 run
  units keep the diagnosed gene's rank; `units.tsv` gains `sources_are`,
  `decreased` and `increased`.
- **`--from-run DIR`** (`published_predictions.py`) rebuilds a previous run's
  units from their saved `daa_mapping.tsv`.
- **Report builders** read each run's orientation instead of assuming the
  sources are the increased metabolites; `docs/rw_report.html` gains an
  Orientation section.
- **Tests**: `tests/test_daa.py::OrientationTest` (role assignment) and
  `tests/test_flow.py::OrientationSymmetryTest` (current flow symmetric).

## 3_rule_pruning branch (2026-10-06)

The analysis network (first method) is unchanged. New: 3-rule pruning, a
carbon-based network without hand-made currency lists (decisions D18, D19).

- **3-rule pruning** (`metaboenrich/atoms.py`, `metaboenrich/structure.py`
  stage set `three_rule`): Step 1 pools/biomass/transporters; Rule 1 carbon
  links; Rule 2 cofactor couples; Rule 3 carriers found from structure
  (`find_carriers`); keep-rarest safeguard. 3,808 metabolites / 7,676 reaction
  nodes / 16,060 edges; edge-list SHA-256 `6aa5eaba…`.
- **Reproduction**: `python -m metaboenrich.atoms --combine union` rebuilds the
  carbon-pair file; `tools/reproduce_three_rule.py` runs every step;
  `tools/export_three_rule.py` writes the network with a manifest of inputs,
  versions and parameters; `tools/rules_audit.py` writes the before/after
  workbook.
- **Benchmark**: `--id-translation` (name lookup) and `--couple-min`.
- **Docs**: `docs/3_rule_pruning_methods.md`, `docs/three_rule_atlas.html`,
  `docs/three_rule_diagrams/`; Carbon Channel Atlas reworked to show the carbon
  method on its own.
- **Graph builder**: `build_graph` options `drop_unmapped`, `drop_reactions`,
  `merge` (all off by default; existing networks byte-identical, tested).

## 0.2.0.dev0 (2026-09-29, in progress)

Network unchanged from v0.1.1 (3,958 / 6,377 / 16,356; edge-list SHA-256
`942cd8ac…`).

- **Absorbing random walk** (experimental, branch `directed-rw`; `--mode walk`,
  `metaboenrich/walk.py`): walkers start at the sources weighted by |log2FC|,
  follow reaction directions, and stop at the targets (optional partial
  absorption, `--walk-kappa`). Only walks that reach a target are scored.
  `reactions.tsv` gains `net_forward`. Benchmark: `--method walk`. Not the
  default; evidence in D17.

- **Benchmark** (`metaboenrich/benchmark.py`, `benchmarks/`): inborn errors of
  metabolism from Miller et al. 2015 and Thistlethwaite et al. 2020 (plasma
  z-scores, fetched from the CTD package on CRAN). Group- and patient-level
  runs; rank of the causal gene for Metaboenrich (raw and leave-one-out) and
  for a neighbour baseline.
- **Scoring default is now raw** conductivity + bottleneck (`--scoring raw`);
  leave-one-out is `--scoring loo` and always written to `reactions.tsv`.
- **One-sided flow**: when nothing significant goes down (or up), current is
  exchanged evenly with the measured, unchanged metabolites (`--one-sided auto`).
- **Pathways**: `pathways.tsv` tests Human-GEM subsystems (from the pinned
  v2.0.1 YAML) for over-representation among the top reactions.
- **Transporters**: `transporters.tsv` scores transporter genes by the
  metabolites they carry (transport reactions are not in the graph).
- **Name mapping**: `--id-translation` synonym table, then an unambiguous
  loose-name match; each match is labelled in `daa_mapping.tsv`. The loose
  match applies to every run, so some inputs now map more metabolites.
- **Provenance**: every `summary.json` records the version, scoring, one-sided
  status and the network's edge-list fingerprint (also in
  `network/network_info.json`).
- **Pruning-stage diagrams** (`metaboenrich/stage_diagrams.py`) and the
  structural check (`metaboenrich/structure.py`, Pruning Atlas).
- Scoring moved to `metaboenrich/scoring.py` (outputs verified byte-identical).
- **Experimental carbon-skeleton channels** (`--atom-pairs`, `metaboenrich/atoms.py`):
  reactions split into carbon-sharing substrate–product channels from KEGG
  RCLASS and RXNMapper atom maps. Off by default; no clear benchmark gain yet
  (decision D15). Needs `pip install -r requirements-atoms.txt`.
- **Carbon Channel Atlas** (`docs/carbon_atlas.html`, `tools/atlas/build_carbon_atlas.py`)
  and its Cytoscape diagrams; `--stage-set carbon` for the structure check and
  diagrams; `--stage SET:KEY` benchmarks any named network (decision D16).

## 0.1.1 (2026-09-28)

Network: 3,958 / 6,377 / 16,356.

- Cofactor partner forms are paired one-to-one, closest formulas first, so
  adenosine kinase's AMP synthesis is kept (ATP pairs with ADP).
- A loaded carrier must be named after the carrier (UDP-glucose, udp-ribose,
  acetyl-CoA) as well as contain its formula; other cofactors never qualify
  (ATP is not a loaded CMP).
- 33 cofactor decisions changed vs 0.1.0; 10 nucleotide-salvage reactions
  restored (ADK, CTPS1/2, UCK1/2, GMPR, NUDT2).

## 0.1.0 (2026-09-28; network built 2026-09-25)

Network: 3,957 / 6,367 / 16,332.

- Kirchhoff–Ohm current flow on Human-GEM v2.0.1 (compartments merged);
  sources = significant increases, targets = significant decreases.
- Currency handling: inorganics and generic carriers removed everywhere;
  cofactors kept only in their own synthesis/catabolism; lumped-pool reactions
  dropped.
- Reaction edit: SCLY (MAR07133) B6 vitamers removed.
- Leave-one-out scoring (default in this version).
- Directed mode (path filter), Cytoscape GraphML output, locked network
  snapshot with test.
