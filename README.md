# MetaboCatalyst

MetaboCatalyst predicts which enzyme is defective from a metabolomics
comparison. It takes a differential abundance analysis (DAA) table, with a fold
change and p-value per metabolite, maps it onto the
[Human-GEM](https://github.com/SysBioChalmers/Human-GEM) metabolic network, and
ranks every gene by how likely its enzyme is to be the one that is blocked.

It combines two kinds of evidence:

- **Enzyme Function Score (EFS).** This is local evidence: a blocked enzyme's
  substrates pile up and its products run low.
- **Steered absorbing walk.** This is network evidence: the enzymes that sit on
  the routes from the increased metabolites to the decreased ones. The walk is
  steered away from reactions whose EFS says they are blocked.

The package and command are still called `metaboenrich`, the project's earlier
name.

- [Installation](#installation)
- [Quick start](#quick-start)
- [Input: the DAA table](#input-the-daa-table)
- [Outputs](#outputs)
- [How MetaboCatalyst ranks genes](#how-metabocatalyst-ranks-genes)
- [How well it works](#how-well-it-works)
- [Other modes: current flow and the plain walk](#other-modes-current-flow-and-the-plain-walk)
- [Viewing results in Cytoscape](#viewing-results-in-cytoscape)
- [The network](#the-network)
- [Known limitations](#known-limitations)
- [Documents](#documents)
- [Development](#development)

## Installation

You need Python 3.9 or later and git.

```sh
git clone https://github.com/joreynajr/Metaboenrich-Currency-Gene-Predictor.git
cd Metaboenrich-Currency-Gene-Predictor
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt        # Windows
# .venv/bin/python -m pip install -r requirements.txt          # macOS / Linux
```

On Windows, use `py` instead of `python` if `python` opens the Microsoft Store.

`requirements.txt` installs numpy, scipy, pandas and RDKit. RDKit reads the
chemical structures used to build MetaboCatalyst's network. The Human-GEM v2.0.1
model, its pathway file and the precomputed atom mappings are included in
`data/`, so nothing is downloaded. If `data/Human-GEM.xml` is missing, the first
run fetches the pinned release and checks it against a stored SHA-256, so every
machine uses the same model.

`requirements-atoms.txt` is only needed to recompute the atom mappings
(`python -m metaboenrich.atoms`), which most users never do. It pulls in PyTorch
and several hundred MB.

Check the installation with the test suite (about a minute):

```sh
.venv\Scripts\python -m unittest discover -s tests -t .
```

## Quick start

```sh
.venv\Scripts\python -m metaboenrich --mode boost --daa examples/example_daa.csv --out results/example
```

`--mode boost` is the MetaboCatalyst workflow. A run takes about 15 seconds.
The ranked genes are in `results/example/genes.tsv`, best first, and the console
prints the top reactions and genes.

**`examples/example_daa.csv` is synthetic**: a made-up pattern for testing the
installation. Don't interpret its results.

On your own data:

```sh
.venv\Scripts\python -m metaboenrich --mode boost --daa my_comparison.csv --out results/my_comparison ^
    --id-col HMDB KEGG Name --fc-col log2FC --p-col padj
```

(On macOS / Linux, use `\` instead of `^` to continue a line.)

## Input: the DAA table

The input is a CSV or TSV file with one row per measured metabolite. Include
every measured metabolite, not only the significant ones: the unchanged ones
are evidence too. Column names are set on the command line:

| option | default | contents |
|---|---|---|
| `--id-col` | `metabolite` | One or more identifier columns, tried in order for each row, e.g. `--id-col HMDB KEGG Name`. Accepts Human-GEM ids (`MAM01306`, `MAM01306m`), HMDB (`HMDB0000208` or `HMDB00208`), KEGG (`C00026`), ChEBI (`CHEBI:30915`) or Human-GEM names (case-insensitive) |
| `--fc-col` | `log2FC` | log2 fold change, case vs control (add `--fc-linear` if the column is a plain fold change) |
| `--p-col` | `padj` | p-value, compared with `--alpha` |
| `--alpha` | `0.05` | significance cutoff |
| `--min-log2fc` | `0` | significant metabolites must also have \|log2FC\| ≥ this, e.g. 0.585 for 1.5-fold |
| `--id-translation` | none | optional synonym table (columns KEGG, HMDB, NAME1…NAMEn) for metabolites given by a name Human-GEM doesn't recognise |

A metabolite with p < alpha and log2FC > 0 is **increased**, and one with
log2FC < 0 is **decreased**. In `--mode boost` the walkers start at the
increased metabolites and are absorbed at the decreased ones.

If a comparison has only increased metabolites, or only decreased ones, the
measured unchanged metabolites take the missing side's place (`--one-sided
auto`, the default).

Check `daa_unmapped.tsv` after a run. It lists the rows that could not be
matched to a Human-GEM metabolite. Drugs, food compounds and many lipids have
no reactions in the model.

**MetaboAnalyst `statistic_analysis.csv`** files hold several comparisons. Pick
one with `--fc-col` and `--p-col`:

```sh
.venv\Scripts\python -m metaboenrich --mode boost --daa statistic_analysis.csv --out results/A_vs_B ^
    --id-col HMDB KEGG Name ^
    --fc-col "Log2_Fold_Change(GroupA vs GroupB)" ^
    --p-col "Tukey_HSD_P_Value(GroupA vs GroupB)"
```

In those files `Fold_Change(A vs B)` is B / A, so "increased" means higher in
B. For multi-group designs, use the Tukey HSD p-values; the t-test p-values are
not corrected for multiple comparisons.

## Outputs

Everything is written to the `--out` folder. The main file is **`genes.tsv`**:
one row per gene, best candidate first.

| column | meaning |
|---|---|
| `ensembl_id`, `symbol` | the gene |
| `boost_rank` | **the MetaboCatalyst rank** (1 = most likely defective) |
| `boost_score` | the score behind it: `position × (1 + 0.3 × block_score)` |
| `walk_rank` | the gene's rank by walker traffic alone |
| `position` | the walk rank turned into a 0–1 scale: `1 − (walk_rank − 1) / number of genes` |
| `block_score` | the gene's **Enzyme Function Score** (EFS); the code still uses the earlier name "block score". 0 = no evidence |
| `walk_traffic` | whether any counted walker passed through the gene's reactions |
| `best_reaction`, `best_score` | the gene's highest-scoring reaction and its walk score |
| `n_reactions` | how many of the gene's reactions are in the network |

Other files:

| file | contents |
|---|---|
| `reactions.tsv` | every reaction with walker traffic, with its scores and genes |
| `gof_genes.tsv`, `gof_reactions.tsv` | the **gain-of-function** mirror: the same analysis with the pattern reversed (a product piling up and a substrate running low, as with an overactive enzyme). Not yet evaluated on test data |
| `pathways.tsv` | Human-GEM subsystems over-represented among the top 100 reactions (`--pathway-top`), with hypergeometric p and q |
| `transporters.tsv` | transport proteins, scored by the metabolites they carry; kept out of the enzyme ranking |
| `source_target_metabolites.tsv`, `intermediate_metabolites.tsv` | scores for the significant metabolites and for the unmeasured or unchanged metabolites the walkers pass through |
| `daa_mapping.tsv`, `daa_unmapped.tsv` | how each input row mapped onto the model, and the rows that didn't |
| `excluded_pairs.tsv` | increased–decreased pairs no walker connects |
| `cytoscape/` | network files for Cytoscape (see below) |
| `summary.json` | every setting and count for the run, for the record |
| `currency_metabolites.tsv` | the currency-metabolite rules of the earlier network. In `--mode boost` these describe the role-based rules, not the network used (see [The network](#the-network)) |

## How MetaboCatalyst ranks genes

The full method, with definitions and worked examples, is in
[research_not_package/docs/metabocatalyst.workflow.pdf](research_not_package/docs/metabocatalyst.workflow.pdf). In brief:

1. **Network.** Human-GEM with currency metabolites (water, ATP, NAD(H) and
   similar) removed by three carbon-based rules, so that routes follow carbon
   through real pathways ([research_not_package/docs/3_rule_pruning_methods.md](research_not_package/docs/3_rule_pruning_methods.md)).
   Compartments are merged, because a DAA measures total abundance.
2. **Enzyme Function Score (EFS).** Every measured metabolite gets a value x:
   +|log2FC| if significantly increased, −|log2FC| if significantly decreased,
   0 if measured but unchanged. Unmeasured metabolites are left out. A
   reaction's EFS is the mean x of its measured substrates minus the mean x of
   its measured products, so it is high when the substrates rose and the
   products fell. For reversible reactions the absolute value is used. A gene
   takes its best reaction's EFS.
3. **Steered walk.** Walkers start at the increased metabolites, in proportion
   to |log2FC|, and follow reaction directions until a decreased metabolite
   absorbs them. Walks longer than 12 reactions and walks that hit a dead end
   are not counted. At each step a walker chooses among the available
   reactions with weight e^(−β × EFS), β = 2, so reactions that look blocked
   are passed less often. A gene's walk rank comes from the walker traffic
   through its reactions.
4. **Combine.** Final score = position × (1 + λ × EFS), λ = 0.3, where
   position is the walk rank on a 0–1 scale. Near the top of the walk, where
   positions are close, the EFS decides the order. Further down, the walk
   dominates.

Settings: `--walk-cap` (12), `--avoid-beta` (β, 2), `--boost-lambda` (λ, 0.3).
Every methodological decision, with its evidence, is in
[research_not_package/docs/decisions.md](research_not_package/docs/decisions.md) (D44–D46 for this workflow).

## How well it works

There are 75 test comparisons, drawn from 52 published studies, with a known
causal gene: 18 inherited metabolic disorders, and 57 other perturbations
(30 gene losses, 23 chemical inhibitions, 4 gene additions or alterations). The table counts how often each method
placed the causal gene at a given rank, among the same 1,060 candidate genes.

| method | top 1 | top 10 | top 50 | median rank |
|---|---|---|---|---|
| **MetaboCatalyst** | 9 | 21 | 36 | 65 |
| Reafect (Bongaerts et al. 2022) | 3 | 22 | 34 | 107 |
| Reporter features (piano) | 2 | 16 | 25 | 209 |
| MetaboRank (MetExplore) | 0 | 8 | 23 | 151 |
| Pathway enrichment | 0 | 1 | 17 | 249 |
| Current flow (earlier version) | 3 | 10 | 23 | 270 |

Study by study, MetaboCatalyst beats every method except Reafect (two-sided sign
test, p ≤ 0.011). Against Reafect it is ahead in 29 studies and behind in 20,
which is not significant (p = 0.25).

β and λ were chosen on these same comparisons. With the settings for each study
chosen on the other studies only, MetaboCatalyst has 19 in the top 10 and a
median rank of 84. The full report, with scripts, is in
[research_not_package/benchmarks/rival_methods/](research_not_package/benchmarks/rival_methods/).

## Other modes: current flow and the plain walk

The earlier methods are still available. They use the role-based network
described below, not the 3-rule network.

| option | effect |
|---|---|
| *(no `--mode`)* | **current flow**: Kirchhoff–Ohm current between every significant pair; reactions ranked by how much current they carry (*conductivity*) and how much they constrain it (*bottleneck*) |
| `--mode directed` | current flow, keeping only pairs joined by a directed path |
| `--mode walk` | the absorbing walk without the EFS steering or combination |
| `--sources increased` / `decreased` | which significant metabolites are the starting side. `--mode boost` uses increased; the other modes default to decreased (decision D20). Current flow gives the same result either way |
| `--walk-kappa K` | walk: decreased metabolites absorb with probability 1 − exp(−K·\|log2FC\|) instead of always |
| `--pair-weight fc` | current flow: weight each pair by (\|log2FC_s\| + \|log2FC_t\|) / 2 |
| `--scoring loo` | current flow: rank on leave-one-out scores (the lowest value after leaving out any one significant metabolite), which stops one metabolite with a single route from dominating |
| `--currency MAM01261 ...` | remove extra metabolites from every reaction |
| `--currency-mode remove` | remove every currency metabolite everywhere |
| `--reaction-edits FILE` / `none` | use a different reaction-edits table, or none |

In these modes, the score columns in `genes.tsv` and `reactions.tsv` are:

| column | meaning |
|---|---|
| `conductivity` | mean throughput over all pairs (throughput = the fraction of one pair's current, or walkers, passing through) |
| `bottleneck` | largest throughput for any single pair (1 = the only route between some pair) |
| `conductivity_loo`, `bottleneck_loo` | the same after leaving out the worst-case single metabolite |
| `final_score` | mean percentile rank of the two ranking columns |
| `accumulated_current` | summed throughput over pairs |

The method behind current flow is in
[research_not_package/docs/metaboenrich.ohms_law_current_flow.pdf](research_not_package/docs/metaboenrich.ohms_law_current_flow.pdf),
and the plain walk in
[research_not_package/docs/metaboenrich.directed_absorbing_random_walk.pdf](research_not_package/docs/metaboenrich.directed_absorbing_random_walk.pdf).
`python -m metaboenrich --help` lists every option.

## Viewing results in Cytoscape

Each run writes two GraphML files to `<out>/cytoscape/`:

- **`current_subnetwork.graphml`** holds every edge carrying at least 10% of the
  traffic (walkers or current) for at least one pair, plus all significant
  metabolites. This is usually at most a few hundred nodes: the routes the
  analysis is using.
  Change the cutoff with `--cytoscape-min-current`.
- **`full_network.graphml`** is the whole network with the same attributes, for
  finding a node's neighbourhood.

To open one: **File → Import → Network from File…**, choose the `.graphml` file,
then apply a layout, e.g. **Layout → Prefuse Force Directed**. Edges point
substrate → reaction → product; check the `reversible` attribute before reading
direction into them.

Useful mappings in the **Style** panel:

| visual property | column | mapping |
|---|---|---|
| Node fill colour | `role` | discrete: source, target, reaction, intermediate |
| Node shape | `type` | metabolite = ellipse, reaction = rectangle |
| Node size | `final_score` | continuous, e.g. 20 → 80 |
| Node label | `label` (metabolites) or `genes` (reactions) | passthrough |
| Edge width | `max_current` | continuous, e.g. 1 → 8 |

## The network

- **`--mode boost`** runs on the **3-rule network**: 3,808 metabolites, 6,066
  reactions and 12,688 edges. It is built at run time from Human-GEM and the
  atom mappings in `data/` (RDKit needed). The rules are in
  [research_not_package/docs/3_rule_pruning_methods.md](research_not_package/docs/3_rule_pruning_methods.md).
  `summary.json` records the edge count and an edge hash, so a run can be
  matched to its network.
- **The other modes** use the role-based network locked in `network/`:
  Human-GEM v2.0.1 with inorganic currency (H⁺, H₂O, Pi, CO₂ and others)
  removed, cofactors (ATP/ADP, NAD(P)H, CoA and others) removed only where they
  act as exchangers, and the model corrections in
  `metaboenrich/reaction_edits.tsv`. `tests/test_network_snapshot.py` fails if
  the rebuilt network no longer matches `network/`. After an intentional
  change, regenerate it with
  `.venv\Scripts\python -m metaboenrich.export_network --out network`. To export the 3-rule
  network `--mode boost` runs on, add `--network three-rule`.

## Known limitations

- **Tuned on the test set.** β and λ were chosen on the 75 test comparisons.
  The leave-one-study-out estimate above is the fairer number until new
  comparisons confirm them.
- **Loss of function only.** The ranking looks for a blocked enzyme. The
  gain-of-function mirror (`gof_genes.tsv`) is written but not yet evaluated.
- **The causal gene's metabolites must be in the model.** If none of an
  enzyme's substrates or products is measured or reachable, it has no EFS, and
  the walk alone has to find it.
- **Unscorable reactions.** Reactions left with a single metabolite after
  currency removal are dropped, so their genes never appear in `genes.tsv`.
  Transport reactions are scored separately (`transporters.tsv`).
- **Gene–reaction rules are simplified.** A gene takes its best reaction; the
  and/or logic of protein complexes and isozymes is ignored.
- **Mapping coverage.** About half of Human-GEM metabolites have an HMDB id.
  Check `daa_unmapped.tsv`.
- **No per-run p-value.** Ranks are not yet accompanied by a significance test
  for the individual comparison.

## Documents

| document | what it is |
|---|---|
| [research_not_package/docs/metabocatalyst.workflow.pdf](research_not_package/docs/metabocatalyst.workflow.pdf) | **The current method** (EFS, steered walk, combination) with worked examples |
| [research_not_package/benchmarks/rival_methods/](research_not_package/benchmarks/rival_methods/) | Benchmark against Reafect, piano, MetaboRank and pathway enrichment, with report and scripts |
| [research_not_package/docs/decisions.md](research_not_package/docs/decisions.md) | Every methodological decision, with evidence and who decided |
| [CHANGELOG.md](CHANGELOG.md) | Versions and what changed |
| [research_not_package/docs/3_rule_pruning_methods.md](research_not_package/docs/3_rule_pruning_methods.md) | How the network is built |
| [research_not_package/docs/benchmark.md](research_not_package/docs/benchmark.md) | The original inborn-error benchmark |
| [research_not_package/predictions/](research_not_package/predictions/) | Sealed blind predictions on published datasets (current-flow era) |
| [research_not_package/docs/_out_of_date/](research_not_package/docs/_out_of_date/) | Earlier reports and atlases (HTML; download and open in a browser) |

## Development

```sh
.venv\Scripts\python -m unittest discover -s tests -t . -v
```

| path | contents |
|---|---|
| `metaboenrich/__main__.py` | command-line entry point |
| `metaboenrich/blend.py` | EFS, steering and the combination (`--mode boost`) |
| `metaboenrich/walk.py` | absorbing walk |
| `metaboenrich/flow.py` | current flow and leave-one-out scores |
| `metaboenrich/scoring.py` | node, reaction, gene, pathway and transporter tables |
| `metaboenrich/structure.py`, `metaboenrich/atoms.py` | 3-rule network and atom mappings |
| `metaboenrich/network.py` | graph construction, role-based currency rules, reaction edits |
| `metaboenrich/daa.py` | DAA loading and identifier mapping |
| `metaboenrich/gem.py` | SBML parser and pinned Human-GEM download |
| `metaboenrich/cytoscape.py` | GraphML writer |
| `metaboenrich/export_network.py` | writes `network/`; `--network three-rule` writes the 3-rule network |
| `research_not_package/` | research material the package doesn't use (evaluation and figure scripts, predictions, internal notes); kept until release |
| `tests/` | checks of the solver, walk, scores, currency rules and network snapshot |
