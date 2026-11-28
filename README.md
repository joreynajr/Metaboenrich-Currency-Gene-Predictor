# Metaboenrich (prototype)

Kirchhoff–Ohm current-flow analysis of a metabolomics differential abundance
analysis (DAA) on the [Human-GEM](https://github.com/SysBioChalmers/Human-GEM)
metabolic network. Significantly decreased metabolites act as current
sources and significantly increased metabolites as sinks (`--sources
increased` swaps them, as in the protocol). Reactions, metabolites and genes
are then ranked by how much current they carry (*conductivity*) and how much
they constrain it (*bottleneck*).

This implements the Metaboenrich protocol (Frasketi, Reyna, Montefusco,
Aug 2026): §1 (undirected) fully, and §2 (directed) as a path filter. Where the
protocol leaves a choice open, the choice made here is listed under
[Decisions still open](#decisions-still-open).

- [Setup](#setup)
- [Running an analysis](#running-an-analysis)
- [Outputs](#outputs)
- [Viewing results in Cytoscape](#viewing-results-in-cytoscape)
- [The locked network](#the-locked-network)
- [How it works](#how-it-works)
- [Decisions still open](#decisions-still-open)
- [Known limitations](#known-limitations)
- [Development](#development)

## Documents

| Document | What it is |
|---|---|
| [docs/_out_of_date/report.html](docs/_out_of_date/report.html) | Progress report: network, benchmark, version 0.2, blind predictions (download and open in a browser) |
| [docs/_out_of_date/pruning_atlas.html](docs/_out_of_date/pruning_atlas.html) | Pruning Atlas: structural effect of each pruning step, with linked network diagrams (download and open) |
| [docs/stage_diagrams/](docs/stage_diagrams/) | The pruning-stage diagrams as Cytoscape files, style and opening steps |
| [docs/_out_of_date/carbon_atlas.html](docs/_out_of_date/carbon_atlas.html) | Carbon Channel Atlas: the carbon method (Rules 1 + 2) on its own, with the first method for reference (download and open) |
| [docs/carbon_diagrams/](docs/carbon_diagrams/) | The carbon-network diagrams as Cytoscape files |
| [docs/_out_of_date/rw_report.html](docs/_out_of_date/rw_report.html) | Absorbing-walk report: the experimental `--mode walk` against current flow on the inborn-error benchmark (download and open; rebuild with `python tools/report/build_rw_report.py`) |
| [docs/_out_of_date/network_report.html](docs/_out_of_date/network_report.html) | Network Explorer: interactive cytoscape.js views of each benchmark disorder's current-carrying subnetwork and top pathways, for current flow and the walk (download and open; rebuild with `python tools/report/build_network_report.py`, about 8 minutes) |
| [docs/3_rule_pruning_methods.md](docs/3_rule_pruning_methods.md) | 3-rule pruning: methods draft (every step, parameters, counts, benchmark, limitations) |
| [docs/_out_of_date/three_rule_atlas.html](docs/_out_of_date/three_rule_atlas.html) | 3-Rule Pruning Atlas: the nine networks compared, with benchmark and linked diagrams (download and open) |
| [docs/three_rule_diagrams/](docs/three_rule_diagrams/) | The 3-rule pruning networks as Cytoscape files |
| [docs/benchmark.md](docs/benchmark.md) | Inborn-error benchmark: data, method, per-disorder results |
| [docs/decisions.md](docs/decisions.md) | Every methodological decision, with evidence and who decided |
| [CHANGELOG.md](CHANGELOG.md) | Versions and what changed |
| [predictions/published_v1/](predictions/published_v1/PREDICTIONS.md) | Sealed blind predictions on published datasets |
| [predictions/published_v2/](predictions/published_v2/PREDICTIONS.md) | The same units rebuilt with sources = down, the default since D20 (`python benchmarks/published_predictions.py --from-run predictions/published_v1 --out predictions/published_v2`) |

Rebuild the report with `python tools/report/build_report.py --public` and the
atlas with `python tools/atlas/build_atlas.py` (see each script's header).

## Setup

Python 3.9 or later.

```sh
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt        # Windows
# .venv/bin/python -m pip install -r requirements.txt          # macOS / Linux
```

On Windows, use `py` instead of `python` if `python` opens the Microsoft Store.

The first run downloads Human-GEM v2.0.1 (46 MB SBML) to `data/Human-GEM.xml`
and checks it against a pinned SHA-256, so every machine uses the same model.

## Running an analysis

```sh
.venv\Scripts\python -m metaboenrich --daa examples/example_daa.csv --out results/example
```

A run on the full network takes a few seconds. **`examples/example_daa.csv`
is synthetic**: a made-up, hypoxia-like pattern for exercising the
pipeline. Don't interpret its results.

### Input: the DAA table

A CSV or TSV file with one row per metabolite. Column names are set on the
command line:

| option | default | contents |
|---|---|---|
| `--id-col` | `metabolite` | One or more identifier columns, tried in order for each row, e.g. `--id-col HMDB KEGG Name`. Accepts Human-GEM ids (`MAM01306`, `MAM01306m`), HMDB (`HMDB0000208` or `HMDB00208`), KEGG (`C00026`), ChEBI (`CHEBI:30915`) or Human-GEM names (case-insensitive) |
| `--fc-col` | `log2FC` | log2 fold change (add `--fc-linear` if the column is a plain fold change) |
| `--p-col` | `padj` | p-value, compared with `--alpha` (default 0.05) |
| `--min-log2fc` | `0` | sources/targets must also have \|log2FC\| ≥ this |
| `--sources` | `decreased` | which significant metabolites are the sources: `decreased` or `increased` |

Metabolites with p < alpha and log2FC < 0 are **sources**, and those with
log2FC > 0 are **targets**. A log2FC of exactly 0 gets no role. This departs
from protocol §1.3, where increases are the sources (decision D20,
2026-10-16). `--sources increased` restores the protocol's orientation
(see step 4 for what it changes). `summary.json` records the choice under
`orientation`.

**MetaboAnalyst-style `statistic_analysis.csv`** files hold several
comparisons. Pick one comparison with `--fc-col` and `--p-col`:

```sh
.venv\Scripts\python -m metaboenrich --daa statistic_analysis.csv --out results/A_vs_B ^
    --id-col HMDB KEGG Name ^
    --fc-col "Log2_Fold_Change(GroupA vs GroupB)" ^
    --p-col "Tukey_HSD_P_Value(GroupA vs GroupB)"
```

In those files `Fold_Change(A vs B)` is B / A, so sources are metabolites
lower in B. For multi-group designs, use the Tukey HSD p-values; the t-test
p-values are not corrected for multiple comparisons.

### Common options

| option | effect |
|---|---|
| `--mode directed` | keep only source–target pairs joined by a directed path (protocol §2.2) |
| `--mode walk` | experimental: replace current flow with an absorbing random walk that follows reaction directions (step 8 below) |
| `--walk-kappa K` | walk mode: targets absorb with probability 1 − exp(−K·\|log2FC\|) instead of always |
| `--pair-weight fc` | weight each pair by (\|log2FC_s\| + \|log2FC_t\|) / 2 instead of 1 |
| `--no-leave-one-out` | rank on raw scores instead of leave-one-out scores (see below) |
| `--currency MAM01261 ...` | remove extra metabolites from every reaction |
| `--currency-mode remove` | remove every currency metabolite everywhere (the original approach) |
| `--reaction-edits FILE` / `none` | use a different reaction-edits table, or none |
| `--cytoscape-min-current X` | edge cutoff for the Cytoscape subnetwork (default 0.1) |

`python -m metaboenrich --help` lists everything.

## Outputs

Everything is written to the `--out` directory:

| file | contents |
|---|---|
| `genes.tsv` | genes ranked by the best final score of any reaction they catalyse |
| `reactions.tsv` | every reaction carrying current, with scores, genes, and `only_reaction_of` (sources/targets whose only reaction this is) |
| `intermediate_metabolites.tsv` | unmeasured or non-significant metabolites that relay current |
| `source_target_metabolites.tsv` | scores for the sources and targets |
| `cytoscape/current_subnetwork.graphml` | the part of the network that carries current (see below) |
| `cytoscape/full_network.graphml` | the whole network, with every score attached |
| `daa_mapping.tsv`, `daa_unmapped.tsv` | how each DAA row mapped onto the model, and the rows that didn't |
| `excluded_pairs.tsv` | source–target pairs dropped (disconnected, or no directed path) |
| `currency_metabolites.tsv` | every metabolite's reaction count and currency handling |
| `currency_edges.tsv` | every cofactor–reaction decision (kept or removed, and why) |
| `summary.json` | run parameters and counts |

**Score columns.** Throughput is the fraction of one source–target pair's unit
current passing through a node.

| column | meaning |
|---|---|
| `conductivity` | mean throughput over all pairs |
| `bottleneck` | largest throughput for any single pair (1 = the only route between some source and target) |
| `conductivity_loo`, `bottleneck_loo` | the same, but the lowest value after leaving out any one source or target; **these are used for ranking** |
| `final_score` | mean percentile rank of the two ranking columns, within reactions (or within metabolites) |
| `accumulated_current` | summed throughput over pairs (the protocol's reaction "voltage" update) |
| `bottleneck_frac` | fraction of pairs where throughput ≥ `--bottleneck-tau` (informational) |

For sources and targets, `conductivity` is instead the mean effective
conductance (1 / resistance) to their partners.

## Viewing results in Cytoscape

Each run writes two GraphML files to `<out>/cytoscape/`:

- **`current_subnetwork.graphml`** holds every edge that carries at least 10%
  of the current for at least one source–target pair, plus all sources and
  targets. This is usually 100–300 nodes: the routes the analysis is using.
  Change the cutoff with `--cytoscape-min-current`.
- **`full_network.graphml`** is the whole network (about 10,000 nodes) with
  the same attributes, for finding a node's neighbourhood.

To open one: **File → Import → Network from File…**, then choose the
`.graphml` file. Apply a layout, e.g. **Layout → Prefuse Force Directed**.

Edges point substrate → reaction → product; check the `reversible`
attribute before reading direction into them. Useful mappings in the
**Style** panel:

| visual property | column | mapping |
|---|---|---|
| Node fill colour | `role` | discrete: source = blue, target = red, reaction = grey, intermediate = white (red = increased; swap the two after `--sources increased`) |
| Node shape | `type` | discrete: metabolite = ellipse, reaction = rectangle |
| Node size | `final_score` | continuous, e.g. 20 → 80 |
| Node label | `label` (metabolites) or `genes` (reactions) | passthrough |
| Edge width | `max_current` | continuous, e.g. 1 → 8 |

Node attributes: `label`, `type`, `role`, `log2fc`, `p`, `genes`, `rank`,
`final_score`, `conductivity(_loo)`, `bottleneck(_loo)`,
`accumulated_current`, `only_reaction_of`. Edge attributes: `mean_current`,
`max_current`, `side`, `reversible`.

### Pruning-stage diagrams

`python -m metaboenrich.stage_diagrams` (after `python -m metaboenrich.structure`)
writes one Cytoscape file per pruning stage to `results/stage_diagrams/`,
all on **the same layout**, so a node sits in the same place at every
stage. It draws the nodes the structural check is about: nodes that alone cut
off 5+ metabolites and their pockets, the busiest hubs, and islands of 4+
metabolites (about 1,300 nodes). Regions: nodes removed by pruning on the left
(grouped by the stage that removed them), the main network in the centre,
islands on the right.

To open: **File → Import → Network from File** and pick a `.cyjs` file (the
layout comes with it; don't re-run a layout). Then **File → Import → Styles
from File**, pick `metaboenrich_pruning_style.xml`, and choose the
"Metaboenrich pruning" style in the Style panel. Encodings match the Pruning
Atlas: fill = pocket size (grey 0, blues 1 → 20+), size = structural current,
circle = metabolite, square = reaction, thick dark border = cuts off a pocket,
dashed border = inside a pocket, dotted border = island, faint = removed by
this stage. Every value is also a column in the node table (`role`, `pocket`,
`pocket_of`, `structural_current`, `removed_at`, …).

## The locked network

`network/` holds the exact network every analysis runs on, as built from
Human-GEM v2.0.1 with the currency rules and reaction edits in this
repository:

| file | contents |
|---|---|
| `network_info.json` | provenance: model version, URL and SHA-256, and every currency, pool and reaction-edit setting |
| `nodes.tsv` | 3,958 metabolites (with formula, HMDB/KEGG/ChEBI ids, cofactor family) and 6,377 reactions (with genes, reversibility) |
| `edges.tsv` | 16,356 metabolite–reaction edges, marked substrate/product |
| `network.graphml` | the same network for Cytoscape, without scores |
| `currency_edges.tsv` | every cofactor–reaction decision |

`tests/test_network_snapshot.py` rebuilds the network from the model and
fails if it no longer matches `network/`. After an *intentional* change to
the currency rules or reaction edits, regenerate the snapshot and commit it:

```sh
.venv\Scripts\python -m metaboenrich.export_network --out network
```

The Human-GEM SBML itself is not committed. It is fetched from the pinned
release URL and verified by hash.

## How it works

1. **Graph (protocol §1.1).** One node per metabolite and one per reaction,
   with an edge between a metabolite and each reaction it takes part in; all
   edges have conductance 1. Compartments are collapsed, because a DAA
   measures total abundance. Dropped: the biomass objective, blocked
   reactions, reactions with more than 20 metabolites
   (`--max-reaction-size`), and reactions left with fewer than 2 distinct
   metabolites (transport, exchange).

2. **Currency metabolites.** H⁺ is in 4,540 Human-GEM reactions and H₂O in
   3,496. Left in, these and the cofactors would connect nearly every
   metabolite in one or two steps, so current would bypass real pathways.
   The defaults are in `metaboenrich/network.py`:
   - **Inorganic** (H⁺, H₂O, Pi, PPi, O₂, CO₂, NH₃, ions) and **generic
     carriers** (the generic `[protein]` node, ferredoxins, cytochrome b5,
     thioredoxins) are removed from every reaction.
   - **Cofactors stay in the network through their own synthesis and
     breakdown, and are removed only where they act as exchangers in a
     cycle**, i.e. where a partner form of the same cofactor is on the other
     side of the reaction. The families (`COFACTOR_FAMILIES`) are
     ATP/ADP/AMP, GTP/GDP/GMP, UTP/UDP/UMP, CTP/CDP/CMP, NAD⁺/NADH,
     NADP⁺/NADPH, FAD/FADH₂, CoA, SAM/SAH, PAPS/PAP, ubiquinone/ubiquinol and
     PLP/PMP. **Loaded carriers** also count as partners. A metabolite
     qualifies if its name contains the carrier as a word (UDP-glucose,
     udp-ribose, CDP-choline, CMP-sialic acid, acetyl-CoA; not dUDP) and its
     formula contains the carrier's formula plus extra carbon. Members of
     other cofactor groups never qualify; ATP's formula contains every atom
     of CMP, but ATP is not a loaded CMP.

     Partners are **paired one-to-one** within each group, closest formulas
     first, and a cofactor left unpaired is kept. In adenosine kinase
     (ATP + adenosine → ADP + AMP), ATP pairs with ADP, so the AMP made from
     adenosine stays in the network as AMP synthesis. Loaded carriers may
     partner more than one cofactor, because reactions are stored as sets
     and lose stoichiometry (thiolase makes 2 acetyl-CoA).

     Examples: hexokinase's ATP → ADP is removed, while
     adenylosuccinate → AMP, adenosine → AMP, UTP → CTP, dephospho-CoA → CoA
     and NAD⁺ → nicotinamide + ADP-ribose are kept. In Human-GEM this keeps
     168 cofactor–reaction links and removes 6,808.
   - Reactions feeding **lumped pools** (biomass pools, "cofactors and
     vitamins", "xenobiotics", "steroids", "vitamin A/D/E derivatives") are
     dropped entirely.

3. **Reaction edits.** `metaboenrich/reaction_edits.tsv` removes specific
   metabolites from specific reactions to correct annotation problems. Each
   row gives its reason. There is currently one: SCLY (MAR07133) is written
   with PLP → pyridoxine-phosphate as reactant and product. That made it the
   vitamin B6 pool's only link to the rest of the network, so it ranked
   first whenever B6 vitamers changed. Without it, the B6 vitamers form their
   own island. Pairs within B6 still run; pairs between B6 and other
   metabolites are listed in `excluded_pairs.tsv`.

4. **Sources and targets (§1.2–1.3).** Significant DAA metabolites with
   log2FC < 0 are sources and those with log2FC > 0 are targets. φ =
   |log2FC| is recorded. Protocol §1.3 has it the other way round, and
   `--sources increased` follows it (D20). Swapping sources and targets
   negates every current, and every score uses |current|, so current-flow
   results don't depend on this choice. Directed mode and the walk do.

5. **Current flow (§1.4).** For every pair (s, t), solve L x = b with
   b_s = +1 and b_t = −1. Instead of forming the pseudoinverse, each
   connected component's Laplacian is grounded and LU-factorised once. By
   linearity x_st = y_s − y_t, so |S| + |T| sparse solves cover all |S| × |T|
   pairs. Edge currents follow from Ohm's law, I = B x, and a node's
   throughput is ½ Σ|I| over its edges.

6. **Scoring (§1.5).** Conductivity and bottleneck are defined as in the
   score table above. **Leave-one-out** scoring handles a specific artifact.
   A measured metabolite with only one route into the network forces all of
   its current through that route. That would give the route the top
   bottleneck score from that one metabolite alone, however small its fold
   change. Taking the lowest score after leaving out each source or target
   in turn means a reaction ranks highly only if its score doesn't depend on
   any single metabolite.

7. **Directed mode (§2.2).** Reaction direction comes from the flux bounds:
   irreversible reactions go substrate → reaction → product only, and
   reversible reactions go both ways. Pairs with no directed s → t path are
   excluded; the remaining pairs use the undirected calculation.

8. **Absorbing random walk (`--mode walk`, experimental).** Instead of
   current, walkers start at the sources, in proportion to |log2FC|, and step
   along reaction directions until a target absorbs them. Reversible reactions
   become a forward and a backward state, and a walker may not undo its last
   step, so it cannot hop between co-substrates. Walkers that reach a dead end
   are lost, and only walks that reach a target are scored. Scores keep the
   same columns: throughput is net walker traffic, `bottleneck` is the
   largest share for any single source, and `net_forward` in `reactions.tsv`
   says which direction a reaction is used in. For a source,
   `source_target_metabolites.tsv`'s `conductivity` is the probability that
   its walkers reach a target; for a target, the share of walkers it absorbs.
   Leave-one-out scoring isn't available. Directed cycles can circulate
   walkers, so throughput can exceed 1. See D17 in
   [docs/decisions.md](docs/decisions.md) for the benchmark. The walk is
   reported under both orientations: "sources = up" (significantly increased
   metabolites are the sources, decreased are the targets; `--sources
   increased`, as in D17) and "sources = down" (decreased are the sources,
   increased are the targets; `--sources decreased`, the default). On the
   inborn-error benchmark, over the 20 primary disorders, the causal gene's
   median group rank among 2,302 genes is 48 with sources = up and 284 with
   sources = down (over the 19 it can score); current flow is 88.5 either
   way. A likely reason, not tested: with sources = down, walkers start on
   the product side of the enzyme block. See D20, D21 and
   [docs/_out_of_date/rw_report.html](docs/_out_of_date/rw_report.html).

## Decisions still open

These are placeholders for the three of us to settle, not settled methodology:

- **Conductivity and bottleneck** are not defined in the protocol; the
  definitions above are the prototype's.
- **Final score**: the mean of percentile ranks is a placeholder.
- **Fold-change magnitude** doesn't enter L x = b as the protocol is written,
  so by default it has no effect. `--pair-weight fc` is one way to include it.
- **Directed current (§2.3)** is not implemented. The protocol doesn't
  specify the directed Laplacian, and a linear solve can't by itself enforce
  one-way current.
- **Genes** take the best score among their reactions; GPR and/or logic is
  ignored.
- **More cofactors?** Glutathione (GSH/GSSG, 174 reactions), THF,
  acetyl-CoA, glutamate/AKG and carnitine are treated as ordinary
  metabolites. Each is one line to add to `COFACTOR_FAMILIES`.

## Known limitations

- **Dead-end reactions are never scored.** A reaction left with one
  metabolite after currency handling is dropped, because current that enters
  it has no second edge to leave by: it would always carry zero current. In
  Human-GEM, 26 reactions fall in this group, including carbamoyl-phosphate
  synthetase (CPS1: ATP + CO₂ + NH₃ → carbamoyl-phosphate), superoxide
  dismutase, the peroxidases, sulfite oxidase and formate dehydrogenase.
  Their genes can never appear in `genes.tsv`, whatever the data. The other
  dropped reactions are transport (4,129), exchange/sink/demand (1,656) and
  reactions made only of currency (577, mostly ATPases, ATP-driven transport
  and catalase).

- **Forced routes shared by several metabolites.** Leave-one-out handles a
  route forced by one metabolite, but not a single-exit pocket holding two or
  more significant metabolites. The one case found so far (vitamin B6 via
  SCLY) is corrected by a reaction edit; others would need their own edits.
- **Nucleotide shortcuts.** Ribonucleotide reductase (ADP → dADP, …) and
  RNA/DNA synthesis and breakdown are kept, so the nucleotide families
  connect through dNTPs and an RNA node. The exodeoxyribonuclease reactions
  (RAD1/TREX1) rank highly in every comparison so far and may reflect this.
- **Mapping coverage.** Only about half of Human-GEM metabolites carry an
  HMDB id, and drugs, food compounds and predicted HMDB entries have no
  reactions. Check `daa_unmapped.tsv`.
- **Dead ends.** Some metabolites are only produced or only consumed in
  Human-GEM. Directed mode excludes all pairs of an only-produced source or
  an only-consumed target. (R)-2-hydroxyglutarate is only produced, so its
  pairs are all excluded when it is decreased (or, with `--sources
  increased`, when it is increased).
- **No statistics on scores yet**, e.g. permutation of DAA labels.

## Development

```sh
.venv\Scripts\python -m unittest discover -s tests -t . -v
```

| path | contents |
|---|---|
| `metaboenrich/gem.py` | SBML parser and pinned Human-GEM download |
| `metaboenrich/network.py` | graph construction, currency rules, reaction edits |
| `metaboenrich/daa.py` | DAA loading and identifier mapping |
| `metaboenrich/flow.py` | current flow and leave-one-out scores |
| `metaboenrich/walk.py` | absorbing random walk (`--mode walk`, experimental) |
| `metaboenrich/cytoscape.py` | GraphML writer |
| `metaboenrich/__main__.py` | command-line entry point and scoring |
| `metaboenrich/export_network.py` | writes `network/` |
| `metaboenrich/structure.py` | data-free structural check across pruning stages: per-node degree, structural current (random sources/targets) and pocket size; `python -m metaboenrich.structure --out results/structure` |
| `metaboenrich/reaction_edits.tsv` | model corrections |
| `tests/` | toy-network checks of the solver, the leave-one-out scores (against brute force), the currency rule, and the network snapshot |
