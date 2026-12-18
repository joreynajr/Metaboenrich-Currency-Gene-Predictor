# MetaboCatalyst boost: archive of the 2026-12-04 result (D44)

This folder holds everything behind the boost result: the exact network, the inputs for every comparison, the
scripts, the results and a self-check. It was written by `tools/archive_boost.py` and committed on branch
`null-calibration`. `MANIFEST.tsv` lists the SHA-256 of every file. `environment/environment.json` records the
Python version, the hashes of the Human-GEM and atom-map inputs, and the code commit the archive was built from.

## The result

These are the results on 75 comparisons from 52 studies, with causal genes ranked among a shared list of 1,060
genes. A lower rank is better. The numbers were judged on this test set, so they are optimistic until they are
confirmed on new comparisons.

| Method | Top 1 | Top 10 | Top 20 | Top 50 | Median rank |
|---|---|---|---|---|---|
| Walk capped at 12 reactions | 3 | 15 | 17 | 30 | 113 |
| **Boost (one list)** | **7** | **21** | **26** | **35** | **72** |
| Block + capped walk, better of two ranks (two lists) | 6 | 20 | 26 | 34 | 69 |
| Reafect | 3 | 22 | 28 | 34 | 107 |

The cluster sign test (two-sided) compares boost with each other method:

| Boost vs | Clusters where boost is better / worse | p |
|---|---|---|
| Two-list version | 31 / 8 | 0.0003 |
| Reafect | 27 / 22 | 0.57 |
| Capped walk alone | 17 / 32 | 0.044 |

Against the capped walk alone, boost loses small amounts on distant causal genes.

`results/blend_walk_summary.md` has every setting and every comparison. Guided walk and switch were tested
alongside boost and do not help.

## How boost works

The steps below are applied to each comparison.

1. **Network.** The 3-rule pruned Human-GEM network (`network/`, rules in `rules/3_rule_pruning_methods.md`):
   - 3,808 metabolites, 6,066 reaction nodes and 12,688 edges;
   - edge-list fingerprint `4d138f87…6561`, as in `network/manifest.json`.

2. **Walk.** Run the absorbing random walk:
   - sources are the significantly increased metabolites;
   - targets are the significantly decreased ones;
   - walkers start in proportion to |log2FC|, follow reaction directions (`network/arcs.tsv`), and every target
     absorbs them;
   - only walkers absorbed within 12 reactions count (D41/D42);
   - one-sided data (no decreased metabolites): the measured, unchanged metabolites absorb instead.

   Genes take their best reaction's score and are ranked 1…n. Genes with no walk traffic tie at the bottom.

3. **Block score** (D38 N1). Each metabolite gets a value x:
   - x = +|log2FC| if it increased significantly;
   - x = −|log2FC| if it decreased significantly;
   - x = 0 otherwise.

   A reaction scores Σ x over its substrates − Σ x over its products:
   - substrates and products are taken in the direction the network allows, so a backward-only reaction swaps
     them;
   - a reversible reaction takes the absolute value.

   A gene takes its best reaction. Only positive scores count; a positive score means substrate up and/or
   product down at that reaction.

4. **Boost.** Combine the two:
   - position = 1 − (walk rank − 1) / n;
   - boost score = position × (1 + 0.3 × block score);
   - rank genes by boost score, highest first.

   The weight 0.3 was chosen by leaving one study out at a time; it was picked for all 52 studies. The results
   for 0.1 and 1 are nearly the same.

The code is in `metaboenrich/blend.py`, copied in `scripts/`. It runs from the command line with
`python -m metaboenrich --mode boost --daa <table>`.

## Worked example, by hand

The comparison is `MTBLS4223_HILIC_neg` (causal gene OGDH), with n = 1,060.

- **OGDH's walk rank** (`inputs/cap12_ranks.tsv.gz`) is 101, so position = 1 − 100/1,060 = 0.9057.
- **OGDH's best reaction** is oxoglutarate dehydrogenase. Its substrate 2-oxoglutarate (AKG) increased, with
  |log2FC| used = 1.5406 (`inputs/unit_inputs.tsv`). Its product is unchanged, so x = 0. The block score is
  1.5406 − 0 = 1.5406.
- **Boost score** = 0.9057 × (1 + 0.3 × 1.5406) = 0.9057 × 1.4622 = 1.3242. That gives a boost rank of 38;
  the walk alone gave 101.
- **For comparison,** the top gene ADSL has walk rank 1 (position 1.0) and block score 2.0977. Its boost score
  is 1 × (1 + 0.6293) = 1.6293.

## Files

| Path | What it is |
|---|---|
| `network/nodes.tsv`, `edges.tsv` | Every node (metabolite or reaction node, with Human-GEM reactions and genes) and every edge (metabolite, reaction node, substrate or product side) |
| `network/arcs.tsv` | Allowed walk steps (from → to); a reversible reaction has arcs both ways |
| `network/manifest.json` | Pruning steps, parameters, input hashes, counts, edge fingerprint |
| `rules/` | Pruning rules (`3_rule_pruning_methods.md`), all decisions (`decisions.md`; walk D17, orientation D20–D21, block score D38, cap D41–D42, boost D44), Rule 2 couples, reaction edits |
| `inputs/unit_inputs.tsv` | For each comparison, every measured metabolite on the network with its role, log2FC, p and the \|log2FC\| used; the roles are increased, decreased, unchanged, or ground (absorbs in one-sided data) |
| `inputs/comparisons.tsv` | Comparison, study (cluster), perturbation, causal genes, Reafect's rank |
| `inputs/shared_genes.tsv` | The shared list of 1,060 genes all methods are ranked on |
| `inputs/cap12_ranks.tsv.gz` | Ranks from the walk capped at 12 reactions, per comparison |
| `results/blend_walk_*` | Summary, per-comparison causal ranks for every method and setting, full rankings |
| `results/budget_curve_summary.md` | The step-cap curve that chose 12 (D42) |
| `scripts/` | The package (`metaboenrich/`) and the tools used, as of this archive |
| `check.tsv` | Boost recomputed from `inputs/` alone versus the stored ranks: identical in 75 of 75 |
| `environment/` | `pip freeze`, Python version, data hashes |

## Reproducing

Run these from the repository root, with the repo's Python (`.venv`).

The metabolite name table `data/id_translation.csv` is needed to map metabolites given by name. It is kept out
of git on purpose, so restore it from your local copy. Its SHA-256 is in `environment/environment.json` under
`data_sha256`.

**Check the archive.** This takes about 2 minutes. It rebuilds the network, recomputes boost from the archived
inputs, compares with the stored ranks and rewrites the archive:

    python tools/archive_boost.py --out <new folder>

`check.tsv` must show 75/75 identical. The network's `manifest.json` must give the same `edges_sha256`.

**Full rebuild from the raw data.** This takes hours. Reafect's ranks need its own clone and Python; its code is
never copied here (all rights reserved).

    python tools/reafect_bench.py units-input   --reafect R --work W            # repo Python
    python tools/reafect_bench.py reafect-units --reafect R --work W --workers 6 # Reafect's Python
    python tools/reafect_bench.py ours-units    --reafect R --workers 3         # repo Python
    python tools/reafect_bench.py units-compare --reafect R --work W            # repo Python
    python tools/budget_walk.py --caps 2 4 6 8 10 12 14 16 20 24 32 48 --out results/budget_curve
    python tools/blend_walk.py --workers 6                                      # writes results/blend_walk

**On new data:**

    python -m metaboenrich --mode boost --daa <table> --out <folder>

Here every gene on the network is ranked, not just the shared list of 1,060. The boost rank is in `genes.tsv`.
