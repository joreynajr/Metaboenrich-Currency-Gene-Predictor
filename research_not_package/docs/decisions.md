# Decision log

Methodological choices for MetaboCatalyst, with the evidence behind each (the earliest entries date from
Metaboenrich, a separate project that shares this repository). Newest decisions build on older ones; superseded entries are kept and marked.
"Decided by" names who made the call (DM = David Montefusco).

## Scope

### D1. Polar bulk metabolomics; no compartment data (2026-09-29, DM)
The tool analyses bulk untargeted metabolomics of water/methanol-soluble
metabolites, not lipidomics. Input tables carry no cell-compartment
information. Consequences: compartments stay merged (D2); lipid-species
mapping is not a priority; lipid metabolism stays in the network as
intermediates; benchmark cases use polar-signature disorders (D12).

### D2. Merge Human-GEM compartments into one node per metabolite (2026-09-24)
A DAA measures whole-sample abundance, so ATP in cytosol and mitochondria are
one measurement. Alternative: a compartment-aware network with transport
reactions as edges. Rejected for this data (D1); it would also make every
transporter a structural bottleneck.

## Network construction

### D3. Currency metabolites: role-based handling (2026-09-25, DM)
Keep cofactors in the network through their own synthesis and breakdown;
remove them only where they act as exchangers in a cycle (a partner form of
the same cofactor on the other side of the reaction). Inorganics (H⁺, H₂O, Pi,
PPi, O₂, CO₂, NH₃, ions) are removed everywhere, having no meaningful
synthesis. Alternative: remove all cofactors everywhere (the original
approach, `--currency-mode remove`).
Evidence: H⁺ is in 4,540 Human-GEM reactions and H₂O in 3,496; the structural
check shows raw-network current is hub-driven (top 1% of nodes carry 34%).
The role-based network keeps 30 more metabolites and 78 more reactions than
the remove-everywhere network with no extra pockets.

### D4. PLP is a cofactor (2026-09-25, DM)
Pyridoxal-phosphate joined the cofactor list (PLP/PMP family under D3).

### D5. Remove lumped pools and generic carriers (2026-09-25)
Reactions feeding biomass pools, "cofactors and vitamins", "xenobiotics",
"steroids" and vitamin-derivative pools are dropped; the generic `[protein]`
node, ferredoxins, cytochrome b5 and thioredoxins are removed everywhere.
Evidence: MAR00022 lumps CoA, NADH, NADPH, FADH₂, THF and others into one pool
reaction, which would link every cofactor in one step; `[protein]` linked
every amino acid through "[protein] to [protein]-L-X" reactions.

### D6. Reaction edit: SCLY B6 vitamers (2026-09-25, DM)
Human-GEM writes SCLY (MAR07133) with PLP → pyridoxine-phosphate as
reactant/product. SCLY uses PLP as a bound cofactor; the annotation made SCLY
the vitamin B6 pool's only link to the network, and it ranked first whenever
B6 vitamers changed. The two metabolites are removed from MAR07133
(`metaboenrich/reaction_edits.tsv`). Consequence: the B6 vitamers form an
island; pairs between B6 and other metabolites are excluded.

### D7. Cofactor pairing fix (2026-09-28, DM approved; v0.1.1)
Pair partner forms one-to-one by closest formula; loaded carriers must be
named after the carrier. Fixed two errors found by inspection: adenosine
kinase's AMP counted as exchange; ATP counted as "loaded CMP". 33 decisions
changed; 10 salvage reactions restored.

## Scoring

### D8. Leave-one-out scoring (2026-09-25) — superseded by D9
Introduced so a reaction forced by a single metabolite with only one route
out would not rank first on that metabolite alone. Evidence at the time: in
the lab's exploratory data it removed several top hits that each rested on a
single measured metabolite.

### D9. Raw scoring is the default (2026-09-29)
Evidence (inborn-error benchmark, 20 disorder groups, rank of the causal gene
among 2,302 network genes): raw median 88 (top 3.8%), 11 of 20 in the top 100;
leave-one-out median 236.5, 9 of 20; neighbour baseline 1,165 (random).
Leave-one-out penalises exactly the single substrate–product signal typical of
an enzyme defect (GAMT: rank 2 raw, 1,888 leave-one-out). Leave-one-out stays
available (`--scoring loo`) and in every `reactions.tsv`.

### D10. One-sided flow (2026-09-29, DM: work around limitations)
When nothing significant goes down (or up), current is exchanged evenly with
the measured, unchanged metabolites. Without it, 4 of 20 benchmark groups
(PKU, ABAT, HMGCL, HLCS) could not run. Checked against the pseudoinverse.

### D11. Transporters as a separate list (2026-09-29)
Transport reactions vanish when compartments merge, so transporter genes
(e.g. SLC2A1/GLUT1) are scored by the metabolites they carry, in
`transporters.tsv`. Kept apart from enzyme ranking because every changed
metabolite has transporters and they would crowd enzymes out of the top.

## Evaluation

### D12. Benchmark: inborn errors with polar signatures (2026-09-29, DM: hard data only)
Plasma z-scores from Miller et al. 2015 and Thistlethwaite et al. 2020
(Baylor), via the CTD package on CRAN. Causal genes are standard assignments
for each diagnosis; sources (OMIM phenotype entries, GeneReviews chapters)
were added to `benchmarks/cases.tsv` on 2026-10-16 and confirm every gene
(TMLHE deficiency has no OMIM phenotype entry). Excluded: Zellweger spectrum and RCDP (lipid), MCAD and
VLCAD (fatty-acid oxidation), lysinuric protein intolerance (transporter;
now testable via D11). Cobalamin defects kept as secondary (many genes).
Baseline: rank each enzyme by significant metabolites its reactions touch.

### D13. Name mapping (2026-09-29, DM: use the lab's id_translation)
Metabolites given only by name are mapped through the lab's KEGG/HMDB synonym
table, then by an unambiguous loose-name match (stereo prefixes, punctuation
and acid/salt forms ignored; cis/trans kept; keys under 5 characters
rejected). Every match is labelled in `daa_mapping.tsv`.

### D14. Blind protocol for published datasets (2026-09-29)
Tool settings frozen and committed (8d4a8da) before running; predictions
committed before building or reading the answer key (each paper's conclusions
and the "Expected tool prediction" sheet). Answers are judged against paper
conclusions (genes, pathways, processes), not only single genes.

### D15. Carbon-skeleton channels: built, kept optional (2026-09-30, DM proposed)
Idea: keep a substrate–product link only where carbon atoms pass between the
two molecules (atom mapping; after Arita 2004, PNAS), so group transfers
(phosphate, amino group, electrons) create no path. Implementation: each
reaction becomes one channel per carbon-sharing pair (`--atom-pairs`,
`metaboenrich/atoms.py`); unmapped reactions are kept whole and flagged.
Pairs: KEGG RCLASS (curated, 2,058 Human-GEM reactions) and RXNMapper on
Human-GEM's own SMILES (5,794 reactions mapped; 1,067 lack structures, 227
too long for the mapper). Raw atom maps invent cross-pairs in transaminases;
the cleaning rule (keep a pair if it is the product's main carbon donor or the
substrate's main destination) was chosen by agreement with KEGG on 2,027
reactions: precision 90.0%, recall 96.3% (raw: 85.4% / 98.3%). KEGG itself
omits minor carbon donors (e.g. carbamoyl-phosphate → citrulline in OTC).
Evidence (group benchmark, raw scoring, median rank / top 100 of 20):
current 88 / 11; channels with KEGG overriding the mapper 101 / 10; union
101.5 / 10; mapper first 78.5 / 11. Large per-disorder swings both ways
(glutaric aciduria 930 → 293 with union; OTC 168 → 971 with KEGG override).
Hub concentration falls (top 1% of nodes 21% → 19%; acetyl-CoA no longer the
largest hub) but islands grow (199 → 274 metabolites). Not adopted as default:
no clear gain on a 20-disorder benchmark. Revisit with a larger benchmark.
Carbon links alone, with no currency rules, do not solve the hub problem: CoA
stays a hub in 1,237 reactions and the busiest 1% of nodes still carry 26% of
current (raw 34%, current network 21%); benchmark median 153 vs 88. Documented
in the Carbon Channel Atlas (`docs/carbon_atlas.html`).

### D16. Which pruning steps matter for finding the faulty enzyme (2026-09-30)
Group benchmark, raw scoring, median rank (of ~2,300 genes) / top 100 of 20:
raw network 161.5 / 8; inorganics removed 137 / 9; cofactors role-filtered
87 / 11; pools dropped 88 / 11; reaction edits 88 / 11; cofactors removed
everywhere 86 / 11. Almost all of the gain comes from removing inorganics and
filtering cofactors. Dropping pools and the SCLY edit fix specific structural
artifacts but do not change this benchmark. Role-based filtering (D3) matches
removing cofactors everywhere while keeping 30 more metabolites.

### D17. Absorbing random walk: built, kept optional (2026-10-01, Reyna: plainest version, hooks 1–2) — orientation-dependent parts superseded by D20
Direction-respecting alternative to current flow (`--mode walk`,
`metaboenrich/walk.py`). Walkers start at the sources in proportion to
|log2FC| (hook 1) and follow reaction directions from the flux bounds. All
targets absorb together; with `--walk-kappa K` a target absorbs a walker with
probability 1 − exp(−K·|log2FC|) and lets the rest walk on (hook 2). Reversible
reactions are split into a forward and a backward state, and a walker may not
reverse the step it just took. Without that rule, forward-then-backward through
one reversible reaction is a co-substrate hop in two steps. Dead ends leak, and
scores use only walks that reach a target (Doob h-transform). One sparse LU per
run (21,787 states, 0.3 s on Human-GEM). Scores reuse the current-flow tables:
throughput from net traffic per edge, plus `net_forward` (> 0: the reaction is
used in its forward direction). Leave-one-out is not defined. Checked against
a Monte Carlo simulation on a toy network (max difference 0.005).
Evidence, inborn-error benchmark, raw scoring, rank of the causal gene among
2,302 genes. Group level, 20 primary disorders, median / top 100 / top 10:
current flow 88.5 / 11 / 3; walk 48 / 13 / 5. Patient level, 159 primary
patients: current flow median 134, 47% in the top 100, 5% in the top 10; walk
67, 55%, 28%; the walk is better for 71% of patients and in 14 of 20
disorders. Largest gains: MSUD 33 → 1, PKU 186 → 16, PA 1,187 → 176,
citrullinemia 82 → 20 (group). Partial absorption changes almost nothing:
group medians 45.5–47 for K = 0.5, 1 and 2 vs 48 with full absorption; patient
median 70 at K = 1 vs 67.
Losses explain where direction hurts. AADC (88 → 1,317): the main source is
3-O-methyldopa, which COMT makes irreversibly *from* L-DOPA, the blocked
substrate. Walkers cannot run back to L-DOPA and then forward through DDC, so
accumulated shunt products point away from the block. Homocystinuria
(181 → 765): the only decreased metabolite is cortisol, so there is no
informative sink. In both, under 4% of walkers reach a target.
Only 20% of released walkers reach a target on the synthetic example: most end
in directed dead ends, which is why conditioning on success matters.
Not adopted as default: it is a methods change to §2.3, the gain comes from
one benchmark, and the blind predictions (D14) were made with current flow.
Decide before the next blind round. Not tried: biased steps (hook 3), unchanged
metabolites as leaks (hook 4), the reverse "activation" orientation.
Superseded by D20: all walk numbers above, the two loss cases and the 20%
figure were made with sources = increased. The activation orientation has now
been tried and is the default.
Superseded by D21: the patient-level numbers above are no longer reported.

### D18. 3-rule pruning (2026-10-02 to 2026-10-06; DM with Claude Code and Claude Science)
A carbon-based network with no hand-made currency lists, replacing the carbon
method of D15 as the candidate for publication (`docs/3_rule_pruning_methods.md`).
Steps: drop pools (by label), biomass and transporters with carbon cargo; Rule 1
carbon links; Rule 2 cofactor couples (pair in 10+ reactions); Rule 3 carriers
found from structure (whole inside 10+ partners, always at the same atom, through
a heteroatom: CoA, carnitine, glutathione, cholesterol); safeguard: a reaction
emptied by the rules keeps its rarest link (never for membrane-crossing
reactions). Evidence (group benchmark with the id_translation lookup, median
rank / top 5% of 20): carbon method 130 / 9; + Step 1 118 / 10; + Rule 3
114.5 / 10; + safeguard 112.5 / 10; first method 88 / 11. Rule 3 was found by
tracing methylmalonic acidemia: CoA carried ~31% of all current and bypassed
MMUT. Rejected along the way: the safeguard as first specified (would restore
~510 ATP links from pumps, Step 0 review), and merging long acyl-CoAs (removes
the CoA hub but does not help the benchmark). Open: false cross-links from tied
atom maps in ~65 reactions; couple cutoff sensitivity.

### D19. Benchmark uses the id_translation lookup (2026-10-02)
`--id-translation` matches patient metabolite names through the lab's synonym
table; without it propionylcarnitine (listed as O-propanoylcarnitine in
Human-GEM) was missed in methylmalonic acidemia. All 3-rule pruning comparisons
use it; earlier benchmark numbers (D15–D17) were without it.

### D20. Significant decreases are the sources (2026-10-16, Reyna: the original orientation was backwards)
New option `--sources {decreased,increased}` on `python -m metaboenrich`, the
benchmark and `benchmarks/published_predictions.py`; default `decreased`.
Significant metabolites with log2FC < 0 are the sources and log2FC > 0 the
targets. A log2FC of exactly 0 gets no role, and phi = |log2FC| is unchanged.
This departs from protocol §1.3, which makes increases the sources; the
protocol PDF was not edited. `--sources increased` restores the protocol's
orientation. `summary.json` and the benchmark's `run_info.json` record
`"orientation"`; runs without that key used `increased`.
Reyna judged the original assignment backwards. This is the
"activation" orientation D17 listed as not tried. One-sided data (D10, rule
unchanged): with only increases there are now only targets, and the measured,
unchanged metabolites act as the missing sources.
Current flow does not change. Swapping sources and targets negates every
current, all scores use |current|, and the pair weight is symmetric. Checked:
example DAA genes and reactions identical (max difference 2e-15); group
benchmark raw and leave-one-out ranks identical for all 21 disorders; patient
raw ranks identical for all 166 patients, and one leave-one-out rank differs
at the tail (HEP-GAMT-8: 1,887 vs 1,873 of 2,302, a float tie). Unit tests
lock this in. Directed mode (`--mode directed`) is not symmetric; no stored
output used it.
The absorbing walk changes and is much worse on the inborn-error benchmark
(rank of the causal gene among 2,302 genes; 20 primary disorders, 159
patients with a walk rank). Group level, median / top 10 / top 100: walk with
sources decreased 284 (over the 19 disorders it can score) / 0 / 6; walk with
sources increased (D17) 48 / 5 / 13; current flow 88.5 / 3 / 11. Patient
level, median / top 10 / top 100 / top 500: walk decreased 459 / 5.6% /
18.8% / 51.9%; walk increased 67 / 28.1% / 55.0% / 78.8%; current flow 140
(145 over the 159) / 5.0% / 46.9% / 78.8%. The walk ranks the causal gene
above current flow for 28% of patients (was 71%) and in 4 of 20 disorders by
patient median (was 14); 4 patients have it first (was 25). Median share of
walkers that reach a target: 1.8% group, 2.1% patient (was 6.6%, 3.8%).
Partial absorption still changes almost nothing: group medians 284–285 for
K = 0.5, 1 and 2; patient median 467 at K = 1 vs 459. Largest losses vs
current flow (group): TMLHE deficiency 4 → 1,172, TYMP deficiency 1 → 212, MCC
deficiency 23 → 1,649, argininemia 89 → 2,013, PKU 186 → 1,134. Largest
gains: ABAT 282 → 18, PA 1,187 → 170, ADSL deficiency 362 → 71, MMA
439 → 106. Isovaleric aciduria can no longer be scored at group level: no
walker reaches a target (was 64; current flow 17). One of its two patients is
also unscored.
A reading, not a test: in an enzyme defect the substrate side usually rises and
the product side falls. Walkers now start on the product side and must follow
reaction directions to the increased metabolites, which lie upstream of the
block, so the faulty enzyme is seldom on a successful route. The D17 loss
cases read differently. AADC: 3-O-methyldopa is now a target; walk rank 1,502
(was 1,317; current flow 88), 0.1% of walkers reach a target. Homocystinuria:
cortisol, the only significant decrease, is now the only source; rank 604
(was 765; current flow 181), 8.7% reach a target. On the synthetic example
26.5% of walkers reach a target (was 19.8%) and all 72 pairs are reached (was
63).
Reyna kept `decreased` as the default after seeing these results. The blind
predictions in `predictions/published_v1` stay sealed (D14).
`predictions/published_v2` holds the same 111 units rebuilt under the new
orientation from v1's `daa_mapping.tsv` (`--from-run`). All 66 run units keep
the diagnosed gene's rank; 55 of 66 top-15 gene lists are identical and the
other 11 reorder only within exact ties.
Open: test the walk on data where a flux increase is expected (an activated
pathway); directed mode under the new orientation is untested.
Superseded by D21: the patient-level numbers above are no longer reported.

### D21. Group level only; walk reported under both orientations (2026-10-19, Reyna: no differential analysis from a single person)
Patient-level results are removed from every current report and document:
per-patient runs (one patient's z-scores against a reference population,
significant if |z| ≥ 2), patient medians, shares of patients in the top k,
counts of patients where one method beats another, and patient rows in
tables. A single person gives no differential analysis. Cohort sizes stay
(e.g. MSUD, 18 patients, pooled at group level). The benchmark's default is
now `--levels group`; `--levels patient` still exists for reference only.
Historical text (D17, D20, CHANGELOG entries before 2026-10-19) is kept.
The walk is reported under both orientations, side by side:
"sources = up" (significantly increased metabolites are the sources,
decreased are the targets; `--sources increased`, protocol §1.3, the
orientation before D20) and "sources = down" (decreased are the sources,
increased are the targets; `--sources decreased`, the default since D20).
Evidence (group level, 20 primary disorders, raw scoring, rank of the causal
gene among 2,302 genes), median / top 10 / top 100: current flow (either
orientation) 88.5 / 3 / 11; walk, sources = up 48 / 5 / 13; walk,
sources = down 284 (over the 19 it can score; isovaleric aciduria unscorable)
/ 0 / 6. Partial absorption, κ = 0.5 / 1 / 2: sources = up medians 45.5 / 47 /
46.5, top 10 5, top 100 13; sources = down medians 284 / 284 / 285, top 10 0,
top 100 6. Current flow gives identical ranks under both orientations for every
disorder. The sources = up runs were rerun on current code on 2026-10-19
(`results/bench_rw_up/`) and match the archived 2026-10-01 runs
(`results/_increased_2026-10-01/`) exactly; sources = down runs are from
2026-10-16 (`results/bench_rw/`). Example: MSUD, causal gene walk rank 1 with
sources = up and 888 with sources = down; current flow 33 either way.
A reading, not a test: in an enzyme defect the substrate side usually rises
and the product side falls. With sources = up, walkers start at the
accumulated substrates and the blocked enzyme lies on their way to the
depleted products. With sources = down they start on the product side, so the
faulty enzyme is seldom on a successful route.

### D22. Evaluation data rules for the null calibration (2026-11-11, DM)
`benchmarks/data_registry.tsv` lists every evaluation unit (collections
A_inborn_errors, B_published, C_workbench), dropped ones included with a
reason; every run reports against all of it.
1. A text p-value such as "NR (IPA filter p<0.05 only…)" counts as
   significant (p = 0.049, as `published_predictions.clean_p` already does).
2. Per-subject z-score sources (Burrage 2019, Alaimo 2020, Kennedy 2019,
   Wangler 2018, Glinton 2024) collapse to a group mean, as `group_daa` and
   D21. A unit whose subjects all have different disorders (Alaimo 2020) has
   no group and is not run.
3. Workbench comparisons: Welch t-test, significant if raw p < 0.05, no
   multiple-testing correction (several designs are n = 5 vs 5).
4. Reaction nodes with no null traffic (zero null variance, no z-score) keep
   their raw score, ranked alongside the corrected nodes.

### D23. MTBLS3628 added to the evaluation data (2026-11-17, DM)
MetaboLights was excluded on 2026-11-11 (D22 context). One deposit is now admitted:
MTBLS3628 (Zheng 2023, FH-deficient RCC), the only screened MetaboLights study with
per-sample values for polar assays. Collection `D_metabolights`. Contrast FH-deficient
RCC vs FH-wildtype RCC (10 vs 10), normal kidney unused, so the difference is FH status
rather than tumour vs normal. HILIC (259 metabolites) and PHILIC (88) are two units on
the same samples. DAA as D22 item 3 (Welch t on log2, raw p < 0.05;
`benchmarks/metabolights_daa.py`). Six other MetaboLights deposits are registered as
dropped with reasons: three deposited no values (MTBLS387, MTBLS3873, MTBLS10743), one
is lipid-only (MTBLS1967), two are weak pharmacological designs (MTBLS337, MTBLS6215).
Reverse-phase (lipid) assays and the 2-metabolite assay of MTBLS3628 are not used.

### D24. Degree-bias corrections evaluated, none adopted (2026-11-18, DM)
Published corrections (DADA alpha_SD, alpha_CD and its uniform rules, Erten 2011;
empirical permutation p, Phipson and Smyth 2010) were compared with no correction on
the causal-gene rank, using the null calibration run
`results/null_calibration/three_rule_decreased_measurable_kNone_n1000_exceed`
(the 1,000-permutation run plus exceedance counts; null identical to the run
without them). Tool `tools/correction_eval.py`, results `results/correction_eval/`.
This records that the evaluation was run; no correction is adopted. The negative control
(no correction) is rebuilt from `nodes.tsv`; it matches Ranker.run's causal-gene
ranks in every unit but not every other gene's rank, because float noise breaks exact
score ties differently (accepted by DM, 2026-11-17).

### D25. Evaluation data is human only (2026-11-21, DM)
The four Adam 2013 comparisons on Fh1-knockout mouse kidney (KO vs CONT, KO vs KO+FH,
KO vs KO+FHcyt, KO vs WT) are dropped from `benchmarks/data_registry.tsv`, reason
"mouse". They had been active and were in every earlier evaluation set, including
`results/correction_eval/` (D24); runs made before this date include them. Adam 2013
Tumor vs Normal (human HLRCC tumour) stays. Every other active unit is human (Workbench
mwTab SUBJECT_SPECIES, MTBLS3628 sample sheet, published unit metadata).

### D26. Inclusion rule for evaluation units; 43 units added (2026-11-23, DM)
Rule: include every comparison that makes a clear, testable prediction, i.e. one named
human gene in the three_rule network was perturbed, so its rank can be scored. Human;
group level with >= 3 samples per side; >= 20 named metabolites with per-sample values in
the assay (replaced by D29: >= 3 changed metabolites in the network); polar abundance data (not isotope tracing, not lipid-only); one specific target
gene in the network. Loss of function (knockout, knockdown, sh/si/sgRNA, patient loss of
function, targeted degradation) is primary; chemical inhibition of one specific enzyme and
overexpression or gain of function of one gene are included as non-primary. Excluded:
genes not in the network, isotope tracing, lipid-only panels, n < 3, drugs without one
specific in-network target, diseases with no single causal gene.
Candidates came from `tools/find_test_data.py` (repository and literature sweep) and
`tools/screen_candidates.py` (data check), curated in `results/data_discovery/curated.tsv`;
each contrast was then checked against the deposited sample groups.
1. Added (status active): Workbench ST003033 (OGDH KO), ST002234 (PRDX1 KO), ST004104
   (PTEN KO), ST002876 (NSD2 shRNA, NSD2-high and NSD2-low lines as two units), ST003787
   (G6PD KO; AN006223 = Polar_GSH injections only), ST003347 (ADSL patient fibroblasts),
   ST003121 (ALG13-CDG organoids), ST003691 (PMM1 KO in PMM2-CDG fibroblasts), ST001441
   (SUCLA2 patient fibroblasts, Day0; the controls are patients with other
   mitochondrial diseases), ST002323 (SETD1A dTAG degradation, 24 h and 48 h); MetaboLights
   MTBLS4722 (IDH1 KO), MTBLS4223 (OGDH KD), MTBLS7840 (PRODH shRNA, naive and primed),
   MTBLS11858 (AK4 shRNA), MTBLS405 (SHMT2 shRNA, with and without glycine). Non-primary:
   FASN inhibitors in BT-474 at the highest dose vs control, intracellular samples
   (ST003365 GSK2194069, ST003411 C75, ST003412 TVB-2640, ST003430 GSK2194069), ST002231
   (IDH1-R132H overexpression vs empty vector; DHODH inhibitor BAY2402234 vs DMSO),
   MTBLS10469 (DZNep, AHCY inhibitor). Each polar assay is a unit, as before (pos/neg,
   HILIC/RP). Clusters (`tools/correction_eval.py` MERGED): ST003347 with ST003499 (the
   same ADSL patients), ST003412 with ST003417 (same TVB-2640 series, probably the same
   extracts).
2. Excluded: SNAP25, RHOC, N6AMT1 knockdowns (not in the network); MTBLS14024 (ACOD1
   knockdown per the study description, but the assay sheet swaps the DPC and DPC_sh
   sample/file names and itaconate is not in the panel, so the groups cannot be
   verified); Fasnall arms and ST003429/ST003433 (Fasnall also inhibits complex I, PMID
   38766222); ST003367 (same samples as ST003411); ST003427 dimethylmalonate, ST003428
   rotenone (multi-subunit complexes), ST003432 LW6 (no single accepted target); ST003431
   (n = 2, no control); ST003409 (giredestrant, ESR1 not in the network; lipid panel);
   ST003123, ST003147, ST003869, MTBLS12643 (isotope tracing); MTBLS1973/1974 (technical
   replicates of single organelle fractions); MTBLS13702 (circRNA), MTBLS11711 (SET, not
   in the network); lipid-only, nutrient, disease-only and n < 3 rejects of curated.tsv.
3. `benchmarks/data_registry.tsv` has a `perturbation` column (inherited defect, gene
   removed or lost, chemically blocked, gene added or altered, not recorded) for every
   row, copied for existing rows from unit_master_v2 (MTBLS3628: gene removed or lost).
   The registry is now the source; `correction_eval` reads it and falls back to
   unit_master only where it is empty (no existing unit changes).
4. Code: `benchmarks/workbench_per_sample.py` writes the Workbench per-sample tables from
   the mwTab (reproduces the existing ones), `benchmarks/metabolights_per_sample.py` builds
   them from MAF + ISA sheets (QC, blank, pool and standard samples dropped). A Workbench
   sub_unit `AN..._<suffix>` is a further contrast from one analysis; selectors may match
   the sample id (`@sample`). Existing DAA outputs are unchanged.
5. Correction (2026-11-23, DM): two B rows recorded as "not recorded" are inherited
   defects and now count as primary: Adam et al 2013 Tumor vs Normal (HLRCC kidney tumour,
   germline FH defect) and Kennedy et al 2019 patient vs reference population (GABA-
   transaminase deficiency patients, ABAT). Ranks are unchanged; only the primary label
   moves (primary 65 -> 67 units, non-primary 30 -> 28).

### D27. Verification ledger thresholds (2026-11-24, DM)

The head-to-head ledger (`tools/report/transparency_bench.py`) marks each row pass,
caveat or fail against these thresholds. They were written down after the first run,
not before it; they apply unchanged to every rerun.

1. Reafect reproduction: largest gap to the paper's top 2.5/5/10% rates <= 5 points
   per cohort.
2. Recomputed causal ranks vs the correction_eval run: pass if every difference is an
   exact score tie (`tools/report/tie_check.py`, relative score difference <= 1e-9 across
   the swapped genes); caveat if some are not ties but none moves more than 5 ranks;
   fail otherwise. First run: walk sources = increased has 3 non-tie moves of <= 5 ranks
   (scores differ by <= 0.09%), a caveat.
3. Benchmark matrix vs head-to-head Reafect percentiles: < 0.01 points. Cluster win
   counts: equal. KEGG manifest: every comparison present, no over-counts.
4. Random ranking: cluster median within 1 point of 50 (a check on the scoring code).
5. No method is given the causal gene: checked by reading the code (Reafect stores the
   disease EC as an output label only).
6. Known limits with no threshold (coverage, input asymmetry, name-matched KEGG ids, the
   D26 relabel, comparisons dropped for no causal gene) are listed as caveats.

### D28. The D26 inclusion rule applies to every unit, not only new ones (2026-11-24, DM)
D26's minimums (>= 3 samples per side, >= 20 named metabolites) had been applied when
screening new candidates, but units registered earlier were never checked against them;
12 of the 95 testable units failed, plus Adam 2013 Tumor vs Normal once its sample size
was read from the paper (2 normal kidney vs 3 tumours from two HLRCC patients, CE-TOFMS;
Adam et al 2013, Cell Rep, PMC3675675). All 27 active registry rows that fail on recorded
numbers are now dropped, reason "D28: ...":
1. Fewer than 3 per side: Miller2015 hmgcl, hcu, iva, tp (2 patients each), hlcs (1);
   Adam 2013 Tumor vs Normal.
2. Under 20 metabolites: Workbench ST000276_AN000441 (9), ST000687_AN001060 (17),
   ST003486_AN005724 (18), ST003487_AN005725 (18), ST003488_AN005726 (15),
   ST003544_AN005821 (16); Kennedy 2019 patient vs reference population (11) and its eight
   plasma sub-groups (1-4); Cappuccio 2017 (9, 18); Glinton 2024 (6); Reisz 2023 (15, 19);
   Wangler 2018 raw concentrations (1). Only the first 13 listed here were testable.
The testable set goes from 95 units (67 primary, 66 clusters) to 82 (56 primary, 26
non-primary, 54 clusters). `build_data_figures` now takes registry status as the source of
membership. Results on the 95-unit set are kept for comparison in
`results/_out_of_date/_sensitivity_95_units_2026-11-24/`. Seven B rows with no recorded sample size
(Du 2023 ×2, Hou 2017, Sebaa 2023, Sidorina 2024 ×3, Wangler 2018 group mean) cannot be
checked; none is testable today.
Item 2 (the metabolite minimum) is superseded by D29 the same day; item 1 stands.

### D29. Signal, not panel size: >= 3 changed metabolites in the network (2026-11-24, DM)
D26's ">= 20 named metabolites" replaces nothing principled: an earlier working rule dropped
panels under 15 (registry reasons since 2026-11-11), the null calibration's "viable" flag
uses 20 for a different purpose, and panel size did not predict a method's result
(input_fidelity, Spearman 0.12). What the floor stood for is whether a comparison gives the
methods anything to work from. New rule, outcome-blind (no causal gene, no method's rank):
a unit needs >= 3 significantly changed metabolites in the network, in either direction
(n_inc + n_dec from the null-calibration runs; significance as D22). Requiring >= 3 up
and >= 3 down was considered and rejected: it drops 43 of 89 units, including PKU (15 up,
0 down) and other one-sided substrate build-ups, and fits the walk's two-ended design but
not Reafect's.
1. Registry: the 21 rows D28 dropped only for the metabolite minimum are reactivated; then
   every active row with fewer than 3 changed metabolites is dropped, reason "D29: ...".
   Two rows the rule would have caught keep their real reason (Alaimo 2020, single
   subjects; ST004985, no gene-loss contrast). The nine Workbench studies dropped in
   November as "<15 metabolites (targeted panel)" were never processed; they are marked
   recoverable (run the DAA, keep if the rule holds).
2. Testable units: 82 -> 75 (48 primary, 27 non-primary, 52 clusters). Back in:
   ST000276_AN000441, ST003486_AN005724, ST003487_AN005725, ST003488_AN005726,
   ST003544_AN005821. Out: Miller abat, ST000276_AN000440, ST000458_AN000000,
   ST003033_AN004973/AN004974, ST003121_AN005115, ST003490_AN005729, MTBLS11858 (2 assays),
   MTBLS405 (noGly HILIC, noGly RP, withGly RP).
3. Sensitivity: `results/rule_sensitivity.md` (`tools/report/rule_sensitivity.py`) reports
   the main comparisons under metabolite floors 0-100 and under this rule. From 0 to 50 the
   conclusions do not change (walk vs Reafect overall not significant; Reafect ahead on
   inhibitors; the walk ahead of one-hop on gene loss).
4. Not changed: the null calibration's `viable` subset (n_sources >= 3, n_metabolites >= 20,
   `tools/null_calibration.py` MIN_METABOLITES) is a reporting subset about null reliability,
   not an inclusion rule; changing it needs a new null run.

### D30. Walk vs Reafect: agreement and complementarity, how it is measured (2026-11-28, DM)
The head-to-head says who ranks the causal gene higher, not whether the two methods agree or
find different genes. `tools/report/method_agreement.py` -> `results/method_agreement/` adds
that, from existing ranks only (`results/reafect_bench/units/`; nothing rerun). Choices:
1. One list: every analysis uses the shared list of 1,060 genes both methods can rank
   (`common_ranks.tsv.gz`, mid-ranks). An unscored gene, or every gene when a walk has no
   sources, sits at the tied tail rank and counts as a miss; no unit is dropped. The own-list
   to shared-list change is reported, not used.
2. Rank difference: delta = rank Reafect - rank walk (> 0: walk better). Wilcoxon signed-rank
   on non-zero deltas over the 75 units, repeated on per-cluster median deltas (52 clusters)
   because comparisons from one study are not independent.
3. Agreement: Spearman of the two causal-gene ranks; quadrants at top 10 and top 50.
4. Complementarity: hit = causal gene's mid-rank <= k, k = 1, 5, 10, 50. "Either" = union.
   Its gain over the better single method gets a 95% CI from 2,000 cluster bootstraps and is
   set against what an uninformative second ranking would add, (1 - recall) k / 1,060.
5. Shared high-ranking genes (beyond the causal gene): per unit, each method's top-k set
   (k = 10, 50), keeping a tie group whole if it starts at or above rank k and never counting
   the tied tail. Overlap = shared / smaller set; chance = two random sets of those sizes;
   p = hypergeometric. Walk up vs walk down is the reference pair. A unit where a walk ranks
   no gene is skipped for that pair; a walk that reaches very few genes (down: as few as 2)
   gives small sets, so its overlap is noisy.
6. Both orientations are always reported. "Best of up/down" takes the better walk rank after
   seeing the causal gene: an oracle, labelled NOT blind, an upper bound for the blind merge
   still to come, never a result.
Group colours: gene loss (primary) vs inhibitor / gain of function (non-primary), Okabe-Ito
green and reddish purple with circle / triangle markers, so they never reuse the walk-blue /
Reafect-orange method colours.
Amended 2026-11-30: current flow joins the top-gene overlap (all six pairs of Reafect, walk up,
walk down, flow) and a four-way chart (`four_way_overlap`) counts genes by which of the four
top-50 lists hold them, over the comparisons where every method ranks genes.

### D31. Profiling the genes each method picks (2026-11-30, DM)
`tools/report/selection_profile.py` -> `results/selection_profile/` asks what kind of genes
each method puts at the top, from existing ranks (network and metabolite roles rebuilt with the
repository code; nothing reranked). Choices:
1. Top 50 on the shared list (D30 tie rule). Per comparison and per pair Reafect vs one of ours,
   each gene is "Reafect only", "both", "ours only" or "neither" (the background).
2. Features: network (reactions per gene, summed metabolite degree of its reactions, contact
   with a top-1% hub metabolite, isoenzyme partners, mitochondrial reaction); function
   (majority Human-GEM subsystem; EC class from the SBML annotations, since the Reafect clone
   is gone); data (hops on the metabolite-reaction graph to the nearest changed and measured
   metabolite, reaction steps to the causal gene). Genes with no path count as missing.
   Metabolites per reaction was dropped: it is 2 for nearly every reaction in the pruned graph.
3. Statistics: average within comparison and category, median over comparisons; paired
   Wilcoxon "ours only" vs "Reafect only". Subsystem shares are pooled and descriptive, since
   genes repeat across comparisons.
4. Data source: per-comparison Reafect-ours overlap (D30) by collection, sample matrix,
   perturbation and number of changed metabolites. The test set has no B (published) units.
5. Recurrence: how often a method puts the same gene in its top 50 across comparisons; a gene
   in the top 50 of many unrelated comparisons reflects the method more than the data.

### D32. Walk up vs Reafect only: which genes each picks, and whether connectedness decides it (2026-11-30, DM)
Walk sources = increased is the walk that competes with Reafect (D30: 34-39 comparisons, p =
0.95; walk down loses 26-49), so `tools/report/walk_up_vs_reafect.py` ->
`results/walk_up_vs_reafect/` narrows D31 to that pair, with plain-language titles and the
gene names (`genes.xlsx`). Groups per comparison: walk only, both, Reafect only, not picked
(top 50, D30 tie rule). Distances are given in reactions (0 = the enzyme uses the metabolite).
Evidence that connectedness drives a pick: genes split into fifths by connectedness (reactions
the enzyme carries out; summed degree of its metabolites); the chance of being picked per fifth,
with 95% CIs from 500 cluster bootstraps, overall and separately for genes that do and do not use
a changed metabolite. Holding closeness to the data fixed this way stands in for a regression
(statsmodels is not installed) and reads more directly. A per-comparison Spearman of rank vs
connectedness, among the genes each method scored, backs it up.
Amended 2026-11-30: figures 1-7 describe every top-50 pick; figures 8-9 describe only the causal
gene, one row per comparison (all 75), by data source, sample, perturbation, number of changed
metabolites (thirds), the causal gene's reactions and metabolite busyness (thirds), whether its
enzyme uses a changed metabolite, whether Reafect can score it, and its pathway (Human-GEM
subsystem folded into six keyword groups). Shown: share with the causal gene in the top 10 / 50
and walk-higher vs Reafect-higher counts. Groups are small and overlap (inborn errors = body fluid
= inherited defect; 9 of 10 lipid comparisons are FASN inhibitors), so they show where to look,
not tests.

### D33. Walk with signed effect size: variants fixed before running (2026-11-30, DM)
Reafect leads at the top 10 (D30: 22 vs 12 comparisons on the shared list) and is fed a signed
z for every measured metabolite; the walk uses only significant metabolites (p < alpha, plus
|log2FC| >= 1 on inborn errors), weighted by |log2FC|, with every target absorbing fully.
`tools/signed_walk.py` -> `results/signed_walk/` tests whether giving the walk the same
information helps. Walk sources = increased; network, gene step and shared-list scoring
unchanged. z = sign(log2FC) * Phi^-1(1 - p/2), as Reafect's input (for inborn errors from the
BH-adjusted group p the pipeline already has). Variants, fixed here before any result:
- V0 current: sources = significant increases, weight |log2FC|; targets = significant
  decreases, full absorption (recomputed through the same path as the others).
- V1: as V0 but weight |z|.
- V2: sources = every measured metabolite with z > 0, weight z; targets = significant
  decreases, full absorption (no targets: measured non-sources absorb, as now).
- V3: sources = every z > 0, weight z; targets = every z < 0, partial absorption
  a = 1 - exp(-kappa |z|), kappa = ln 2 / 1.96 (a target at p = 0.05 absorbs half).
Reported for every variant: top-1/10/50 counts, wins vs V0 and vs Reafect per comparison and
per cluster. Rule: a variant counts as an improvement only if it beats V0 at the cluster level
(two-sided sign test on clusters whose median rank changes, p < 0.05). Because the variants are
judged on the test set, any improvement still needs confirming on comparisons not used here
before it becomes the default.
Result (2026-11-30): V0 recomputed matches the benchmark in 75 of 75 comparisons. Every variant
is worse than V0 at the cluster level: V1 8-22 clusters (p = 0.016), V2 10-37 (p = 1e-4), V3
13-37 (p = 0.001). Top 10: V0 12, V1 8, V2 9, V3 6 (Reafect 22). Reafect's top-10 lead is not
explained by the information it receives; the walk stays as it is (V0).

### D34. Consolidating the walk's gene step after scoring: variants fixed before running (2026-11-30, DM)
A gene takes its best reaction's score (scoring.gene_table), and Human-GEM writes one reaction per
acyl chain and compartment (CPT1A 104 reactions in 3 gene combinations, ACSL1 147 in 7, FASN 69
in 5), so many-reaction genes get many draws (D32). Separately, genes sharing reactions crowd the
top (7 NT5 genes in the walk's top 50). Reafect ranks KEGG ECs, one generic reaction per step
(median 1 per EC) and takes each EC's best (reaction, map) score. `tools/gene_consolidation.py`
-> `results/gene_consolidation/` changes only the step from reaction scores to the ranking; the
network and the walk (V0, D33) are unchanged. Variants:
- C0 current: gene = its best reaction's final score (ties: total current). Must reproduce V0.
- C1 reaction families: a gene's scored reactions are grouped by (the reaction's gene set, its
  Human-GEM subsystem); a family scores the mean final score of its scored members; the gene
  takes its best family.
- C2 merged genes: genes (on the shared list) whose best reaction is the same reaction become one
  ranked entry; the causal gene's rank is its entry's rank among entries.
- C3 both: C1 scores, then genes whose best family is the same family become one entry.
Unscored genes or entries rank just below the last scored one. C0 and C1 are compared with
Reafect's shared-list gene ranks (D30); C2 and C3 with Reafect's own EC ranks (one entry per EC,
1-based), the like-for-like level. Rule as D33: a variant improves on C0 only if it wins at the
cluster level (two-sided sign test on clusters whose median rank changes, p < 0.05); reported:
top 1/10/50, wins vs C0 and vs Reafect per comparison and per cluster, and the causal genes that
move most (FASN, the causal gene in 9 comparisons, has 69 reactions). Judged on the test set, so
an improvement needs confirming on new comparisons before it becomes the default.
Correction: Reafect's stored EC rank (`reafect_causal_ec_rank`) is 0-based; on its own EC list
the causal gene is at rank 1 in 6 comparisons, top 10 in 25, top 50 in 34.
Result (2026-11-30): C0 reproduces the benchmark gene ranks in all 75 comparisons. C1 does not
pass the rule (clusters 22-18 vs C0, p = 0.64; top 10 13 vs 12, top 50 23 vs 26, median rank 190
vs 140) and loses to Reafect at gene level (16-34 clusters): averaging a family dilutes a gene
whose signal sits in one reaction (ASS1 in citrullinaemia 3 -> 183). C2 and C3 beat C0 (42-0,
39-6 clusters), but that comparison is partly mechanical: an entry rank cannot be worse than
the gene rank, since merging only removes rivals. The rule's C0 comparison was therefore the
wrong test for C2/C3; the meaningful one, also fixed above, is against Reafect's EC ranks: C2
35-35 comparisons, 22-26 clusters (p = 0.67); top 1 4 vs 6, top 10 16 vs 25, top 50 33 vs 34,
median rank 72 vs 65. C3 is no better than C2. Unscored entries rank just below the last scored
one; C0/C1 keep the D30 tail mid-rank so that C0 reproduces the benchmark. Not adopted as the
default yet: it changes what a rank means (entries, not genes) and needs confirming on new data.
Correction (2026-11-30): the first run put the causal gene at entry rank 1 when the walk scored
no shared-list gene at all (ST003488_AN005726 TDO2, ST003365_AN005515 FASN), because "just below
the last entry" is rank 1 when there are none. Such comparisons now get the shared-list mid-rank,
as C0 does; the figures above are after the fix (before: top 1 6, top 10 18, clusters 23-25).

### D35. Negative evidence from the mirrored walk: variants fixed before running (2026-12-01, DM)
Reafect scores a reaction by adding evidence that fits a block (substrate up, product down) and
subtracting evidence against it (substrate down, product up); reversible reactions take |SR|
(Reafect.py process_patient). The walk (sources = increased) follows reaction directions but only
adds: contradicting data gives a reaction no current, never less than no data. The mirrored walk
(sources = decreased, targets = increased) carries current through a one-way reaction only for
the contradicting pattern, so subtracting it is a negative-evidence term built from runs we have.
`tools/net_evidence_walk.py` -> `results/net_evidence_walk/`. Inputs, network, gene step and
shared-list scoring as D33 V0. Per reaction, up = net forward traffic of the walk with sources =
increased, down = the same for the mirrored walk (same metabolites and weights, roles swapped).
- S0 current: the walk's final score (V0).
- S1 net traffic, up only: score = |up|. Control for S2: same quantity, no subtraction.
- S2 up minus down: one-way reaction |up| - |down|; reversible |up - down| (on a reversible
  reaction the two runs cross in opposite directions for the same pattern, so the difference adds
  them; the absolute value as Reafect, since its orientation is arbitrary).
- S3 current score with a veto: S0, but a one-way reaction with |down| > |up| is unscored.
Reactions scoring <= 0 are unscored (the tail, as for reactions without current). A comparison with
no increased or no decreased metabolites has no mirrored run; there S2 = S1 and S3 = S0.
Rule as D33: a variant improves on S0 only if it wins at the cluster level (two-sided sign test on
clusters whose median rank changes, p < 0.05); S2 vs S1 isolates the subtraction. Reported: top
1/10/50, wins vs S0 and Reafect per comparison and cluster, and both by perturbation and by whether
the causal enzyme uses a changed metabolite; a variant that wins overall but loses the walk's lead
on gene loss (D32) is reported as such. Judged on the test set, so not a default until confirmed
on new comparisons.
Result (2026-12-01): S0 reproduces the benchmark in 75 of 75; 69 comparisons have a mirrored run.
S1 and S2 do not pass the rule (22-20, 24-20 clusters vs S0; S2 vs S1 19-22): the subtraction itself
does not help. S3 passes (25-7 clusters, p = 0.002; 33-9 comparisons), but only below the top: top
1/10/50 unchanged (4/12/26), median rank 140 -> 133, and against Reafect 20-29 clusters (S0 21-29).
The veto removes a median of 1,174 scored one-way reactions per comparison. It does not close the
top-10 gap where the causal enzyme uses a changed metabolite (10 of 36 vs Reafect 20). One one-way
reaction carried traffic in opposite directions in the two runs (expected 0; not investigated).
Follow-up: S2 and S3 leave the causal gene unscored in the same 9 comparisons where S0 scores it,
including three propionate-pathway disorders S0 ranked well (cob 95, pa 162, mma 261). Set aside.

### D36. Dissipation: a walk that leaks with distance (2026-12-01, DM)
Reafect's z-scores decay per step (a, b, c, fitted on its 72 patients: Bongaerts 2022 section 3.1);
the walk has no decay, so a long route to a target carries as much as a short one. Here every walk
step survives with probability 1 - eps (walk.py `leak`: Q is scaled by 1 - eps; walkers that leak are
lost, and scores are conditioned on reaching a target, as for dead ends). A reaction step is two walk
steps, so eps is set by L, the number of reaction steps after which half the walkers remain:
eps = 1 - 0.5^(1 / 2L). Grid fixed here, not fitted: L = 1, 2, 4, 8, 16, and no leak (current).
A principled value (kinetic simulations, Joaquin) may replace the grid later; until then no single
L is chosen by looking at results. `tools/leak_walk.py` -> `results/leak_walk/`; walk sources =
increased, everything else as D33 V0.
Rule: each L is reported against no leak (cluster sign test). The honest estimate is leave-one-
cluster-out: for each cluster, the L (including no leak) with the lowest mean log2 cluster-median
rank on the other clusters is used for that cluster. Leaking improves the walk only if that
selected walk beats no leak at the cluster level (two-sided sign test, p < 0.05); a single L is
also reported as passing only at p < 0.01 (five values tested). Reported as D35: top 1/10/50, by
perturbation and by whether the causal enzyme uses a changed metabolite, and against Reafect.
Judged on the test set, so not a default until confirmed on new comparisons.
Result (2026-12-01): no leak reproduces the benchmark in 75 of 75. No L improves on no leak (clusters
15-27, 18-22, 18-22, 18-22, 20-18 for L = 1..16); the leave-one-cluster-out walk ties it (20-19,
p = 1). Top 10 stays 12-13 for every L (Reafect 22), also where the causal enzyme uses a changed
metabolite (10-12 of 36 vs Reafect 20). Route length is not what separates the walk from Reafect
near the data; the leak is kept as an option (default 0) for the simulation-derived value.

### D37. Local evidence and the walk side by side, neither above the other (2026-12-01, DM)
Where the causal enzyme uses a changed metabolite, the one-hop neighbour baseline already beats the
walk (median 19 vs 39; Reafect 6); where it does not, only the walk finds anything (D35/D36). A
strict tier (genes touching a hit first) would push the walk's own top genes below every touching
gene (median 121 per comparison), burying what the network adds, so it is not tested. Instead each
gene keeps its better evidence. `tools/fusion_walk.py` -> `results/fusion_walk/`, from the stored
shared-list ranks (results/reafect_bench/units/common_ranks.tsv.gz): walk = walk_up, local = the
one-hop neighbour (genes touching no hit have no local rank). Rules fixed here:
- F1 better rank: a gene is ordered by min(walk rank, local rank), ties by the other rank. A gene
  at walk rank r moves down by at most min(r, number of touching genes) places.
- F2 reciprocal rank fusion: 1/(60 + walk rank) + 1/(60 + local rank) (local term 0 without a
  local rank); 60 is the published default (Cormack et al. 2009), not fitted.
Rule as D33: a rule improves on the walk only if it wins at the cluster level (two-sided sign test,
p < 0.05). Reported: top 1/10/50, against the walk, the neighbour and Reafect, by perturbation and
by whether the causal enzyme uses a changed metabolite (the cost where it does not is the check that
the network's contribution is kept). A signed local score (substrate up / product down) may replace
the neighbour later as its own variant. Judged on the test set, so not a default until confirmed.
Result (2026-12-01): neither rule passes; both are worse than the walk at the cluster level (F1 13-35,
p = 0.002; F2 15-33, p = 0.013) although they place more causal genes in the top 10 (F1 16, F2 15,
walk 12, Reafect 22) and halve the median rank (F1 74, F2 91, walk 140). The split is clean: where
the causal enzyme uses a changed metabolite F1 is better in 18 and worse in 14 (median gain 157
places, median loss 8); where it does not, F1 is worse in 38 of 39, by a median 26 places (e.g.
OTC 25 -> 59), because touching genes now share the top. Big gains in few comparisons, small losses
in most: the sign test counts the losses.

### D38. One-hop that rewards a block pattern (2026-12-01, DM)
The D37 neighbour gives a local rank to every gene beside any hit (median 121 per comparison),
whatever the direction, so many compete with the walk's own picks. Here a reaction scores the block
pattern on its own metabolites, as Reafect's rule without its pathway spreading: substrate side
sum of x minus product side sum of x, with sides read in the direction the network allows (a
backward-only reaction swaps them); reversible reactions take the absolute value. A gene takes its
best reaction; genes scoring <= 0 have no local rank. Network, metabolite mapping and gene list as
the walk (three_rule network, shared list). `tools/signed_local.py` -> `results/signed_local/`.
- N1 hits only: x = +|log2FC| for a significant increase, -|log2FC| for a significant decrease
  (the walk's own inputs), 0 otherwise.
- N2 every measured metabolite: x = z = sign(log2FC) * Phi^-1(1 - p/2), as Reafect's input (D33).
Each is reported alone and fused with the walk by D37's F1 (better rank) and F2 (reciprocal rank
fusion, k = 60). Rule as D37: a fused ranking improves on the walk only if it wins at the cluster
level (two-sided sign test, p < 0.05); reported by perturbation and by whether the causal enzyme
uses a changed metabolite, with the number of genes given a local rank. Not a default until
confirmed on new comparisons.
Result (2026-12-01): genes given a local rank, median N1 82, N2 296. Alone, N1 matches Reafect where
the causal enzyme uses a changed metabolite (top 10 19 vs 20 of 36, top 50 27 vs 27, median 6.5 vs
6): Reafect's lead there is reproduced by the local block-pattern rule without pathway spreading.
Fused, N1 + walk by better rank: top 1 6, top 10 21, top 50 32 (walk 4/12/26, Reafect 3/22/34),
level with Reafect at the cluster level (22-27, p = 0.57). No fused ranking passes the rule against
the walk (clusters N1 F1 12-33, N1 F2 15-31, N2 F1 16-32, N2 F2 18-30): as in D37, where the causal
enzyme uses no changed metabolite the fused rank is a little worse in most comparisons (median 371
-> 391 for N1 F1), and the sign test counts those.

### D39. Two bins, each scored against its own null, merged by p (2026-12-02, DM)
D37/D38 merge local evidence and the walk by rank, which either buries one or gives two lists two
chances to be right. Here genes are split before any ranking, each bin is scored by its own method
and turned into a permutation p-value against that bin's own chance, and one list is ranked by p.
- Bins (shared list of 1,060 genes): bin 1 = genes with any reaction touching a measured
  metabolite (any reported value, significant or not); bin 2 = every other gene.
- Bin 1 statistic: D38 N2 block score on every measured metabolite (z), a gene's best reaction
  among those touching a measured metabolite. Bin 2 statistic: the gene's walk rank (sources =
  increased), the walk run on the whole network as the benchmark.
- Null: B = 500 permutations of the measured metabolites' labels (one permutation moves z, hit
  status, direction and |log2FC| together, so both bins see the same shuffle; the measured set
  and the bins stay fixed). p = (1 + permutations scoring at least as well) / (B + 1)
  (Phipson-Smyth). Seed fixed per comparison.
- Merged list: by p ascending; ties by rank within the bin divided by the bin's size.
Benchmark: top 10, 20, 50 of the merged list (one list, so the same number of guesses as every
other method), against the walk and Reafect with the D33 rule (two-sided cluster sign test,
p < 0.05). Also reported: where the causal genes fall by bin, and the share of merged top-10 slots
from each bin. Exploratory: judged on the test set, not a default until confirmed on new comparisons.
`tools/binned_calibrated.py` -> `results/binned_calibrated/`.
Result (2026-12-02): does not pass. Merged list top 1/10/20/50 = 3/11/14/21, median 208 (walk
4/12/14/26, 140; Reafect 3/22/28/34, 107); against the walk 22-29 clusters (p = 0.40), against
Reafect 17-34 (p = 0.024). The bins do share the top slots fairly (bin 2 gives a mean 63% of the
top 10, near its 61% share of genes), but the per-gene p-values are weak: about 4% of genes in
either bin reach p <= 0.05, about what chance gives, and the causal gene's median p is 0.13 in
bin 1 and 0.26 in bin 2. Ranking by p throws away what the raw scores knew: the block score puts
the causal gene in bin 1's top 10 in 19 of 48 comparisons, the merged list keeps 9 of them.

### D40. Walk on shortest routes only (2026-12-02, DM)
The walk spreads traffic over every route from the increased to the decreased metabolites, so
detours and hubs share the score with the direct corridor. Here a walker may only take a step that
brings it one step closer to the nearest target (distance counted on the walk's own directed
states, so reaction direction and the no-immediate-reversal rule still hold); at each state it
splits evenly over those steps. Everything else as the benchmark walk (sources = increased, weight
|log2FC|, full absorption, one-sided units absorb at the measured metabolites, three_rule network,
shared list). One variant, no parameter, so nothing is selected on the test set.
`metaboenrich/walk.py` (`shortest=True`), `tools/shortest_walk.py` -> `results/shortest_walk/`.
Rule as D33: improves on the walk only if it wins at the cluster level (two-sided sign test,
p < 0.05). Reported: top 1/10/20/50 and median, against the walk and Reafect, on all 75
comparisons and without Reafect's own 15 inborn-error groups, and by D39 bin of the causal gene.
Result (2026-12-02): does not pass; worse than the walk. Top 1/10/20/50 = 3/9/12/15, median 543
(walk 4/12/14/26, 140); against the walk 14-34 clusters (p = 0.006), without Reafect's own groups
12-21 (p = 0.16). Shortest routes put traffic on a median 43 genes per comparison (walk 882); the
causal gene gets none in 57 of 75 comparisons (walk 11). The causal reaction is rarely on the
most direct corridor between the increased and decreased metabolites, so the detours the walk
keeps carry real signal. The ordinary walk recomputed alongside matches the stored ranks in 75/75.

### D41. Walk with a step budget: a cap, or slack over the shortest route (2026-12-02, DM)
D40 relaxed. Only walkers absorbed at a target within a budget count; the walk is otherwise the
benchmark walk (all routes, even split, conditioned on success), computed exactly step by step.
A reaction is two walk steps. Grid fixed here:
- cap: within L reactions, L = 2, 4, 6, 8, 12 (one budget for every source);
- slack: within the source's shortest route plus s reactions, s = 1, 2, 4, 8 (D40 is roughly s = 0).
With no budget limit the code reproduces the walk (max difference 3e-11 on two units).
`metaboenrich/walk.py` (`horizon=("steps", L)` / `("slack", s)`), `tools/budget_walk.py` ->
`results/budget_walk/`. Rule as D36: each setting against the walk (cluster sign test; a single
setting passes only at p < 0.01, nine tested). The honest estimate is leave-one-cluster-out: per
held-out cluster, the setting among the nine and the unbudgeted walk with the lowest mean log2
cluster-median rank on the other clusters; that walk passes only if it beats the unbudgeted walk at
the cluster level (p < 0.05). Reported on all 75 and without Reafect's own 15 groups, and against
Reafect. Judged on the test set, so not a default until confirmed on new comparisons.
Result (2026-12-02): does not pass. Unbudgeted walk reproduces the stored ranks in 75/75. Tight
budgets lose (cap 2: clusters 13-34 vs the walk; slack 1: 15-32), as D40. The largest cap is best:
cap 12 top 1/10/20/50 = 3/15/17/30, median 113 (walk 4/12/14/26, 140; Reafect 3/22/28/34, 107),
clusters 28-17 vs the walk (p = 0.14; without Reafect's own groups 22-10, p = 0.050).
Leave-one-cluster-out picks cap 12 for all 52 clusters, so it equals cap 12 and does not pass
(p = 0.14); against Reafect 22-28 (p = 0.48). Slack is no better than a cap (slack 8: 27-19,
p = 0.30). Cutting only very long routes (over 12 reactions) may help a little; the grid stops
at 12, so a longer cap would be a new, separately fixed test.

### D42. Where the step cap stops helping (2026-12-02, DM)
D41's best cap was its largest, 12, and no cap is the plain walk, so performance must turn
somewhere above 12 if there is a peak. Caps fixed here: L = 2, 4, 6, 8, 10, 12, 14, 16, 20, 24,
32, 48 reactions, and no cap (2-12 rerun so one run holds the whole curve). Nothing else changes
from D41. `tools/budget_walk.py --caps ...` -> `results/budget_curve/`. Reported as a curve of
top 10, top 50, median rank and clusters better/worse than the uncapped walk against L, on all 75
and without Reafect's own groups. The tipping point is read from the curve, not tested; the honest
estimate is again leave-one-cluster-out over all twelve caps and no cap, passing only if it beats
the uncapped walk at the cluster level (p < 0.05). Judged on the test set.
Result (2026-12-02): there is a turn, but a broad plateau, not a sharp peak. Caps 2-6 lose badly
(median ~530); performance climbs to cap 10-12, stays level to about 20 (top 50 = 30 for caps
8-20; median 113-126; top 10 13-15), then drifts back to the uncapped walk by 48 (median 150, top
10 11, top 50 26; walk 140, 12, 26). Best single cap 12 (median 113, top 10 15, clusters 28-17 vs
the walk, p = 0.14); without Reafect's own groups also 12 (22-10, p = 0.050). Leave-one-cluster-out
picks 14 for 48 of 52 clusters (16 for 3, 12 for 1) and does not pass: 24-20, p = 0.65 (against
Reafect 21-30, p = 0.26). Routes longer than about 20 reactions add a little noise; trimming them
helps a little, not significantly on 52 clusters.

### D43. The walk on Reafect's own network (2026-12-03, DM)
Our level-1 score already ties Reafect where the causal gene touches a measured metabolite (top
10: 19 vs 20 of 48), so the open question is how much of the walk's performance is due to the
network. The walk is run on Reafect's network, built and divided as Reafect does; everything else
is as the benchmark walk. Only Reafect's exact network is tested (no joined or other variants).
1. Network: rebuilt with Reafect's own code from its clone (`reafect_bench.py reafect-download`,
   `reafect-update`: the notebook's module and pathway lists and custom reactions, the module-text
   clean-up, Reafect's duplicate-edge removal), KEGG downloaded 2026-12-03. Maps as
   `reafect-prepare` takes them (extended maps replace their originals; hsa01100 left out). The
   original run's map files are gone; closeness is checked against what survives of it
   (`units_input/reafect_network.json`: 1,716 compounds, 819 ECs; per comparison, the reactions
   and maps Reafect scored). Reafect is rerun on the rebuilt maps, so both methods in the
   head-to-head use the same network; the rerun's ranks are also compared with the stored ones.
2. Walk per map: each map is its own network, compound and reaction nodes, arcs as Reafect's
   edges (irreversible: substrate -> reaction -> product; reversible: both ways). Sources,
   targets, weights and ground are the benchmark walk's (sources = increased), translated to KEGG
   compounds through Human-GEM's metKEGGID; each map uses those it contains. A map with no source
   that reaches a target scores nothing.
3. Reaction score: per map, the walk's traffic times the summed weight of that map's sources whose
   walkers reach a target (so maps are comparable, as Reafect's SR is), and the bottleneck as now;
   final score = mean percentile of the two over all (map, reaction) rows pooled. Reaction -> EC
   -> gene as Reafect (its enzyme-reaction and enzyme-gene tables plus the notebook's additions);
   a gene takes its best reaction over all maps, as Reafect does.
4. Scored as D37-D42: shared list of 1,060 genes, 75 comparisons, best causal gene; genes not
   scored share the tail mid-rank. Walk on KEGG vs walk on Human-GEM vs Reafect (rerun): top
   1/10/20/50, median, cluster sign test (two-sided, p < 0.05); all 75, without Reafect's own 15,
   and by D39 bin. Reading: walk on KEGG near Reafect = the network explains the gap; near the
   walk on Human-GEM = the method does.
Result (2026-12-03): rebuilt maps match what survives of the original network (same 268 maps and
1,716 compounds; all 3,267 reaction-map pairs it scored are present). Reafect rerun on them:
rank correlation with its stored ranks >= 0.997 in every comparison, causal rank identical in 46
of 75 (at most 29 apart), top 10 22 both, median 107 -> 108 (the original work folder was since
deleted from Temp, so table-level comparison was not possible). Walk on the maps: top 1/10/20/50 =
0/10/13/21, median 530.5 (tail); walk on Human-GEM 4/12/14/26, 140; Reafect 3/22/28/33, 108.
Clusters vs walk on Human-GEM 21-28 (p = 0.39), vs Reafect 22-28 (p = 0.48). The divided maps
starve the walk: it needs a source and a target (or ground) inside one small map, so it runs in a
median of 5 maps and scores a median of 46 genes per comparison (Reafect 766, since one measured
compound near a reaction is enough). The causal gene is scored by the map walk in 25 comparisons,
by Reafect in 61. In those 25, the map walk is close to Reafect (top 10 10 vs 12, median 18 vs 12,
9-14) and ahead of the walk on Human-GEM there (6, median 39), but these are the comparisons where
source and target share a map, so not a fair sample. Reading: on Reafect's network, divided as
Reafect divides it, the walk does not reach Reafect; the network's division limits coverage, and
where the walk can run it comes close.

### D44. Block score and capped walk in one list: guided walk, boost, switch (2026-12-04, DM)
D37/D38 merge the block score and the walk by better rank, which gives each gene two chances, and the
D39 bins lose the raw scores. Three single-list rules, fixed before running, each with a 3-value grid;
block score = D38 N1, walk = D41 cap 12 (stored ranks), shared list of 1,060 genes:
- guided walk: a walker on a metabolite picks the next reaction direction with weight
  exp(beta * block score of that direction), clipped at +-10; beta = 0.5, 1, 2 (beta = 0 reproduces cap 12).
- boost: gene score = (1 - (cap-12 rank - 1) / n) * (1 + lambda * block score); lambda = 0.1, 0.3, 1.
- switch: block-scored genes first, then cap 12, when the comparison's largest block score has permutation
  p <= alpha (B = 500 shuffles over the measured metabolites); otherwise cap 12; alpha = 0.01, 0.05, 0.2.
Honest estimate per rule: leave-one-cluster-out choice of the grid value (as D41). Cluster sign test against
cap 12, the D38 better-rank merge, Reafect and each other. `tools/blend_walk.py` -> `results/blend_walk/`.
Judged on the test set, so not the default until confirmed on new comparisons.
Result (2026-12-04): boost is the best single list. Leave-one-cluster-out picks lambda = 0.3 for all 52
clusters (0.1 and 1 nearly the same): top 1/10/20/50 = 7/21/26/35, median 72 (cap 12 3/15/17/30, 113; better
rank 6/20/26/34, 69; Reafect 3/22/28/34, 107). Against the better-rank merge 31-8 clusters (p = 0.0003),
against Reafect 27-22 (p = 0.57), against cap 12 17-32 (p = 0.044). Where the causal gene has a block score
(32 comparisons) boost leads every method (top 10 21, median 6.5; Reafect 20, 6): a gene with walk traffic
and a block pattern rises above genes with only one (OGDH 101 -> 38). Where it has none (43), boost is worse
than cap 12 in 39, by a median 7 places (PRODH 19 -> 102, DHODH 3 -> 44): block genes overtake it. The guided
walk is a little worse than cap 12 at every beta (17-23 clusters at beta = 1, p = 0.43); the switch fires in
only 4 of 75 comparisons at alpha = 0.05 and is cap 12 elsewhere. Boost is in the package
(`metaboenrich/blend.py`, `python -m metaboenrich --mode boost`, opt-in) and archived with its network,
inputs, scripts and a self-check in `archive/2026-12-04_boost/` (`tools/archive_boost.py`).

### D45. Block-avoiding walk under boost; gain-of-function mirror built in (2026-12-05, DM)
A blocked enzyme should pass less flux, so the block score also steers the walk: at a metabolite a walker picks
the next reaction direction with weight exp(-beta * block score of that direction) (the D44 guided walk with the
sign reversed). Rules fixed before running, beta = 0.5, 1, 2, leave-one-cluster-out choice, walk cap 12,
sources = increased:
- avoid: genes ranked on the steered walk's traffic (`tools/avoid_walk.py` -> `results/avoid_walk/`). Picks
  beta = 0.5 in 52 of 52 clusters: top 10 14, median 110 (cap 12: 15, 113); better than cap 12 in 27 clusters,
  worse in 11 (p = 0.014).
- loss: reactions scored on the traffic they lose under steering. Fails (top 10 5, median 530): the walk counts
  only walkers that are absorbed, and those still pass the blocked reaction (PAH traffic rises 0.149 -> 0.209
  under steering in pku), so little traffic is lost.
- avoid + boost (lambda 0.3) (`tools/combo_walk.py` -> `results/combo_walk/`). Picks beta = 2 in 52 of 52:
  top 1/10/20/50 = 9/21/27/36, median 65 (boost 7/21/26/35, 72); against boost 19-15 clusters (p = 0.61),
  against Reafect 29-20 (p = 0.25).
Also tested (same file): sources = decreased, plain or steered with either block polarity, alone or with
either boost. All worse than sources = increased (best: top 10 12, median 244).
Decision: avoid + boost (beta 2, lambda 0.3) is the version under test, the `--mode boost` default
(`--avoid-beta 0` reproduces D44). Small gains; easier to motivate (a block passes less flux) than boost alone.
Gain of function: an overactive enzyme leaves the reverse footprint (product up, substrate down), which the
block score ignores on irreversible reactions and the sources = increased walk cannot cross. Every boost run
now also writes the mirror list, `gof_genes.tsv`: sources = decreased, block score with x negated, steering and
boost the same. Not evaluated: the test set has 3 gain-of-function studies (GK, DHODH, IDH1 R132H, a neomorph
whose 2-hydroxyglutarate reaction is not linked to IDH1 in Human-GEM). To be evaluated later, possibly on
Mouse-GEM data. Judged on the test set; not the default until confirmed on new comparisons.

## D46 — Block score: mean per side, not sum (2026-12-07)

The block score summed x over each side of a reaction, so a reaction with several products scored higher for
the count, not the change: 1 substrate 2-fold up, 2 products 2-fold down scored 3 where the same activity change
with one product scores 2. Apolipoprotein breakdown (17 amino-acid products) outscored arginase in the arginase
unit. Now each side is the mean x over its measured metabolites; an unmeasured metabolite is left out (not
counted as unchanged); a side with nothing measured counts 0. Same in the boost and in the steering
(`reaction_block`, `gene_block`, `steered_prep` take `measured`; the CLI passes every DAA metabolite on the network).
One-substrate, one-product reactions (95% after pruning) are unchanged. Test set (tools/side_mean.py, plus the
2 comparisons whose steering changed rerun): top 1/10/20/50 9/21/27/36, median 65, as before; no causal gene's
block score changes. Adopted on stoichiometry, not on performance.

Also tested, not adopted (tools/alpha_halfcredit.py, boost step only): splitting a metabolite's x over its
reactions (x / d^alpha) and half credit for reversible reactions (0.5 x |block|). Both lose top-10 hits (17-19
vs 21). A finer lambda grid (0.05-2) is flat (top 10 20-22); the gain is turning the boost on, not its size.
Steering strength (tools/beta_high.py, D46 score, walks rerun): beta 0/2/3/5/10 with boost 0.3 give top 1
7/9/10/10/9, top 10 21/21/19/19/20, median 72/65/60/66/84. Steering lifts top-1 hits for any beta >= 2; above 2
nothing improves; leave-one-study-out is unstable (picks 10 at lambda 0.3, 2 at lambda 0.1). beta = 2 kept as the
smallest value with the full effect; D45's "leave-one-study-out pick" overstated how well it is determined.

## Open

- Final score: mean of percentile ranks is a placeholder.
- Fold-change magnitude does not enter L x = b (`--pair-weight fc` exists).
- Directed current (protocol §2.3): no directed Laplacian; the absorbing walk
  (D17) is an experimental alternative. Whether to make it the default is open.
- Orientation (D20, D21): on the inborn-error benchmark the walk does better
  than current flow with sources = up and much worse with sources = down (the
  default); test it on data where a flux increase is expected.
- Single-person units in the blind predictions (D21): `predictions/published_v1`
  includes units from one subject (e.g. the Alaimo 2020 patients, rule
  "|z| >= 2 (one subject)"). The same objection applies. Not changed, as v1 is
  sealed (D14).
- Deoxynucleotides as cofactor families; RNA/DNA polymer nodes as carriers
  (likely source of HK1–3, PKM, RAD1/TREX1 recurring hits).
- Organic acidurias (MMA, PA, GA) rank poorly with current flow. The walk
  does better for MMA and PA under either orientation, not for GA (D21).
- Candidate cofactors not yet handled: glutathione, THF, acetyl-CoA,
  glutamate/AKG, carnitine.
