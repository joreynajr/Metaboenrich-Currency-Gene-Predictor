Releases
========

User-facing changes in each version. Changes to the network or the default scoring change
rankings, and are marked **ranking change**.

0.2.0 (in development)
----------------------

- **The MetaboCatalyst workflow,** ``--mode boost``: the Enzyme Function Score combined with a
  steered absorbing walk on the 3-rule network. See :doc:`user_guide/how_it_works`.
  **Ranking change** when you use it; the other modes are unchanged unless noted below.
- **3-rule network** for ``--mode boost``: currency metabolites removed by carbon-based rules, built
  at run time from the atom mappings in ``data/`` (RDKit is now a requirement).
- **Gain-of-function mirror** (``gof_genes.tsv``, ``gof_reactions.tsv``), not yet evaluated.
- **Absorbing walk**, ``--mode walk``, with optional partial absorption (``--walk-kappa``).
- **Sources default to decreased** in the non-boost modes (``--sources``). **Ranking change** for
  ``--mode walk``; current flow is unaffected.
- **Default scoring is raw** conductivity and bottleneck (``--scoring raw``); leave-one-out is
  ``--scoring loo`` and always written to ``reactions.tsv``. **Ranking change** for current flow.
- **One-sided comparisons**: when nothing goes down (or up), the measured unchanged metabolites take
  the missing side's place (``--one-sided auto``).
- **New outputs**: ``pathways.tsv`` (Human-GEM subsystem over-representation) and
  ``transporters.tsv``.
- **Better name mapping**: ``--id-translation`` synonym tables and an unambiguous loose-name match;
  each match is labelled in ``daa_mapping.tsv``. Some inputs now map more metabolites.
- **Provenance**: ``summary.json`` records the version, settings and the network's fingerprint.

0.1.1 (2026-09-28)
------------------

- Cofactor partner forms are paired one-to-one, closest formulas first. 10 nucleotide-salvage
  reactions are restored (ADK, CTPS1/2, UCK1/2, GMPR, NUDT2). **Ranking change** (network).

0.1.0 (2026-09-28)
------------------

First version.

- Kirchhoff–Ohm current flow on Human-GEM v2.0.1 with compartments merged.
- Role-based currency handling and model corrections (``reaction_edits.tsv``).
- Directed mode, leave-one-out scoring, Cytoscape GraphML output.
- Locked network snapshot with a test.

The detailed changelog is in ``CHANGELOG.md`` in the repository.
