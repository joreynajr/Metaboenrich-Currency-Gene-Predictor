Outputs
=======

Everything is written to the ``--out`` folder.

``genes.tsv``: the ranking
--------------------------

One row per gene, best candidate first.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Column
     - Meaning
   * - ``ensembl_id``, ``symbol``
     - The gene.
   * - ``boost_rank``
     - **The MetaboCatalyst rank** (1 = most likely defective).
   * - ``boost_score``
     - The score behind it: ``position × (1 + 0.3 × block_score)``.
   * - ``walk_rank``
     - The gene's rank by walker traffic alone.
   * - ``position``
     - The walk rank on a 0–1 scale: ``1 − (walk_rank − 1) / number of genes``.
   * - ``block_score``
     - The gene's **Enzyme Function Score** (EFS); the code still uses the earlier name "block
       score". 0 = no evidence.
   * - ``walk_traffic``
     - Whether any counted walker passed through the gene's reactions.
   * - ``best_reaction``, ``best_score``
     - The gene's highest-scoring reaction and its walk score.
   * - ``n_reactions``
     - How many of the gene's reactions are in the network.

Other files
-----------

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - File
     - Contents
   * - ``reactions.tsv``
     - Every reaction with walker traffic, with its scores and genes.
   * - ``gof_genes.tsv``, ``gof_reactions.tsv``
     - The **gain-of-function** mirror: the same analysis with the pattern reversed. Not yet
       evaluated.
   * - ``pathways.tsv``
     - Human-GEM subsystems over-represented among the top 100 reactions (``--pathway-top``), with
       hypergeometric p and q.
   * - ``transporters.tsv``
     - Transport proteins, scored by the metabolites they carry; kept out of the enzyme ranking.
   * - ``source_target_metabolites.tsv``, ``intermediate_metabolites.tsv``
     - Scores for the significant metabolites, and for the unmeasured or unchanged metabolites the
       walkers pass through.
   * - ``daa_mapping.tsv``, ``daa_unmapped.tsv``
     - How each input row mapped onto the model, and the rows that didn't.
   * - ``excluded_pairs.tsv``
     - Increased–decreased pairs no walker connects.
   * - ``cytoscape/``
     - Network files for Cytoscape; see :doc:`cytoscape`.
   * - ``summary.json``
     - Every setting and count for the run, for the record.
   * - ``currency_metabolites.tsv``
     - The currency-metabolite rules of the role-based network. In ``--mode boost`` these describe
       the role-based rules, not the network used (see :doc:`network`).

The score columns of the other modes are listed in :doc:`modes`.
