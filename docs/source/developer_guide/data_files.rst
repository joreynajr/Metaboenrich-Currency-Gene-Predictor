Data files
==========

``data/`` (included in the repository)
--------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - File
     - Contents
   * - ``Human-GEM.xml``
     - Human-GEM v2.0.1 (SBML). Downloaded and hash-checked if missing.
   * - ``Human-GEM.yml``
     - The same release's subsystem (pathway) assignments, used for ``pathways.tsv``.
   * - ``Human-GEM_metabolites.tsv``
     - Human-GEM's metabolite annotation table, including structures (SMILES, InChI) read by
       RDKit when the 3-rule network is built.
   * - ``atom_pairs*.json``, ``kegg_rclass_pairs.json``
     - Precomputed atom mappings behind the 3-rule network. Regenerate with
       ``python -m metaboenrich.atoms`` (needs ``requirements-atoms.txt``).

``network/``: the locked role-based network
-------------------------------------------

``nodes.tsv``, ``edges.tsv``, ``currency_edges.tsv``, ``network.graphml`` and
``network_info.json`` (counts and the edge-list fingerprint). Checked by
``tests/test_network_snapshot.py``; see :doc:`../contributor_guide/testing`.

``metaboenrich/reaction_edits.tsv``: model corrections
------------------------------------------------------

Metabolites removed from specific reactions where Human-GEM's stoichiometry would create a false
route. One row per removal:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Column
     - Meaning
   * - ``reaction_id``
     - Human-GEM reaction, e.g. ``R_MAR07133``
   * - ``met_id``
     - Metabolite to remove from it, e.g. ``MAM02814``
   * - ``met_name``
     - Its name, for readers
   * - ``reason``
     - Why it is removed

Use another table with ``--reaction-edits FILE``, or none with ``--reaction-edits none``.

Currency lists
--------------

The role-based network's currency rules are defined in :mod:`metaboenrich.network`
(``INORGANIC_CURRENCY``, ``CARRIER_CURRENCY``, ``POOL_METABOLITES``, ``COFACTOR_FAMILIES``).
Add metabolites for one run with ``--currency MAM01261 ...``, or switch the curated lists off with
``--no-default-currency``.
