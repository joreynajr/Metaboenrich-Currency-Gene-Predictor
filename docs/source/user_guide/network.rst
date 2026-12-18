The network
===========

MetaboCatalyst analyses a DAA on a network built from
`Human-GEM v2.0.1 <https://github.com/SysBioChalmers/Human-GEM>`_, with compartments merged.
Which network a run uses depends on the mode.

The 3-rule network (``--mode boost``)
-------------------------------------

3,808 metabolites, 6,066 reactions and 12,688 edges. Currency metabolites (water, ATP, NAD(H) and
similar) are removed by three carbon-based rules, so that routes follow carbon through real
pathways. It is built at run time from Human-GEM and the atom mappings in ``data/`` (RDKit needed).

``summary.json`` records the edge count and an edge hash, so a run can be matched to its network.

To save this network as tables and GraphML:

.. code-block:: bash

   python -m metaboenrich.export_network --network three-rule --out network_three_rule

This writes ``nodes.tsv``, ``edges.tsv``, ``network.graphml`` and ``network_info.json``. A reaction
split into carbon links has one node per link (``R_MAR03827#1``, ``#2``); the ``human_gem_reaction``
column names the reaction behind it. ``edges_sha256`` in ``network_info.json`` equals
``network_edges_sha256`` in the ``summary.json`` of a boost run on the same network.

The role-based network (other modes)
------------------------------------

Locked in ``network/``. Human-GEM with:

- inorganic currency (H⁺, H₂O, Pi, CO₂ and others) removed;
- cofactors (ATP/ADP, NAD(P)H, CoA and others) removed only where they act as exchangers;
- the model corrections in ``metaboenrich/reaction_edits.tsv`` (see
  :doc:`../developer_guide/data_files`).

``tests/test_network_snapshot.py`` fails if the rebuilt network no longer matches ``network/``.
Regenerate it with ``python -m metaboenrich.export_network --out network``.
