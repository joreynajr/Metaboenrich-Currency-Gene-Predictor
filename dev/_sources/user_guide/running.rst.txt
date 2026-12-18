Running an analysis
===================

The command
-----------

.. code-block:: bash

   python -m metaboenrich --mode boost --daa <table> --out <folder> [options]

``--mode boost`` is the MetaboCatalyst workflow and the one to use unless you have a reason not to.
Everything is written to the ``--out`` folder; see :doc:`outputs`.

Main settings
-------------

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - Option
     - Default
     - Effect
   * - ``--walk-cap``
     - 12
     - Walks longer than this many reactions are not counted.
   * - ``--avoid-beta``
     - 2
     - How strongly walkers avoid reactions that look blocked (β). 0 turns the steering off.
   * - ``--boost-lambda``
     - 0.3
     - How much the Enzyme Function Score lifts a gene's walk position (λ).
   * - ``--pathway-top``
     - 100
     - Number of top reactions tested for pathway over-representation in ``pathways.tsv``.
   * - ``--cytoscape-min-current``
     - 0.1
     - Share of traffic an edge needs to be kept in ``current_subnetwork.graphml``.

The defaults are the settings MetaboCatalyst was developed with. Change them only to explore how
stable a result is. :doc:`how_it_works` explains what each one does.

All options
-----------

``python -m metaboenrich --help`` lists every option. The same list, with defaults, is in the
:doc:`../developer_guide/cli`.

Reproducibility
---------------

Every run writes ``summary.json``: the version, every setting, the counts and a fingerprint of the
network used. Keep it with the results.
