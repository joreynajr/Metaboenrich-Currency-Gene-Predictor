Development setup
=================

Follow :doc:`../get_started/installation`, then create a branch for your change:

.. code-block:: bash

   git switch -c my-change origin/main

Changes reach ``main`` through a pull request on GitHub.

Repository layout
-----------------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Path
     - Contents
   * - ``metaboenrich/__main__.py``
     - Command-line entry point
   * - ``metaboenrich/blend.py``
     - EFS, steering and the combination (``--mode boost``)
   * - ``metaboenrich/walk.py``
     - Absorbing walk
   * - ``metaboenrich/flow.py``
     - Current flow and leave-one-out scores
   * - ``metaboenrich/scoring.py``
     - Node, reaction, gene, pathway and transporter tables
   * - ``metaboenrich/structure.py``, ``metaboenrich/atoms.py``
     - 3-rule network and atom mappings
   * - ``metaboenrich/network.py``
     - Graph construction, role-based currency rules, reaction edits
   * - ``metaboenrich/daa.py``
     - DAA loading and identifier mapping
   * - ``metaboenrich/gem.py``
     - SBML parser and pinned Human-GEM download
   * - ``metaboenrich/cytoscape.py``
     - GraphML writer
   * - ``metaboenrich/export_network.py``
     - Writes ``network/``
   * - ``tests/``
     - Checks of the solver, walk, scores, currency rules and network snapshot
   * - ``docs/source/``
     - This documentation (see :doc:`writing_docs`)
