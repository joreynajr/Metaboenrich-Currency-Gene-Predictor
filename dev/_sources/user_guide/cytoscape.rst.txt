Viewing results in Cytoscape
============================

Each run writes two GraphML files to ``<out>/cytoscape/``:

``current_subnetwork.graphml``
   Every edge carrying at least 10% of the traffic (walkers or current) for at least one pair, plus
   all significant metabolites. Usually at most a few hundred nodes: the routes the analysis is
   using. Change the cutoff with ``--cytoscape-min-current``.

``full_network.graphml``
   The whole network with the same attributes, for finding a node's neighbourhood.

Open a network
--------------

1. In `Cytoscape <https://cytoscape.org/>`_, choose **File → Import → Network from File…** and pick
   the ``.graphml`` file.
2. Apply a layout, e.g. **Layout → Prefuse Force Directed**.

Edges point substrate → reaction → product. Check the ``reversible`` attribute before reading
direction into them.

Suggested style
---------------

In the **Style** panel:

.. list-table::
   :header-rows: 1

   * - Visual property
     - Column
     - Mapping
   * - Node fill colour
     - ``role``
     - discrete: source, target, reaction, intermediate
   * - Node shape
     - ``type``
     - metabolite = ellipse, reaction = rectangle
   * - Node size
     - ``final_score``
     - continuous, e.g. 20 → 80
   * - Node label
     - ``label`` (metabolites) or ``genes`` (reactions)
     - passthrough
   * - Edge width
     - ``max_current``
     - continuous, e.g. 1 → 8
