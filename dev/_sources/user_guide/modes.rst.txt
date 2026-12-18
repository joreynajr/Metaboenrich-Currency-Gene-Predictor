Other modes: current flow and the plain walk
============================================

The earlier methods are still available. They run on the role-based network (see :doc:`network`),
not the 3-rule network used by ``--mode boost``.

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - Option
     - Effect
   * - *(no* ``--mode`` *)*
     - **Current flow**: Kirchhoff–Ohm current between every significant pair. Reactions are ranked
       by how much current they carry (*conductivity*) and how much they constrain it
       (*bottleneck*).
   * - ``--mode directed``
     - Current flow, keeping only pairs joined by a directed path.
   * - ``--mode walk``
     - The absorbing walk without the EFS steering or combination.
   * - ``--sources increased`` / ``decreased``
     - Which significant metabolites are the starting side. ``--mode boost`` uses increased; the
       other modes default to decreased. Current flow gives the same result either way.
   * - ``--walk-kappa K``
     - Walk: decreased metabolites absorb with probability 1 − exp(−K·\|log2FC\|) instead of always.
   * - ``--pair-weight fc``
     - Current flow: weight each pair by (\|log2FC\ :sub:`s`\| + \|log2FC\ :sub:`t`\|) / 2.
   * - ``--scoring loo``
     - Current flow: rank on leave-one-out scores (the lowest value after leaving out any one
       significant metabolite), which stops one metabolite with a single route from dominating.
   * - ``--currency MAM01261 ...``
     - Remove extra metabolites from every reaction.
   * - ``--currency-mode remove``
     - Remove every currency metabolite everywhere.
   * - ``--reaction-edits FILE`` / ``none``
     - Use a different reaction-edits table, or none.

Score columns in these modes
----------------------------

In these modes, the score columns in ``genes.tsv`` and ``reactions.tsv`` are:

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - Column
     - Meaning
   * - ``conductivity``
     - Mean throughput over all pairs (throughput = the fraction of one pair's current, or walkers,
       passing through).
   * - ``bottleneck``
     - Largest throughput for any single pair (1 = the only route between some pair).
   * - ``conductivity_loo``, ``bottleneck_loo``
     - The same after leaving out the worst-case single metabolite.
   * - ``final_score``
     - Mean percentile rank of the two ranking columns.
   * - ``accumulated_current``
     - Summed throughput over pairs.
