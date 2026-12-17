How MetaboCatalyst ranks genes
==============================

A run with ``--mode boost`` goes through four steps.

1. Network
----------

Human-GEM, with currency metabolites (water, ATP, NAD(H) and similar) removed by three carbon-based
rules, so that routes follow carbon through real pathways. Compartments are merged, because a DAA
measures total abundance. See :doc:`network`.

2. Enzyme Function Score (EFS)
------------------------------

Every measured metabolite gets a value *x*:

- +\|log2FC\| if significantly increased,
- −\|log2FC\| if significantly decreased,
- 0 if measured but unchanged.

Unmeasured metabolites are left out. A reaction's EFS is the mean *x* of its measured substrates
minus the mean *x* of its measured products, so it is high when the substrates rose and the
products fell. For reversible reactions the absolute value is used. A gene takes its best
reaction's EFS.

3. Steered walk
---------------

Walkers start at the increased metabolites, in proportion to \|log2FC\|, and follow reaction
directions until a decreased metabolite absorbs them. Walks longer than 12 reactions
(``--walk-cap``) and walks that hit a dead end are not counted.

At each step a walker chooses among the available reactions with weight e\ :sup:`−β × EFS`,
β = 2 (``--avoid-beta``), so reactions that look blocked are passed less often. A gene's walk rank
comes from the walker traffic through its reactions.

4. Combine
----------

.. math::

   \text{score} = \text{position} \times (1 + \lambda \times \text{EFS}), \qquad \lambda = 0.3

where *position* is the walk rank on a 0–1 scale (``--boost-lambda`` sets λ). Near the top of the
walk, where positions are close, the EFS decides the order; further down, the walk dominates.

Gain of function
----------------

Every boost run also writes a mirror analysis, ``gof_genes.tsv``, with the pattern reversed (a
product piling up and a substrate running low, as with an overactive enzyme). It has not yet been
evaluated; see :doc:`limitations`.
