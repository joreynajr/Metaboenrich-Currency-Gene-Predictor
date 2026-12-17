Roadmap
=======

Planned work, roughly in order. Plans change; the :doc:`releases` page records what shipped.

Next
----

**Rename the package to** ``metabocatalyst``
   The command becomes ``python -m metabocatalyst``. The old ``metaboenrich`` name will keep working
   for at least one minor version, with a deprecation warning.

**Confirm the settings on new comparisons**
   β and λ were chosen on the evaluation data (see :doc:`user_guide/limitations`). New, independent
   comparisons will show whether they hold.

**Evaluate the gain-of-function mirror**
   ``gof_genes.tsv`` is written by every boost run but has not been tested.

Later
-----

**A significance test per run**
   A p-value for the top-ranked genes of an individual comparison, not only a rank.

**Gene–reaction rules**
   Use the and/or logic of protein complexes and isozymes instead of each gene's best reaction.

**Simulated test data**
   Known enzyme defects simulated on the network, to test MetaboCatalyst on diseases with no
   published metabolomics data.

Completed
---------

See :doc:`releases`.
