Input: the DAA table
====================

The input is a CSV or TSV file with **one row per measured metabolite**. Include every measured
metabolite, not only the significant ones: the unchanged ones are evidence too.

Columns
-------

Column names are set on the command line:

.. list-table::
   :header-rows: 1
   :widths: 18 14 68

   * - Option
     - Default
     - Contents
   * - ``--id-col``
     - ``metabolite``
     - One or more identifier columns, tried in order for each row, e.g. ``--id-col HMDB KEGG Name``.
       Accepts Human-GEM ids (``MAM01306``, ``MAM01306m``), HMDB (``HMDB0000208`` or ``HMDB00208``),
       KEGG (``C00026``), ChEBI (``CHEBI:30915``) or Human-GEM names (case-insensitive).
   * - ``--fc-col``
     - ``log2FC``
     - log2 fold change, case vs control. Add ``--fc-linear`` if the column is a plain fold change.
   * - ``--p-col``
     - ``padj``
     - p-value, compared with ``--alpha``.
   * - ``--alpha``
     - ``0.05``
     - Significance cutoff.
   * - ``--min-log2fc``
     - ``0``
     - Significant metabolites must also have \|log2FC\| ≥ this, e.g. ``0.585`` for 1.5-fold.
   * - ``--id-translation``
     - none
     - Optional synonym table (columns ``KEGG``, ``HMDB``, ``NAME1`` … ``NAMEn``) for metabolites
       given by a name Human-GEM doesn't recognise.

Increased and decreased
-----------------------

A metabolite with p < alpha and log2FC > 0 is **increased**; one with log2FC < 0 is
**decreased**. In ``--mode boost`` the walkers start at the increased metabolites and are absorbed
at the decreased ones.

If a comparison has only increased metabolites, or only decreased ones, the measured unchanged
metabolites take the missing side's place (``--one-sided auto``, the default).

Check what mapped
-----------------

After a run, open ``daa_unmapped.tsv``. It lists the rows that could not be matched to a Human-GEM
metabolite. Drugs, food compounds and many lipids have no reactions in the model, so some unmapped
rows are expected. ``daa_mapping.tsv`` shows how every other row was matched.

.. tip::

   About half of Human-GEM's metabolites have an HMDB id. Giving several identifier columns
   (``--id-col HMDB KEGG Name``) maps noticeably more rows than one.

MetaboAnalyst files
-------------------

MetaboAnalyst ``statistic_analysis.csv`` files hold several comparisons. Pick one with ``--fc-col``
and ``--p-col``:

.. code-block:: bash

   python -m metaboenrich --mode boost --daa statistic_analysis.csv --out results/A_vs_B \
       --id-col HMDB KEGG Name \
       --fc-col "Log2_Fold_Change(GroupA vs GroupB)" \
       --p-col "Tukey_HSD_P_Value(GroupA vs GroupB)"

.. important::

   In those files ``Fold_Change(A vs B)`` is B / A, so "increased" means higher in **B**. For
   multi-group designs use the Tukey HSD p-values; the t-test p-values are not corrected for
   multiple comparisons.
