Quick start
===========

Run the bundled example
-----------------------

.. tab-set::

   .. tab-item:: Windows

      .. code-block:: bat

         .venv\Scripts\python -m metaboenrich --mode boost --daa examples/example_daa.csv --out results/example

   .. tab-item:: macOS / Linux

      .. code-block:: bash

         .venv/bin/python -m metaboenrich --mode boost --daa examples/example_daa.csv --out results/example

``--mode boost`` is the MetaboCatalyst workflow. A run takes about 15 seconds. The console prints the
top reactions and genes, and the full ranking is in ``results/example/genes.tsv``, best candidate
first.

.. warning::

   ``examples/example_daa.csv`` is **synthetic**: a made-up pattern for testing the installation.
   Don't interpret its results.

Run your own comparison
-----------------------

.. tab-set::

   .. tab-item:: Windows

      .. code-block:: bat

         .venv\Scripts\python -m metaboenrich --mode boost --daa my_comparison.csv --out results/my_comparison ^
             --id-col HMDB KEGG Name --fc-col log2FC --p-col padj

   .. tab-item:: macOS / Linux

      .. code-block:: bash

         .venv/bin/python -m metaboenrich --mode boost --daa my_comparison.csv --out results/my_comparison \
             --id-col HMDB KEGG Name --fc-col log2FC --p-col padj

The options name the columns of your table. :doc:`../user_guide/input_daa_table` explains what the
table needs, and :doc:`../user_guide/outputs` what comes out.
