Running from Python
===================

The simplest way to run an analysis from Python is to call the command-line entry point with a
list of arguments. It writes the same files as the command line:

.. code-block:: python

   from metaboenrich.__main__ import main

   main(["--mode", "boost",
         "--daa", "examples/example_daa.csv",
         "--out", "results/example"])

Then read the results with pandas:

.. code-block:: python

   import pandas as pd

   genes = pd.read_csv("results/example/genes.tsv", sep="\t")
   genes.head(10)[["symbol", "boost_rank", "block_score", "walk_rank"]]

Run from the repository root: the default paths (``data/Human-GEM.xml``, ``data/Human-GEM.yml``)
are relative to it.

The building blocks — loading a model, mapping a DAA, building the network and running the walk or
current flow — are documented in the :doc:`api/index`. They are internal interfaces and may change
between minor versions; :doc:`../releases` notes when they do.
