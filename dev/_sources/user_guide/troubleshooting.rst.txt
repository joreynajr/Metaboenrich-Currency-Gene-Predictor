Troubleshooting
===============

``python`` opens the Microsoft Store (Windows)
   Use ``py`` instead of ``python`` to create the virtual environment, then always run the
   environment's own interpreter (``.venv\Scripts\python``).

``ModuleNotFoundError: No module named 'rdkit'``
   The dependencies aren't installed in the interpreter you are running. Reinstall with
   ``.venv\Scripts\python -m pip install -r requirements.txt`` (or ``.venv/bin/python`` on macOS /
   Linux) and run MetaboCatalyst with the same interpreter.

Many rows in ``daa_unmapped.tsv``
   Give more identifier columns, most specific first (``--id-col HMDB KEGG Name``). For names
   Human-GEM doesn't know, add a synonym table with ``--id-translation``. Drugs, food compounds and
   many lipids have no reactions in Human-GEM and will stay unmapped.

No significant metabolites, or very few
   Check that ``--p-col`` and ``--alpha`` are what you intend, and that ``--fc-col`` holds a log2
   fold change (add ``--fc-linear`` for a plain fold change). ``summary.json`` records how many
   metabolites were called increased and decreased.

Everything is "increased" (or "decreased")
   MetaboCatalyst handles one-sided comparisons automatically (``--one-sided auto``): the measured
   unchanged metabolites take the missing side's place.

The causal gene I expect is missing from ``genes.tsv``
   Its reactions may have been dropped from the network (see :doc:`limitations`), or none of its
   metabolites were measured or reachable.

``data/Human-GEM.xml`` is missing
   The first run downloads the pinned Human-GEM release and checks its SHA-256. If you are offline,
   restore ``data/`` from the repository.

Still stuck?
   Open an issue on the `GitHub repository`_ with your command line and ``summary.json``.
