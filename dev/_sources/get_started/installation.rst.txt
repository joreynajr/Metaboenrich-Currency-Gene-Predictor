Installation
============

Requirements
------------

- Python 3.9 or later
- git

Install
-------

Clone the repository and install the dependencies in a virtual environment:

.. tab-set::

   .. tab-item:: Windows

      .. code-block:: bat

         git clone https://github.com/joreynajr/Metaboenrich-Currency-Gene-Predictor.git
         cd Metaboenrich-Currency-Gene-Predictor
         python -m venv .venv
         .venv\Scripts\python -m pip install -r requirements.txt

      Use ``py`` instead of ``python`` if ``python`` opens the Microsoft Store.

   .. tab-item:: macOS / Linux

      .. code-block:: bash

         git clone https://github.com/joreynajr/Metaboenrich-Currency-Gene-Predictor.git
         cd Metaboenrich-Currency-Gene-Predictor
         python -m venv .venv
         .venv/bin/python -m pip install -r requirements.txt

``requirements.txt`` installs numpy, scipy, pandas and RDKit. RDKit reads the chemical structures
used to build MetaboCatalyst's network.

What is included
----------------

The Human-GEM v2.0.1 model, its pathway file and the precomputed atom mappings are included in
``data/``, so nothing is downloaded. If ``data/Human-GEM.xml`` is missing, the first run fetches the
pinned release and checks it against a stored SHA-256, so every machine uses the same model.

.. note::

   ``requirements-atoms.txt`` is only needed to recompute the atom mappings
   (``python -m metaboenrich.atoms``), which most users never do. It pulls in PyTorch and several
   hundred MB.

Check the installation
----------------------

Run the test suite (about a minute):

.. tab-set::

   .. tab-item:: Windows

      .. code-block:: bat

         .venv\Scripts\python -m unittest discover -s tests -t .

   .. tab-item:: macOS / Linux

      .. code-block:: bash

         .venv/bin/python -m unittest discover -s tests -t .

Next: :doc:`quickstart`.
