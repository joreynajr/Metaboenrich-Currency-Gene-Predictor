Versioning and upgrading
========================

Version numbers
---------------

MetaboCatalyst uses ``MAJOR.MINOR.PATCH`` version numbers. Releases are git tags (``v0.2.0``) and
are listed in :doc:`../releases`. The version you are running is printed in ``summary.json`` and
available as ``metaboenrich.__version__``.

A change of the network or of the default scoring can change rankings, so it gets at least a new
minor version, and the release notes say so.

Upgrading
---------

.. code-block:: bash

   git pull
   python -m pip install -r requirements.txt

Then rerun the test suite (see :doc:`../get_started/installation`).

Reproducing an older run
------------------------

Check out the tag of the version recorded in the run's ``summary.json`` and rerun with the same
settings:

.. code-block:: bash

   git checkout v0.1.1

``summary.json`` also records the network's edge fingerprint, so you can confirm the network is
the same one.

Documentation versions
----------------------

The version menu at the bottom left of every page switches between the documentation for each
release (``stable`` is the newest) and ``dev``, built from the ``main`` branch.
