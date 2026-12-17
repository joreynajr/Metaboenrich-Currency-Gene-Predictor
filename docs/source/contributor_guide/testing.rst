Testing
=======

Run the whole suite from the repository root:

.. code-block:: bash

   python -m unittest discover -s tests -t . -v

It takes about a minute and checks the solver, the walk, the scores, the currency rules and the
network snapshot.

The network snapshot
--------------------

``tests/test_network_snapshot.py`` fails if the rebuilt role-based network no longer matches the
locked copy in ``network/``. After an **intentional** change to the network, regenerate it and
commit the result with the change:

.. code-block:: bash

   python -m metaboenrich.export_network --out network

Say in the pull request and in ``CHANGELOG.md`` that the network changed: it changes rankings.
