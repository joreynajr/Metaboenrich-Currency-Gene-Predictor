Writing documentation
=====================

The documentation is built with `Sphinx <https://www.sphinx-doc.org/>`_ from reStructuredText
files in ``docs/source/``, and published on GitHub Pages.

Build it locally
----------------

.. code-block:: bash

   python -m pip install -r docs/requirements.txt
   sphinx-build -W --keep-going -b html docs/source docs/_build/html

Open ``docs/_build/html/index.html`` in a browser. ``-W`` turns warnings into errors, as in CI, so a
broken reference fails the build instead of shipping. (On macOS / Linux, ``make -C docs html`` does
the same.)

The version menu and banner only appear on the published site, because they read
``versions.json`` from the site root.

Where things are
----------------

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Path
     - Contents
   * - ``docs/source/conf.py``
     - Sphinx settings
   * - ``docs/source/get_started/``, ``user_guide/``, …
     - The pages, one folder per section of the site
   * - ``docs/source/developer_guide/api/``
     - API pages; content comes from the docstrings (``autodoc``)
   * - ``docs/source/developer_guide/cli.rst``
     - Generated from ``metaboenrich.__main__.build_parser`` (``sphinx-argparse``)
   * - ``docs/source/_static/css/godot_like.css``
     - The site's look, including dark mode
   * - ``docs/source/_static/js/version_switcher.js``
     - Version menu, old-version banner, light/dark toggle
   * - ``tools/docs/update_versions.py``
     - Writes ``versions.json`` on the ``gh-pages`` branch
   * - ``.github/workflows/docs.yml``
     - Builds the docs on pull requests and deploys them

Conventions
-----------

- One page per task or topic. Start with what the reader wants to do, then how.
- Use ``.. code-block:: bash`` for commands, and ``tab-set`` when Windows and macOS / Linux differ
  (see :doc:`../get_started/installation`).
- Link pages with ``:doc:`` and Python objects with ``:func:`` / ``:class:`` so that ``-W`` catches
  broken links.
- Internal notes (the decisions log, benchmarks, methods drafts) stay in
  ``research_not_package/docs/`` and are not part of the published site.

How publishing works
--------------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Event
     - Result
   * - Pull request
     - The docs are built (warnings fail the check) but not published.
   * - Push to ``main``
     - Published to ``/dev/``.
   * - Tag ``vX.Y.Z``
     - Published to ``/X.Y/``; if it is the newest release, also to ``/stable/``.

Each version lives in its own folder on the ``gh-pages`` branch. After every deploy,
``tools/docs/update_versions.py`` rewrites ``versions.json`` (the list the version menu shows) and
the root ``index.html`` (which redirects to ``stable/``, or to ``dev/`` before the first release).
