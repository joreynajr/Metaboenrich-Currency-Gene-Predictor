Release process
===============

1. **Bump the version** in ``metaboenrich/__init__.py`` (``__version__ = "0.2.0"``).
2. **Update the notes**: move the changes into a ``## 0.2.0 (YYYY-MM-DD)`` section of
   ``CHANGELOG.md``, and add the user-facing summary to ``docs/source/releases.rst``. Say if the
   network or the default scoring changed.
3. **Merge to main** through a pull request, with the tests and the docs build passing.
4. **Tag and push** from an up-to-date ``main``:

   .. code-block:: bash

      git switch main
      git pull
      git tag -a v0.2.0 -m "MetaboCatalyst 0.2.0"
      git push origin v0.2.0

5. **Check the docs**. The tag starts the docs workflow, which publishes ``/0.2/`` and, as the
   newest release, ``/stable/``. The version menu lists it once the workflow finishes.
6. **Start the next cycle**: set ``__version__`` to the next development version
   (``"0.3.0.dev0"``) on ``main``.

Patch releases (``v0.2.1``) replace the ``/0.2/`` folder, so each minor version shows its latest
patch.
