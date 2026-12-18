# CLAUDE.md

## Docs updates

The user documentation is a Sphinx site in `docs/source/` (reStructuredText, RTD theme with
`_static/css/godot_like.css`). It is published to GitHub Pages from the `gh-pages` branch by
`.github/workflows/docs.yml`. Internal notes (decisions, benchmarks, methods PDFs/.tex,
`_out_of_date/`) live in `research_not_package/docs/` and are never published.
`research_not_package/` holds research material the package doesn't use; it is kept until release.

When a code change affects users, update the docs in the same change.

**Updates itself; don't hand-edit**
- CLI reference (`developer_guide/cli.rst`): generated from `build_parser()` in
  `metaboenrich/__main__.py`. Keep `build_parser()` returning the parser, without parsing.
- API reference (`developer_guide/api/*.rst`): generated from module docstrings. Docstrings are
  shown verbatim as literal blocks (see `_docstring_as_written` in `conf.py`).
- Version string: comes from `metaboenrich.__version__`.

**Edit by hand when the matching change happens**
- Behavior, options or workflow users see → the matching `user_guide/*.rst` page.
- Install steps or dependencies → `get_started/installation.rst`. If the docs build needs a new
  import, also update `docs/requirements.txt` or `autodoc_mock_imports` in `conf.py`.
- New module → add `developer_guide/api/<module>.rst` (`.. automodule:: metaboenrich.<module>`)
  and list it in `developer_guide/api/index.rst`.
- New or changed data file → `developer_guide/data_files.rst`.
- Release → add user-facing notes to `releases.rst` (curated from `CHANGELOG.md`). Follow
  `contributor_guide/release_process.rst`.
- Plans done or changed → `roadmap.rst`.
- New page → add it to a toctree, or the build fails.

**Keep off the public site:** decision IDs and rationale, benchmark results, the methods
PDFs/.tex, `predictions/` and anything about the sealed test set. Note that CLI help text and
docstrings are published, so wording added there is public.

**Build and check locally before pushing**
```
pip install -r docs/requirements.txt
sphinx-build -W --keep-going -b html docs/source docs/_build/html
```
(`docs\make.bat html` does the same.) Warnings count as errors, both here and in CI. A failed
build publishes nothing.

**Publishing**
- Push to `main` → `/dev/`.
- Push a tag `vX.Y.Z` → `/X.Y/`, which also becomes `/stable/`.
- `tools/docs/update_versions.py` rewrites `versions.json` and the root redirect.
- Don't edit `gh-pages` by hand.

**Package rename (Metaboenrich → MetaboCatalyst):** when the import name changes, update:
- `conf.py` (the import and `__version__`)
- every `.. automodule:: metaboenrich.*` line
- `:module: metaboenrich.__main__` in `cli.rst`
- `python -m metaboenrich` in the guides
- the package-name note in `index.rst`
