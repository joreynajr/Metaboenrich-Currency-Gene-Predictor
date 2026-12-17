"""Sphinx configuration for the MetaboCatalyst documentation.

Build locally:
    pip install -r docs/requirements.txt
    sphinx-build -W --keep-going -b html docs/source docs/_build/html

Environment variables (set by .github/workflows/docs.yml):
    DOCS_VERSION    the folder this build is deployed to on GitHub Pages: "dev", "0.2", ...
    DOCS_SITE_PATH  the site's path on the web server (default: /Metaboenrich-Currency-Gene-Predictor/)
"""
import os
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import metaboenrich  # noqa: E402

# -- Project -----------------------------------------------------------------
project = "MetaboCatalyst"
author = "The MetaboCatalyst team"
copyright = f"{date.today().year}, {author}"
release = metaboenrich.__version__
version = ".".join(release.split(".")[:2])

DOCS_VERSION = os.environ.get("DOCS_VERSION", "dev")
DOCS_SITE_PATH = os.environ.get("DOCS_SITE_PATH", "/Metaboenrich-Currency-Gene-Predictor/")
REPO_URL = "https://github.com/joreynajr/Metaboenrich-Currency-Gene-Predictor"

# -- Extensions --------------------------------------------------------------
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.viewcode",
    "sphinx_copybutton",
    "sphinx_design",
    "sphinxarg.ext",
    "notfound.extension",
]

templates_path = ["_templates"]
exclude_patterns = ["_build"]

autodoc_mock_imports = ["rdkit", "rxnmapper"]
autodoc_default_options = {"members": True, "undoc-members": False, "show-inheritance": False}
autodoc_member_order = "bysource"


def _docstring_as_written(app, what, name, obj, options, lines):
    """The package's docstrings are plain text (with |x| for absolute values, ASCII layout),
    not reStructuredText: show each one as preformatted text, exactly as in the source."""
    if not any(line.strip() for line in lines):
        return
    lines[:] = ["::", ""] + ["   " + line for line in lines] + [""]


def setup(app):
    app.connect("autodoc-process-docstring", _docstring_as_written)

copybutton_prompt_text = r"\$ |> "
copybutton_prompt_is_regexp = True

# Every page link in the 404 page is absolute, because GitHub Pages serves the
# site-root 404.html for a missing page in any version folder.
notfound_urls_prefix = f"{DOCS_SITE_PATH}{DOCS_VERSION}/"

# -- HTML --------------------------------------------------------------------
html_theme = "sphinx_rtd_theme"
html_title = "MetaboCatalyst documentation"
html_short_title = "MetaboCatalyst"
html_logo = "_static/logo.svg"
html_favicon = "_static/favicon.svg"
html_static_path = ["_static"]
html_extra_path = ["_extra"]
html_css_files = ["css/godot_like.css"]
html_js_files = ["js/version_switcher.js"]
html_show_sourcelink = False
html_theme_options = {
    "logo_only": True,
    "navigation_depth": 3,
    "collapse_navigation": False,
    "style_external_links": True,
    "prev_next_buttons_location": "bottom",
}
html_context = {
    "docs_version": DOCS_VERSION,
    "display_github": True,
    "github_user": "joreynajr",
    "github_repo": "Metaboenrich-Currency-Gene-Predictor",
    "github_version": "main",
    "conf_py_path": "/docs/source/",
}
pygments_style = "friendly"   # dark-mode code colours are in godot_like.css

# The CLI help strings (rendered by sphinx-argparse) write absolute values as |log2FC|; these
# substitutions print them literally instead of failing as undefined.
rst_epilog = rf"""
.. |repo| replace:: {REPO_URL}
.. _GitHub repository: {REPO_URL}
.. |log2FC| replace:: \|log2FC\|
.. |log2FC_s| replace:: \|log2FC_s\|
.. |log2FC_t| replace:: \|log2FC_t\|
"""
