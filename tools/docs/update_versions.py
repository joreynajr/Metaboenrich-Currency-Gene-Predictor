"""Refresh the version index of the documentation site on the gh-pages branch.

The site holds one folder per documentation version:

    dev/        built from main
    0.2/        built from the newest v0.2.x tag
    stable/     a copy of the newest release folder (this script makes it)

This script scans the site folder and rewrites, from what is actually deployed:

    stable/          copy of the newest release folder (removed if there is no release)
    versions.json    the version menu's list: dev first, then releases newest first
    index.html       redirects to stable/ (to dev/ until the first release exists)
    404.html         the preferred version's 404 page (GitHub Pages only serves the root one)
    .nojekyll        so GitHub Pages serves folders whose names start with "_"

    python tools/docs/update_versions.py <site folder>
"""
import argparse
import json
import re
import shutil
import sys
from pathlib import Path

RELEASE = re.compile(r"^(\d+)\.(\d+)$")
DEV = "dev"
STABLE = "stable"

REDIRECT = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>MetaboCatalyst documentation</title>
<meta http-equiv="refresh" content="0; url={target}">
<link rel="canonical" href="{target}">
<script>window.location.replace("{target}" + window.location.hash);</script>
</head>
<body>
<p>Redirecting to <a href="{target}">the MetaboCatalyst documentation</a>.</p>
</body>
</html>
"""


def deployed(site):
    """Version folders in site: dev (if present) and releases, newest release first."""
    releases = []
    has_dev = False
    for d in site.iterdir():
        if not d.is_dir() or not (d / "index.html").is_file():
            continue
        if d.name == DEV:
            has_dev = True
        elif RELEASE.match(d.name):
            releases.append(d.name)
    releases.sort(key=lambda v: tuple(int(x) for x in v.split(".")), reverse=True)
    return has_dev, releases


def build_index(has_dev, releases):
    versions = []
    if has_dev:
        versions.append({"version": DEV, "name": "dev (main)", "url": f"{DEV}/", "preferred": False})
    for i, v in enumerate(releases):
        newest = i == 0
        versions.append({"version": v,
                         "name": f"{v} (stable)" if newest else v,
                         "url": f"{STABLE}/" if newest else f"{v}/",
                         "preferred": newest})
    return versions


def update(site):
    site = Path(site)
    has_dev, releases = deployed(site)
    if not has_dev and not releases:
        sys.exit(f"no documentation versions found in {site}")

    stable = site / STABLE
    if stable.exists():
        shutil.rmtree(stable)
    if releases:
        shutil.copytree(site / releases[0], stable)

    versions = build_index(has_dev, releases)
    (site / "versions.json").write_text(json.dumps(versions, indent=2) + "\n", encoding="utf-8")

    home = f"{STABLE}/" if releases else f"{DEV}/"
    (site / "index.html").write_text(REDIRECT.format(target=home), encoding="utf-8")

    not_found = site / home / "404.html"
    if not_found.is_file():
        shutil.copyfile(not_found, site / "404.html")
    (site / ".nojekyll").touch()
    return versions


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("site", help="the checked-out gh-pages folder")
    args = ap.parse_args(argv)
    for v in update(args.site):
        print(f"{v['name']:<16} -> {v['url']}")


if __name__ == "__main__":
    main()
