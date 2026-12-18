"""Archive everything behind the boost result (D44) so it can be reproduced, by script or by hand.

    python tools/archive_boost.py [--out archive/2026-12-04_boost]

Writes into --out:
  network/     the exact 3-rule network the benchmark used: nodes.tsv, edges.tsv, arcs.tsv (walk directions),
               manifest.json (tools/export_three_rule.py, plus arcs)
  rules/       the pruning rules and the decisions behind the walk, the cap and the block score
  inputs/      per comparison: every measured metabolite on the network with its role, log2FC and |log2FC|
               (unit_inputs.tsv); the comparisons, causal genes, shared gene list and Reafect's rank
               (comparisons.tsv, shared_genes.tsv); the walk capped at 12 ranks (cap12_ranks.tsv.gz)
  results/     results/blend_walk (summary, per comparison, ranks) and results/budget_curve/summary.md
  scripts/     snapshot of the package and the tools used, at this commit
  environment/ python and package versions
  check.tsv    boost recomputed from inputs/ with metaboenrich.blend, against results/: must match exactly
  MANIFEST.tsv sha256 of every archived file
Reafect is never copied (all rights reserved); only its ranks, which the benchmark measured, are kept.
"""
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools"))

SCRIPTS = ["metaboenrich", "research_not_package/tools/blend_walk.py", "research_not_package/tools/budget_walk.py", "research_not_package/tools/signed_local.py",
           "research_not_package/tools/signed_walk.py", "research_not_package/tools/fusion_walk.py", "research_not_package/tools/null_calibration.py", "research_not_package/tools/correction_eval.py",
           "research_not_package/tools/reafect_bench.py", "research_not_package/tools/export_three_rule.py", "research_not_package/tools/archive_boost.py", "tests/test_blend.py",
           "requirements.txt"]
RULES = ["research_not_package/docs/3_rule_pruning_methods.md", "research_not_package/docs/decisions.md", "research_not_package/docs/rule2_couples.tsv",
         "metaboenrich/reaction_edits.tsv"]
DATA = ["data/Human-GEM.xml", "data/Human-GEM.yml", "data/Human-GEM_metabolites.tsv", "data/atom_pairs_raw.json",
        "data/kegg_rclass_pairs.json", "data/atom_pairs_union.json", "benchmarks/data_registry.tsv",
        "benchmarks/cases.tsv", "data/id_translation.csv"]          # the last is not in git: hash only


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--out", default=str(ROOT / "research_not_package/archive/2026-12-04_boost"))
    args = a.parse_args(argv)
    os.chdir(ROOT)
    out = Path(args.out)
    for d in ("network", "rules", "inputs", "results", "scripts", "environment"):
        (out / d).mkdir(parents=True, exist_ok=True)
    py = sys.executable

    # network ------------------------------------------------------------------------------------------------
    subprocess.run([py, "research_not_package/tools/export_three_rule.py", "--out", str(out / "network")], check=True)
    from metaboenrich.daa import load_name_bridge
    from reafect_bench import _network
    from signed_walk import unit_inputs
    model, g = _network()
    rid = lambda i: g.node_ids[i].replace("R_", "") if g.is_reaction[i] else g.node_ids[i]
    with open(out / "network/arcs.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("from\tto\n")
        f.writelines(sorted(f"{rid(u)}\t{rid(v)}\n" for u, v in np.asarray(g.arcs).reshape(-1, 2).tolist()))

    # rules, scripts, results --------------------------------------------------------------------------------
    for p in RULES:
        shutil.copy2(p, out / "rules" / Path(p).name)
    for p in SCRIPTS:
        dst = out / "scripts" / p
        dst.parent.mkdir(parents=True, exist_ok=True)
        if Path(p).is_dir():
            shutil.copytree(p, dst, dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        else:
            shutil.copy2(p, dst)
    for p in ("summary.md", "per_unit.tsv", "ranks.tsv.gz"):
        shutil.copy2(ROOT / "results/blend_walk" / p, out / "results" / f"blend_walk_{p}")
    shutil.copy2(ROOT / "results/budget_curve/summary.md", out / "results/budget_curve_summary.md")

    # inputs -------------------------------------------------------------------------------------------------
    units = unit_inputs(model, g, load_name_bridge("data/id_translation.csv"))
    U = ROOT / "results/reafect_bench/units"
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0])
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    sym = sym[~sym.index.duplicated()]
    common = list(cr.index)
    pd.DataFrame({"ensembl_id": common, "symbol": [sym.get(e, "") for e in common]}).to_csv(
        out / "inputs/shared_genes.tsv", sep="\t", index=False)
    pu[["label", "cluster", "perturbation", "causal_genes", "reafect_common_rank"]].to_csv(
        out / "inputs/comparisons.tsv", sep="\t", index=False)
    rows = []
    for lab in pu.label:
        u = units[lab]
        src, tgt = set(u["sources"]), set(u["targets"])
        gr = set(m for m in (u["ground"] or []) if m not in src | tgt) if not (src and tgt) else set()
        t = u["daa"].drop_duplicates("node").set_index("node")
        for m in sorted(u["measured"]):
            role = "increased" if m in src else "decreased" if m in tgt else ("ground" if m in gr else "unchanged")
            rows.append({"label": lab, "met_id": g.node_ids[m], "name": g.node_names[m], "role": role,
                         "log2fc": t.log2fc.get(m, np.nan), "p": t.p.get(m, np.nan), "abs_log2fc_used": u["phi"][m]})
    pd.DataFrame(rows).to_csv(out / "inputs/unit_inputs.tsv", sep="\t", index=False)
    bc = pd.read_csv(ROOT / "results/budget_curve/ranks.tsv.gz", sep="\t", index_col=0)
    bc[[f"{lab}|cap 12" for lab in pu.label]].reindex(common).to_csv(out / "inputs/cap12_ranks.tsv.gz", sep="\t")

    # check: boost recomputed from the archived inputs alone ---------------------------------------------------
    from metaboenrich.blend import boost, gene_block, reaction_sides
    ui = pd.read_csv(out / "inputs/unit_inputs.tsv", sep="\t")
    cap = pd.read_csv(out / "inputs/cap12_ranks.tsv.gz", sep="\t", index_col=0)
    stored = pd.read_csv(out / "results/blend_walk_ranks.tsv.gz", sep="\t", index_col=0)
    per = pd.read_csv(out / "results/blend_walk_per_unit.tsv", sep="\t").set_index("label")
    sides = reaction_sides(g)
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    chk = []
    for r in pu.itertuples():
        t = ui[ui.label == r.label]
        x = {g.index[m]: v for m, v in zip(t.met_id, np.where(t.role == "increased", t.abs_log2fc_used,
                                                                np.where(t.role == "decreased", -t.abs_log2fc_used, 0.0)))
             if v != 0}
        b = boost(cap[f"{r.label}|cap 12"].astype(float), gene_block(x, sides, g, common), lam=0.3)
        same = np.allclose(b.boost_rank.values, stored[f"{r.label}|boost 0.3"].reindex(common).values)
        ce = [ens[s] for s in r.causal_genes.split(";") if s in ens and ens[s] in b.index]
        chk.append({"label": r.label, "ranks identical": same, "causal rank recomputed": b.boost_rank[ce].min(),
                    "causal rank stored": per.loc[r.label, "boost 0.3"]})
    chk = pd.DataFrame(chk)
    chk.to_csv(out / "check.tsv", sep="\t", index=False)
    ok = bool(chk["ranks identical"].all() and (chk["causal rank recomputed"] == chk["causal rank stored"]).all())
    print(f"check: boost recomputed from archived inputs matches stored ranks in {int(chk['ranks identical'].sum())} "
          f"of {len(chk)} comparisons -> {'OK' if ok else 'MISMATCH'}")

    # environment and manifest ---------------------------------------------------------------------------------
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain"], capture_output=True, text=True).stdout
    freeze = subprocess.run([py, "-m", "pip", "freeze"], capture_output=True, text=True).stdout
    (out / "environment/pip_freeze.txt").write_text(freeze, encoding="utf-8")
    (out / "environment/environment.json").write_text(json.dumps(
        {"python": platform.python_version(), "platform": platform.platform(), "git_commit_before_archive": commit,
         "uncommitted_changes_at_archive_time": dirty.splitlines(),
         "data_sha256": {p: sha256(p) for p in DATA if Path(p).exists()}, "check_ok": ok}, indent=1), encoding="utf-8")
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "MANIFEST.tsv")
    pd.DataFrame({"file": [p.relative_to(out).as_posix() for p in files], "bytes": [p.stat().st_size for p in files],
                  "sha256": [sha256(p) for p in files]}).to_csv(out / "MANIFEST.tsv", sep="\t", index=False)
    print(f"wrote {len(files)} files to {out}")
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
