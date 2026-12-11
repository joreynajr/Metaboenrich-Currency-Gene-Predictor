"""Sensitivity check: Reafect with its own z-score truncation applied to our test inputs.

Copies the inputs Reafect got in the head-to-head (work dir reafect_work_d43/units_input, the 75 test
comparisons only) into a new work dir with every Z_score passed through Reafect's notebook truncation
(tools/reafect_bench.py _truncate: sign(z) * (|z|^0.75 * a + |z| * (1 - a)), a = 1 / (1 + e^(2 - |z|))).
The prepared KEGG maps (Maps/, Abc_E/) are copied unchanged. No Reafect code is copied.

    <repo>/.venv/Scripts/python.exe prepare_truncated.py
then, under Reafect's own Python:
    reafect_venv/Scripts/python.exe <repo>/tools/reafect_bench.py reafect-units --reafect <clone> --work <new work> --workers 6
"""
import shutil
import sys
import tempfile
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
from reafect_bench import _truncate, safe_name     # noqa: E402

EXT = Path(tempfile.gettempdir()) / "ext"          # Reafect clone, its venv and work dirs (outside the repo)
OLD, NEW = EXT / "reafect_work_d43", EXT / "reafect_work_trunc"
SH = Path(__file__).resolve().parents[2] / "_shared"


def main():
    labels = set(pd.read_csv(SH / "units.tsv", sep="\t").label)
    for d in ("Maps", "Abc_E"):
        if not (NEW / d).exists():
            shutil.copytree(OLD / d, NEW / d)
    ui = NEW / "units_input"; ui.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(OLD / "units_input" / "manifest.tsv", sep="\t", dtype=str)
    man = man[man.label.isin(labels)]
    assert len(man) == len(labels), "a test comparison is missing from the old inputs"
    man.to_csv(ui / "manifest.tsv", sep="\t", index=False)
    for f in man.file:
        t = pd.read_csv(OLD / "units_input" / f"{f}.csv")
        t["Z_score"] = _truncate(t.Z_score.astype(float))
        t.to_csv(ui / f"{f}.csv", index=False)
    print(len(man), "comparisons written to", ui)


if __name__ == "__main__":
    main()
