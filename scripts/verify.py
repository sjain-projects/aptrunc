#!/usr/bin/env python3
"""Reproducibility check (queue item 6).

Runs the label-free pipeline on CAP and BP60 TWICE and confirms the candidate and
frontier CSV hashes are identical (determinism), then runs the full test suite.
Exits 0 only if every hash matches and the suite passes. Prints the hashes.

Run: MPLBACKEND=Agg <venv>/bin/python3 scripts/verify.py
"""
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PARENTS = ["CAP", "BP60"]
HASHED = ["ensemble_candidates.csv", "mfe_candidates.csv",
          "ensemble_frontier.csv", "mfe_frontier.csv"]

# Recorded key output hashes (ViennaRNA 2.7.2). verify.py regenerates the CAP/BP60
# candidate + frontier CSVs and checks them against these, so a change that alters a
# headline number is caught as a regression (not just non-determinism).
EXPECTED = {
    "CAP/ensemble_candidates.csv": "7ca224544d4b9f153a07ea02ea70aa8c297c9a8df539f9e791442c5f42f2438d",
    "CAP/mfe_candidates.csv": "ecc1f4a285ff9729aa33973e487ce9d226c743d90c80e8e696ce71f287cae809",
    "CAP/ensemble_frontier.csv": "159c4e8afe9ca4207eb8123cd5747d78efe202798d5981091b0b4f9d99a6040d",
    "CAP/mfe_frontier.csv": "a579865f04dcacec3b7316a352874bb094bf49ecc0463b2da555b3b6940c406e",
    "BP60/ensemble_candidates.csv": "c09fcd8741e09d030bd755784bf556807dea73df3b0cd12dc7861e4b5d85be91",
    "BP60/mfe_candidates.csv": "f5b00a239a30547c2c3c0bbcdf634fa7551882e163515efbff7f452065b2e250",
    "BP60/ensemble_frontier.csv": "b627f0ecc7e3fe1b1031800869b7fae0910d072d971f9824624a24d0d3582ad7",
    "BP60/mfe_frontier.csv": "a0d4cff775cf5bd51ae1b1980b51b52841effa3bb3a97f64e26e135895653cf9",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run(parent: str, out: Path):
    subprocess.run([sys.executable, "-m", "aptrunc.cli", "run", "--parent", parent,
                    "--out", str(out), "--quiet", "--config", str(ROOT / "config.yaml")],
                   cwd=ROOT, check=True)


def main() -> int:
    ok = True
    with tempfile.TemporaryDirectory() as d:
        a, b = Path(d) / "A", Path(d) / "B"
        for parent in PARENTS:
            _run(parent, a)
            _run(parent, b)
            for fn in HASHED:
                ha, hb = _sha(a / parent / fn), _sha(b / parent / fn)
                same = ha == hb
                key = f"{parent}/{fn}"
                expected = EXPECTED.get(key)
                match_expected = expected is None or ha == expected
                ok = ok and same and match_expected
                tag = "==" if same else "!="
                note = "" if match_expected else f"  [REGRESSION vs {expected[:16]}]"
                print(f"{key}: {ha[:16]} {tag} {hb[:16]}{note}")
    print("determinism + key-hash regression:", "PASS" if ok else "FAIL")

    print("running full test suite...")
    r = subprocess.run([sys.executable, "-m", "pytest", "-q"], cwd=ROOT)
    tests_ok = r.returncode == 0
    print("tests:", "PASS" if tests_ok else "FAIL")
    return 0 if (ok and tests_ok) else 1


if __name__ == "__main__":
    sys.exit(main())
