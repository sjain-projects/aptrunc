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
                ok = ok and same
                print(f"{parent}/{fn}: {ha[:16]} {'==' if same else '!='} {hb[:16]}")
    print("determinism:", "PASS" if ok else "FAIL")

    print("running full test suite...")
    r = subprocess.run([sys.executable, "-m", "pytest", "-q"], cwd=ROOT)
    tests_ok = r.returncode == 0
    print("tests:", "PASS" if tests_ok else "FAIL")
    return 0 if (ok and tests_ok) else 1


if __name__ == "__main__":
    sys.exit(main())
