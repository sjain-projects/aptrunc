#!/usr/bin/env python3
"""Project check (queue item 16): full test suite + a standalone overclaim scan
across README, docs, src, and the app. Exits 0 only if both pass.

Run: MPLBACKEND=Agg <venv>/bin/python3 scripts/check.py   (or `make check`)
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BANNED = re.compile(
    r"preserve[sd]?\s+structure|structure\s+preserved|confirmed\s+binding|"
    r"binding\s+confirmed|revolutionary|\bdiscovery\b|novel\s+framework|"
    r"\boutperform|no\s+existing\s+method|\bvalidated\b|\bproves\b|\bproven\b|"
    r"\bprove\b",
    re.IGNORECASE,
)


def overclaim_scan():
    files = [ROOT / "README.md", ROOT / "app.py"]
    files += sorted((ROOT / "src" / "aptrunc").glob("*.py"))
    files += sorted((ROOT / "docs").glob("*.md"))
    offenders = []
    for f in files:
        if not f.exists():
            continue
        for i, line in enumerate(f.read_text().splitlines(), 1):
            if BANNED.search(line):
                offenders.append(f"{f.name}:{i}: {line.strip()}")
    return offenders


def main() -> int:
    offenders = overclaim_scan()
    if offenders:
        print("OVERCLAIM SCAN FAIL:")
        for o in offenders:
            print("  " + o)
    else:
        print("overclaim scan: clean")
    r = subprocess.run([sys.executable, "-m", "pytest", "-q"], cwd=ROOT)
    ok = r.returncode == 0 and not offenders
    print("CHECK:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
