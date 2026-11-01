"""M8: overclaim guard (CONTEXT trap 14).

Fails if README or any source module contains banned claim wording. Scans our
own files only (not CONTEXT.md / data, which quote the rules and the literature).
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

BANNED = re.compile(
    r"preserve[sd]?\s+structure|structure\s+preserved|confirmed\s+binding|"
    r"binding\s+confirmed|revolutionary|\bdiscovery\b|novel\s+framework|"
    r"outperform|no\s+existing\s+method|\bvalidated\b|\bproves\b|\bproven\b|"
    r"\bprove\b",
    re.IGNORECASE,
)


def _files():
    yield ROOT / "README.md"
    yield ROOT / "app.py"
    for p in (ROOT / "src" / "aptrunc").glob("*.py"):
        yield p
    for p in (ROOT / "docs").glob("*.md"):
        yield p


def test_no_overclaim_wording():
    offenders = []
    for f in _files():
        for i, line in enumerate(f.read_text().splitlines(), 1):
            if BANNED.search(line):
                offenders.append(f"{f.name}:{i}: {line.strip()}")
    assert not offenders, "overclaim wording found:\n" + "\n".join(offenders)
