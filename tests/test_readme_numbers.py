"""Phase D2: the README headline numbers are script-generated, not hand-typed.

Guards that README.md's AUTO:results block is exactly what `aptrunc.readme_numbers` renders
from the FROZEN snapshot, that the numbers match metrics.json, and that the block is
overclaim-clean.
"""
import json
import re
from pathlib import Path

from aptrunc import readme_numbers as R

ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "README.md"
FROZEN = ROOT / "results" / "frozen_primary_snapshot" / "metrics.json"


def _inner(text: str) -> str:
    return text.split(R.START, 1)[1].split(R.END, 1)[0]


def test_readme_block_is_current_not_handedited():
    # render(README) must be a no-op: the committed block equals freshly generated output.
    assert R.is_current(), "README results block is stale; run `python -m aptrunc.readme_numbers`"


def test_block_numbers_match_frozen_metrics():
    m = json.loads(FROZEN.read_text())
    block = R.block()
    # primary per-parent AUROCs and the paired summary come straight from the frozen file
    for pid, disp in (("ACHE", "AChE"), ("CAP", "CAP"), ("BP60", "BP60")):
        e = m["per_parent"][pid]
        assert f"{e['auroc_ensemble']:.3f}" in block
        assert f"{e['auroc_mfe']:.3f}" in block
    assert f"{m['ensemble_minus_mfe']['mean_diff']:+.3f}" == "+0.151"
    assert "p = 0.25" in block


def test_block_shows_all_three_headline_framings():
    block = R.block()
    assert "Primary result" in block
    assert "Corrected result = primary result" in block        # no number-changing bug
    assert "Verified-only (Tier-1) result" in block
    # the honest verified-only collapse is present
    assert "+0.100 to +0.028" in block
    assert "+0.128" in block


def test_block_is_overclaim_clean():
    banned = re.compile(
        r"preserve[sd]?\s+structure|structure\s+preserved|confirmed\s+binding|"
        r"\boutperform|no\s+existing\s+method|\bvalidated\b|\bproves\b|\bproven\b|"
        r"\bprove\b|revolutionary|\bdiscovery\b",
        re.I,
    )
    assert banned.search(_inner(README.read_text())) is None
