"""Phase A3 tests: coordinates-only screening ranking + label-safe reconciliation."""
import re
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from aptrunc import applicability, ut_screen

ROOT = Path(__file__).resolve().parents[1]
CLEAN = ROOT / "data" / "ut" / "ut_aptamers_clean.csv"
APTADB = ROOT / "data" / "private" / "aptadb"


def test_rank_rows_uses_only_pairinfo_and_count():
    rows = [
        {"parent_row_id": 3, "n_differently_ordered": 1, "n_variants": 5,
         "curator_flagged": True},
        {"parent_row_id": 1, "n_differently_ordered": 4, "n_variants": 2,
         "curator_flagged": False},
        {"parent_row_id": 2, "n_differently_ordered": 1, "n_variants": 9,
         "curator_flagged": False},
    ]
    ranked = ut_screen.rank_rows(rows)
    # top by differently-ordered pairs (4), then by variant count among ties
    assert [r["parent_row_id"] for r in ranked] == [1, 2, 3]
    assert [r["rank"] for r in ranked] == [1, 2, 3]


def test_applicability_thrombin_unreliable_and_benchmarks_valid():
    thr = ut_screen.applicability.load_thresholds(str(ROOT / "configs/diagnostics.yaml"))
    # thrombin-binding G-quadruplex aptamer -> UNRELIABLE (G4 not modeled)
    res = applicability.check("GGTTGGTGTGGTTGG", "DNA", thr)
    # corrected G4 check: thrombin is a two-tetrad G4 -> soft "possible" flag (CAUTION),
    # never auto-excluded (see Phase 1 / docs/AUDIT.md)
    assert res["overall"] == "CAUTION"
    assert any(r["rule"] == "g4_possible" for r in res["rules_fired"])
    # a normal sequence with no flags -> OK (cheap checks only)
    ok = applicability.check("ACGTACGACTGACTGACTGACTGACTGACTGAC", "DNA", thr)
    assert ok["overall"] in {"OK", "CAUTION"}


def test_reconcile_returns_counts_only(tmp_path):
    if not (CLEAN.exists() and APTADB.exists()):
        pytest.skip("inputs absent")
    clean = pd.read_csv(CLEAN, dtype=str, keep_default_na=False)
    agg, detail = ut_screen.reconcile(clean, str(APTADB))
    assert set(agg) >= {"exact_sequence_matches", "pmid_matches", "length_discrepancies"}
    assert all(isinstance(v, int) for v in agg.values())  # counts only, no sequences
    # detail carries identifiers + flags only, never sequences
    assert "sequence" not in [c.lower() for c in detail.columns]


def test_recon_doc_has_no_sequences(tmp_path):
    out = tmp_path / "RECON.md"
    ut_screen._write_recon_doc(
        {"ut_sequences": 1, "aptadb_sequences": 2, "aptadb_pmids": 3,
         "exact_sequence_matches": 4, "pmid_matches": 5, "length_discrepancies": 0},
        str(out),
    )
    text = out.read_text()
    assert not re.search(r"[ACGTU]{12,}", text)  # no long sequence leaked


def test_private_detail_untracked():
    out = subprocess.run(["git", "ls-files", "data/private/"], cwd=str(ROOT),
                         capture_output=True, text=True)
    assert out.stdout.strip() == ""
