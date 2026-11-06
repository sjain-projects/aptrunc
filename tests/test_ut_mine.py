"""Phase A2 tests: lead mining regressions + label-blind merged table."""
from pathlib import Path

import pandas as pd
import pytest

from aptrunc import ut_mine

ROOT = Path(__file__).resolve().parents[1]
CLEAN = ROOT / "data" / "ut" / "ut_aptamers_clean.csv"
AFFINITY_VALUE_COLS = {"kd_nM", "affinity_text", "Kd (nM)", "Affinity", "ratio"}


@pytest.fixture(scope="module")
def clean():
    if not CLEAN.exists():
        pytest.skip("clean CSV not generated")
    return pd.read_csv(CLEAN, dtype=str, keep_default_na=False)


def test_cut_type():
    assert ut_mine._cut_type(0, 10, 20) == "3'-only"   # child is prefix
    assert ut_mine._cut_type(10, 10, 20) == "5'-only"  # child is suffix
    assert ut_mine._cut_type(5, 10, 20) == "both-ends"  # interior


def test_route_b_regression(clean):
    _, stats = ut_mine.route_b(clean)
    assert stats["flagged_rows"] == 146
    assert stats["papers"] == 82
    assert stats["papers_ge3"] == 13


def test_route_a_counts(clean):
    a = ut_mine.route_a(clean)
    assert len(a) == 50  # literal substring child sequences
    leaf = [x for x in a if x["unambiguous_leaf"]]
    assert len(leaf) == 34  # stated regression headline
    both = sum(1 for x in leaf if x["cut_type"] == "both-ends")
    assert both == 23  # stated regression both-ends count
    ps = ut_mine.route_a_parent_serial(clean)
    assert len(ps) == 12  # explicit parent-serial rows (reported separately)


def test_merge_is_union_by_row_id(clean):
    a = ut_mine.route_a(clean)
    b, _ = ut_mine.route_b(clean)
    merged = ut_mine.merge_leads(a, b)
    assert merged["row_id"].is_unique
    counts = merged["route"].value_counts().to_dict()
    assert counts.get("A", 0) + counts.get("AB", 0) == 50          # all Route-A
    assert counts.get("B", 0) + counts.get("AB", 0) == 146         # all Route-B
    assert len(merged) == 50 + 146 - counts.get("AB", 0)           # union


def test_leads_table_has_no_affinity_values(clean):
    merged = ut_mine.merge_leads(ut_mine.route_a(clean), ut_mine.route_b(clean)[0])
    assert not (set(merged.columns) & AFFINITY_VALUE_COLS)
    # has_numeric_kd is existence-only (True/False), never a value
    assert set(merged["has_numeric_kd"].astype(str).unique()) <= {"True", "False"}
