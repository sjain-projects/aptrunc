"""Task 3 tests: the candidate-parent screening tool.

Covers the required cases: ranking order on constructed parents, the
missing-variants fallback to the headline score, and invalid-input errors; plus
an end-to-end run on the shipped example.
"""
from pathlib import Path

import pytest

from aptrunc import screen
from aptrunc.config import load_config
from aptrunc.diagnostics import load_diagnostics

ROOT = Path(__file__).resolve().parents[1]
CFG = str(ROOT / "config.yaml")
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
EXAMPLE = str(ROOT / "examples" / "candidates_example.csv")
TOY = "AAAAGGGGGAAACCCCCAAAA"


def test_rank_results_order_and_tiebreak():
    res = [
        {"id": "B", "screening_score": 0.5, "screening_basis": "headline_disagreement"},
        {"id": "A", "screening_score": 0.5, "screening_basis": "headline_disagreement"},
        {"id": "C", "screening_score": 0.9, "screening_basis": "differently_ordered_pairs"},
    ]
    ranked = screen.rank_results(res)
    assert [r["id"] for r in ranked] == ["C", "A", "B"]  # highest first; tie A<B by id
    assert [r["rank"] for r in ranked] == [1, 2, 3]


def test_parse_variants_spec():
    assert screen.parse_variants_spec("") is None
    assert screen.parse_variants_spec("  ") is None
    assert screen.parse_variants_spec("1-20;5-25") == [(1, 20), (5, 25)]
    for bad in ("abc", "1_20", "10-5", "0-10", "1-2-3", "x-5"):
        with pytest.raises(ValueError):
            screen.parse_variants_spec(bad)


def test_load_candidates_missing_column(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text("id,kind\nX,DNA\n")  # no sequence column
    with pytest.raises(ValueError):
        screen.load_candidates(str(p), 15)


def test_load_candidates_bad_kind(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text("id,kind,sequence\nX,XNA,ACGTACGTACGTACGTACGT\n")
    with pytest.raises(ValueError):
        screen.load_candidates(str(p), 15)


def test_load_candidates_variant_out_of_range(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text(
        "id,kind,sequence,measured_variants\n"
        "X,DNA,ACGTACGTACGTACGTACGT,1-40\n"  # 20-nt seq but end=40
    )
    with pytest.raises(ValueError):
        screen.load_candidates(str(p), 15)


def test_screen_one_fallback_and_variant_basis():
    cfg = load_config(CFG)
    diag = load_diagnostics(DIAG)
    no_var = {"id": "N", "kind": "DNA", "sequence": TOY, "variants": None}
    with_var = {"id": "W", "kind": "DNA", "sequence": TOY, "variants": [(1, 18), (4, 21)]}
    rn = screen.screen_one(cfg, no_var, diag)
    rw = screen.screen_one(cfg, with_var, diag)
    assert rn["screening_basis"] == "headline_disagreement"
    assert rn["screening_score"] == rn["headline_disagreement"]
    assert rn["has_variants"] is False
    assert rw["screening_basis"] == "differently_ordered_pairs"
    assert rw["has_variants"] is True and rw["n_variants"] == 2
    assert 0.0 <= rw["screening_score"] <= 1.0


def test_run_screen_on_example(tmp_path):
    cfg = load_config(CFG)
    diag = load_diagnostics(DIAG)
    ranked = screen.run_screen(cfg, EXAMPLE, str(tmp_path), diag)
    assert (tmp_path / "screen_ranking.csv").exists()
    assert (tmp_path / "screen_ranking.png").exists()
    assert (tmp_path / "screen.json").exists()
    assert [r["rank"] for r in ranked] == [1, 2, 3]
    # ranking is sorted by screening score (desc)
    scores = [r["screening_score"] for r in ranked]
    assert scores == sorted(scores, reverse=True)
