"""M5 tests for evaluate.py.

Metric functions and the per-parent evaluator are tested on SYNTHETIC data only
(random sequences, made-up ratios). The loader is tested against the real CSVs
for VALIDATION ONLY (slice consistency, status filtering) -- no outcome labels,
no ranking, no results. Real-benchmark evaluation is gated on a frozen PREREG.
"""
from pathlib import Path

import numpy as np

from aptrunc.config import load_config
from aptrunc import evaluate as ev

ROOT = Path(__file__).resolve().parents[1]


# ---- loader on real data (validation only) ------------------------------

def test_loader_validates_real_data_and_filters_status():
    parents, report = ev.load_benchmark(ROOT / "data", include_statuses=("verified",))
    # AChE 16 terminal (added Phase 3 from supplement), CAP 10, BP60 11, KAN 1 terminal
    assert len(parents["ACHE"].variants) == 16
    assert len(parents["CAP"].variants) == 10
    assert len(parents["BP60"].variants) == 11
    assert len(parents["KAN"].variants) == 1
    assert report["n_variants_kept"] == 38
    # 6 KAN figure-only variants excluded by status
    assert report["n_variants_excluded"] == 6
    # load_benchmark raised nothing -> every kept sequence == parent[start-1:end]


# ---- pure metric functions (synthetic, known answers) -------------------

def test_outcome_label():
    assert ev.outcome_label(0.5, False, 2.0) == 1
    assert ev.outcome_label(3.0, False, 2.0) == 0
    assert ev.outcome_label(None, True, 2.0, "failure") == 0
    assert ev.outcome_label(None, True, 2.0, "exclude") is None
    assert ev.outcome_label(None, False, 2.0) is None


def test_rank_metrics_perfect_and_reversed():
    ranks = [1, 2, 3, 4]
    labels = [1, 1, 0, 0]
    assert ev.reciprocal_rank(ranks, labels) == 1.0
    assert ev.rank_first_success(ranks, labels) == 1
    assert ev.top1_success(ranks, labels) == 1
    assert ev.pairwise_concordance(ranks, labels) == 1.0

    rev = [0, 0, 1, 1]
    assert ev.reciprocal_rank(ranks, rev) == 1.0 / 3
    assert ev.top1_success(ranks, rev) == 0
    assert ev.pairwise_concordance(ranks, rev) == 0.0


def test_concordance_tie():
    assert ev.pairwise_concordance([1, 1], [1, 0]) == 0.5
    assert np.isnan(ev.pairwise_concordance([1, 2], [1, 1]))  # no failure


def test_balanced_accuracy_and_pr():
    assert ev.balanced_accuracy([1, 1, 0, 0], [1, 0, 1, 0]) == 0.5
    assert ev.balanced_accuracy([1, 1, 0, 0], [1, 1, 0, 0]) == 1.0
    prec, rec = ev.precision_recall([1, 1, 0], [1, 0, 1])
    assert prec == 0.5 and rec == 0.5


def test_reciprocal_rank_no_success():
    assert ev.reciprocal_rank([1, 2, 3], [0, 0, 0]) == 0.0


def test_aggregate_paired_small_n_warning():
    cfg = load_config(ROOT / "config.yaml")
    results = [
        {"methods": {"ensemble": {"reciprocal_rank": 1.0},
                     "mfe": {"reciprocal_rank": 0.5}}},
        {"methods": {"ensemble": {"reciprocal_rank": 0.5},
                     "mfe": {"reciprocal_rank": 0.25}}},
    ]
    agg = ev.aggregate_paired(results, "reciprocal_rank", cfg)
    assert agg["n_parents"] == 2
    assert abs(agg["mean_paired_diff"] - 0.375) < 1e-12
    assert agg["warning"]  # n < 5 -> warning present
    assert np.isfinite(agg["bootstrap_ci"][0])


# ---- per-parent evaluator plumbing (SYNTHETIC parent + labels) ----------

def test_evaluate_parent_synthetic_runs():
    cfg = load_config(ROOT / "config.yaml")
    rng = np.random.default_rng(0)
    seq = "".join(rng.choice(list("ACGT"), 30))   # synthetic, not a real aptamer
    tested = [
        {"start": 1, "end": 25, "ratio": 0.5, "censored_no_binding": False},
        {"start": 6, "end": 30, "ratio": 1.0, "censored_no_binding": False},
        {"start": 1, "end": 20, "ratio": 3.0, "censored_no_binding": False},
        {"start": 10, "end": 30, "ratio": 0.8, "censored_no_binding": False},
    ]
    res = ev.evaluate_parent(seq, tested, cfg, name="SYNTH", parent_id="SYNTH")
    assert set(res["methods"]) == {"ensemble", "mfe"}
    for m in res["methods"].values():
        assert m["n_tested_present"] == 4
        assert 0.0 <= m["reciprocal_rank"] <= 1.0
        assert sorted(m["ranks"]) == [1, 2, 3, 4]
        c = m["pairwise_concordance"]
        assert np.isnan(c) or 0.0 <= c <= 1.0


def test_prereg_not_frozen_guard():
    # shipped PREREG is a template with '____' placeholders -> not frozen
    assert ev.is_prereg_frozen(ROOT / "PREREG.md") is False
