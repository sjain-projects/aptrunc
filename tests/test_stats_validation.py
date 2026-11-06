"""Task 4: the statistical-machinery simulation harness behaves correctly.

Small/fast settings: these assert the harness is correct and gives sane calibration,
not exact coverage numbers (those are in docs/STATS_VALIDATION.md). No real labels.
"""
import numpy as np

from aptrunc import stats_validation as sv


def test_true_pooled_diff_sign():
    assert sv.true_pooled_diff(0.9, 0.4, 1.0, 0.6) > 0.05      # ensemble stronger
    assert abs(sv.true_pooled_diff(0.6, 0.6, 1.0, 0.6)) < 0.03  # equal -> ~0


def test_identical_scores_give_zero_type_i():
    # identical ensemble/MFE scores cannot differ, so the rule never fires
    t = sv.type_i(sv.NULL_SCENARIOS[0], R=30, n_resamples=400, B=80)
    assert t["type_i_prereg"] == 0.0
    assert t["type_i_perm"] == 0.0


def test_null_type_i_is_controlled():
    t = sv.type_i(sv.NULL_SCENARIOS[1], R=30, n_resamples=400, B=80)  # independent noise
    assert t["type_i_prereg"] <= 0.2
    assert t["type_i_perm"] <= 0.2


def test_coverage_signal_reasonable_and_deterministic():
    sc = sv.COVERAGE_SCENARIOS[0]
    c1 = sv.coverage(sc, R=30, n_resamples=400, seed=123)
    c2 = sv.coverage(sc, R=30, n_resamples=400, seed=123)
    assert c1 == c2  # deterministic given the seed
    assert c1["true"] > 0
    assert c1["coverage"] >= 0.80  # near nominal even at small R


def test_permutation_pvalue_in_range():
    rng = np.random.default_rng(0)
    parents = sv.make_parents(rng, 2, 10, 5, 0.9, 0.4, 1.0, 0.6)
    p = sv.permutation_pvalue(parents, B=100, seed=1)
    assert 0.0 < p <= 1.0
