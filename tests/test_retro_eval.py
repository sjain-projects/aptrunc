"""Phase 5 tests: pre-registered evaluation metrics + pinned headline numbers.

The metric functions are tested on known inputs; the per-parent AUROC is recomputed via the
fast path (score measured variants at 25 C; no shuffle/frontier) and pinned so the headline
cannot drift silently. Uses real published coordinates/Kd for evaluation only.
"""
import numpy as np

from aptrunc import retro_eval as R
from aptrunc.evaluate import load_benchmark

SALT = R.BUFFER_MONOVALENT_M


def test_auroc_known():
    # perfect separation (predictor high for positives) -> 1.0; reversed -> 0.0; tie -> 0.5
    assert R.auroc([0.9, 0.8, 0.2, 0.1], [True, True, False, False]) == 1.0
    assert R.auroc([0.1, 0.2, 0.8, 0.9], [True, True, False, False]) == 0.0
    assert R.auroc([0.5, 0.5], [True, False]) == 0.5


def test_spearman_and_residualize():
    assert abs(R.spearman([1, 2, 3, 4], [1, 2, 3, 4]) - 1.0) < 1e-9
    assert abs(R.spearman([1, 2, 3, 4], [4, 3, 2, 1]) + 1.0) < 1e-9
    L = np.array([0.1, 0.2, 0.3, 0.4])
    D = 2.0 * L + 0.5                      # perfectly linear in L
    assert np.allclose(R.residualize(D, L), 0.0, atol=1e-9)


def test_partial_spearman_removes_shared_length():
    # D and y both driven entirely by L -> partial correlation ~ 0
    L = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    D = L.copy()
    y = L.copy()
    assert abs(R.partial_spearman(D, y, L)) < 1e-6


def _fast_auroc(pid):
    parents, _ = load_benchmark("data")
    _pf, df = R.score_measured(parents[pid], 25.0, SALT[pid])
    func = df["functional"].to_numpy(bool)
    return (R.auroc(-df["D_ensemble"].to_numpy(), func),
            R.auroc(-df["D_mfe"].to_numpy(), func))


def test_headline_auroc_pinned_and_ensemble_beats_mfe():
    expected = {"ACHE": 0.7167, "CAP": 0.8095, "BP60": 0.625}
    for pid, exp in expected.items():
        ae, am = _fast_auroc(pid)
        assert abs(ae - exp) < 0.01, (pid, ae, exp)
        assert ae > am, (pid, ae, am)        # ensemble beats single-MFE on every parent


def test_functional_label_and_censored():
    parents, _ = load_benchmark("data")
    _pf, df = R.score_measured(parents["ACHE"], 25.0, None)
    # censored (ND) variants are nonfunctional with nan log-ratio
    cens = df[df["censored"]]
    assert len(cens) == 3 and not cens["functional"].any()
    assert cens["log10_ratio"].isna().all()
    assert int(df["functional"].sum()) == 10
