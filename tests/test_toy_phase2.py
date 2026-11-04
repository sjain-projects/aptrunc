"""Phase 2 - invariants on toy sequences (made-up, fixed seeds; NOT benchmark parents).

Consolidated assertions for every property the method relies on: TVD bounds, identity,
MFE point-mass values, partner-distribution normalization, index preservation, DNA params
loaded, the knee on straight-line vs L-shaped frontiers, and Pareto dominance. No outcome
labels; no benchmark sequences.
"""
import numpy as np
import pytest

from aptrunc import fold as fold_mod
from aptrunc import score, select
from aptrunc.generate import generate_terminal, retained_indices

SEED = 20261101
MIN_LEN = 15


def _toy_dna(rng, lo=22, hi=30):
    n = int(rng.integers(lo, hi + 1))
    return "".join(rng.choice(list("ACGT"), size=n))


def _toys(k=5):
    rng = np.random.default_rng(SEED)
    return [_toy_dna(rng) for _ in range(k)]


def test_dna_params_loaded():
    assert fold_mod.assert_dna_params_loaded() is True


def test_tvd_and_D_in_unit_interval_and_identity():
    for seq in _toys():
        pf = fold_mod.fold(seq, "DNA")
        n = len(seq)
        # identity: parent vs itself -> D = 0
        full = np.arange(n)
        tvd0, d0 = score.score_ensemble(pf, pf, full)
        assert abs(d0) < 1e-9 and np.allclose(tvd0, 0.0, atol=1e-9)
        # a few random terminal candidates: TVD and D in [0,1]
        cand = generate_terminal(n, MIN_LEN)
        for _, r in cand.sample(min(5, len(cand)), random_state=0).iterrows():
            ridx = retained_indices(int(r["start"]), int(r["end"]))
            res = score.score_candidate(pf, seq, ridx, "DNA")
            assert -1e-12 <= res["D_ensemble"] <= 1 + 1e-9
            assert -1e-12 <= res["D_mfe"] <= 1 + 1e-9
            tv = res["tvd_ensemble"]
            assert (tv >= -1e-12).all() and (tv <= 1 + 1e-9).all()


def test_mfe_per_position_is_zero_or_one():
    for seq in _toys():
        pf = fold_mod.fold(seq, "DNA")
        n = len(seq)
        cand = generate_terminal(n, MIN_LEN)
        r = cand.iloc[len(cand) // 2]
        ridx = retained_indices(int(r["start"]), int(r["end"]))
        cf = score.fold_candidate(seq, ridx, "DNA")
        tvd_i, _ = score.score_mfe(pf, cf, ridx)
        nearest = np.minimum(np.abs(tvd_i - 0.0), np.abs(tvd_i - 1.0))
        assert (nearest < 1e-9).all()        # every position is exactly 0 or 1


def test_partner_distributions_sum_to_one():
    for seq in _toys():
        pf = fold_mod.fold(seq, "DNA")
        # each position: sum_j P(i,j) + P(unpaired) = 1
        total = pf.bpp.sum(axis=1) + pf.p_unpaired
        assert np.allclose(total, 1.0, atol=1e-6)


def test_index_preservation_after_deletion():
    # deletion never renumbers: retained parent indices are exactly [a, n-b)
    n = 30
    for a, b in [(0, 0), (5, 0), (0, 7), (4, 6)]:
        ridx = retained_indices(a + 1, n - b)
        assert list(ridx) == list(range(a, n - b))


def test_knee_straight_line_has_no_unique_knee():
    L = np.array([0.0, 0.5, 1.0])
    D = np.array([0.0, 0.5, 1.0])            # collinear frontier
    info = select.knee_max_chord(L, D)
    assert info["has_knee"] is False
    assert info["prominence"] < 1e-6
    lead = select.choose_leading(L, D)
    assert lead["leading_kind"] == "fallback_compromise"   # "no unique knee" fallback


def test_knee_L_shaped_lands_at_corner():
    # knee convention: bulge toward the utopia corner (L=1, D=0). Frontier runs
    # (0,0) -> (1,1) with the elbow dipping toward utopia at index 1.
    L = np.array([0.0, 0.8, 1.0])
    D = np.array([0.0, 0.1, 1.0])
    info = select.knee_max_chord(L, D)
    assert info["has_knee"] is True
    assert info["knee_pos"] == 1
    assert info["prominence"] > 0.1
    assert select.choose_leading(L, D)["leading_kind"] == "knee"


def test_pareto_dominance_handbuilt():
    L = np.array([0.2, 0.5, 0.5, 0.8])
    D = np.array([0.1, 0.5, 0.2, 0.3])
    mask = select.pareto_mask(L, D)
    # (0.5,0.5) is dominated by (0.5,0.2); the other three are non-dominated
    assert list(mask) == [True, False, True, True]
