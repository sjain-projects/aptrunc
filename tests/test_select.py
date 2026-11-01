"""M4 tests for selection logic (CONTEXT 5.5). Pure-function tests on hand-built
point sets with known frontiers and knees."""
import numpy as np

from aptrunc import select


def _naive_pareto(L, D):
    """Obviously-correct O(n^2) non-dominated mask, for cross-checking."""
    n = len(L)
    keep = np.ones(n, bool)
    for j in range(n):
        for i in range(n):
            if i == j:
                continue
            if L[i] >= L[j] and D[i] <= D[j] and (L[i] > L[j] or D[i] < D[j]):
                keep[j] = False
                break
    return keep


def test_pareto_matches_naive_random():
    rng = np.random.default_rng(3)
    for _ in range(50):
        n = int(rng.integers(5, 40))
        L = rng.random(n)
        D = rng.random(n)
        assert np.array_equal(select.pareto_mask(L, D), _naive_pareto(L, D))


def test_pareto_keeps_duplicates():
    # two identical points do not dominate each other -> both on the frontier
    L = np.array([0.5, 0.5, 0.2])
    D = np.array([0.3, 0.3, 0.9])
    m = select.pareto_mask(L, D)
    assert m[0] and m[1]        # the duplicates
    assert not m[2]             # dominated by either duplicate


def test_tiers_partition_all_points():
    rng = np.random.default_rng(5)
    L = rng.random(30)
    D = rng.random(30)
    tier = select.non_dominated_sort(L, D)
    assert (tier >= 0).all()
    assert set(tier.tolist()) == set(range(tier.max() + 1))
    # tier 0 is exactly the Pareto frontier
    assert np.array_equal(tier == 0, select.pareto_mask(L, D))


def test_L_shaped_frontier_has_knee_at_corner():
    L = np.array([0.0, 0.90, 0.92, 0.95, 1.0])
    D = np.array([0.0, 0.05, 0.50, 0.80, 1.0])
    info = select.knee_max_chord(L, D)
    assert info["has_knee"]
    assert info["knee_pos"] == 1            # the (0.90, 0.05) elbow
    assert 0.0 < info["prominence"] <= 1.0
    # recompute prominence independently: d_max / chord_length
    assert abs(info["prominence"] - info["d_max"] / info["chord_length"]) < 1e-12


def test_straight_frontier_has_no_unique_knee():
    L = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    D = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    info = select.knee_max_chord(L, D)
    assert not info["has_knee"]
    assert "straight" in info["reason"] or "concave" in info["reason"]


def test_fewer_than_three_points_no_knee():
    info = select.knee_max_chord(np.array([0.0, 1.0]), np.array([0.0, 1.0]))
    assert not info["has_knee"]
    assert "< 3" in info["reason"]


def test_choose_leading_knee_vs_fallback():
    # L-shaped -> leading is the knee
    L = np.array([0.0, 0.90, 0.92, 0.95, 1.0])
    D = np.array([0.0, 0.05, 0.50, 0.80, 1.0])
    lead = select.choose_leading(L, D)
    assert lead["leading_kind"] == "knee"
    assert lead["leading_pos"] == 1

    # straight -> fallback = closest to utopia (1,0), labeled, not a knee
    Ls = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    Ds = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    lead2 = select.choose_leading(Ls, Ds)
    assert lead2["leading_kind"] == "fallback_compromise"
    assert lead2["leading_pos"] == int(np.argmin(select.utopia_distance(Ls, Ds)))
    assert lead2["leading_pos"] == 2        # (0.5,0.5) is closest to (1,0)


def test_normalize_axes_handles_zero_range():
    L = np.array([0.1, 0.2, 0.3])
    D = np.array([0.4, 0.4, 0.4])           # all equal -> zero range
    Ls, Dn = select.normalize_axes(L, D, "minmax")
    assert np.isfinite(Dn).all()
    assert np.allclose(Dn, 0.0)
    assert abs(Ls.max() - 1.0) < 1e-12


def test_null_prominence_distribution_runs():
    vals = select.null_prominence_distribution(n_frontier_like=12, n_sims=200, seed=1)
    assert len(vals) == 200
    assert (vals >= 0).all()
