"""M4: selection logic (CONTEXT 5.5).

Axes: x = length_reduction (maximize), y = D disruption (minimize). We normalize
D WITHIN this parent's candidate set and scale length_reduction by its max, so
both axes are in [0, 1] before any chord geometry. We then take the Pareto
frontier (non-dominated: higher-or-equal L and lower-or-equal D), sort the whole
set into non-dominated tiers, and locate the knee by the MAXIMUM CHORD-DISTANCE
rule (NOT curvature). If there is no unique knee we fall back to the
closest-to-utopia candidate, explicitly labeled as a compromise, not a knee.

All functions here are pure (numpy in, numbers/arrays out) so they can be tested
against hand-built point sets with known answers.
"""

from __future__ import annotations

import numpy as np


def normalize_axes(length_reduction, d_raw, method: str = "minmax"):
    """Scale length_reduction by its max and normalize D within the set.
    Returns (L_scaled, D_norm), both intended to land in [0, 1]. Zero-range
    cases (all D equal, or all L zero) are handled, not divided by (CONTEXT 10.6).
    """
    L = np.asarray(length_reduction, dtype=float)
    D = np.asarray(d_raw, dtype=float)

    lmax = L.max() if L.size and L.max() > 0 else 1.0
    L_scaled = L / lmax

    if method == "minmax":
        lo, hi = D.min(), D.max()
        D_norm = np.zeros_like(D) if (hi - lo) <= 1e-15 else (D - lo) / (hi - lo)
    elif method == "zscore":
        mu, sd = D.mean(), D.std()
        D_norm = np.zeros_like(D) if sd <= 1e-15 else (D - mu) / sd
    else:
        raise ValueError("method must be 'minmax' or 'zscore'")
    return L_scaled, D_norm


def pareto_mask(L, D) -> np.ndarray:
    """Boolean mask of non-dominated points. Maximize L, minimize D. Point i
    dominates j if L_i >= L_j and D_i <= D_j with at least one strict. Exact
    duplicates do not dominate each other, so tied points are all kept."""
    L = np.asarray(L, dtype=float)
    D = np.asarray(D, dtype=float)
    Lge = L[:, None] >= L[None, :]  # Lge[i,j]: L_i >= L_j
    Dle = D[:, None] <= D[None, :]  # Dle[i,j]: D_i <= D_j
    strict = (L[:, None] > L[None, :]) | (D[:, None] < D[None, :])
    dominates = Lge & Dle & strict  # dominates[i,j]: i dominates j
    dominated = dominates.any(axis=0)
    return ~dominated


def non_dominated_sort(L, D) -> np.ndarray:
    """Tier index per point: tier 0 = frontier, remove, tier 1 = next frontier,
    and so on. Every point gets exactly one tier."""
    L = np.asarray(L, dtype=float)
    D = np.asarray(D, dtype=float)
    n = len(L)
    tier = np.full(n, -1, dtype=int)
    remaining = np.ones(n, dtype=bool)
    t = 0
    while remaining.any():
        idx = np.where(remaining)[0]
        m = pareto_mask(L[idx], D[idx])
        front = idx[m]
        tier[front] = t
        remaining[front] = False
        t += 1
    return tier


def utopia_distance(L_scaled, D_norm) -> np.ndarray:
    """Euclidean distance to the utopia point (L=1, D=0) in normalized space."""
    L_scaled = np.asarray(L_scaled, dtype=float)
    D_norm = np.asarray(D_norm, dtype=float)
    return np.hypot(1.0 - L_scaled, D_norm - 0.0)


def knee_max_chord(L_scaled, D_norm) -> dict:
    """Maximum chord-distance knee on a frontier (CONTEXT 5.5).

    Inputs are the frontier points' normalized coordinates. Returns a dict with:
      has_knee, knee_pos (index INTO THE INPUT ARRAYS) or None,
      prominence (d_max / chord_length, always reported), d_max, chord_length,
      reason (when no knee).
    No knee if < 3 points or d_max <= 0 (straight/concave frontier).
    """
    x = np.asarray(L_scaled, dtype=float)
    y = np.asarray(D_norm, dtype=float)
    order = np.argsort(x, kind="stable")
    xs, ys = x[order], y[order]
    n = len(xs)
    if n < 3:
        return {
            "has_knee": False,
            "knee_pos": None,
            "prominence": 0.0,
            "d_max": 0.0,
            "chord_length": 0.0,
            "reason": "frontier has < 3 points",
        }

    x0, y0, x1, y1 = xs[0], ys[0], xs[-1], ys[-1]
    chord_length = float(np.hypot(x1 - x0, y1 - y0))
    if chord_length <= 1e-15:
        return {
            "has_knee": False,
            "knee_pos": None,
            "prominence": 0.0,
            "d_max": 0.0,
            "chord_length": 0.0,
            "reason": "degenerate chord",
        }

    # signed perpendicular distance to the directed chord P0->P1
    d = ((x1 - x0) * (ys - y0) - (y1 - y0) * (xs - x0)) / chord_length
    # orient so the utopia side (1, 0) is positive
    d_utopia = ((x1 - x0) * (0.0 - y0) - (y1 - y0) * (1.0 - x0)) / chord_length
    sign = 1.0 if d_utopia >= 0 else -1.0
    d_signed = d * sign

    d_max = float(d_signed.max())
    if d_max <= 1e-12:
        return {
            "has_knee": False,
            "knee_pos": None,
            "prominence": 0.0,
            "d_max": d_max,
            "chord_length": chord_length,
            "reason": "frontier is straight or concave (no positive knee)",
        }

    knee_local = int(np.argmax(d_signed))
    knee_pos = int(order[knee_local])
    return {
        "has_knee": True,
        "knee_pos": knee_pos,
        "prominence": float(d_max / chord_length),
        "d_max": d_max,
        "chord_length": chord_length,
        "reason": "",
    }


def choose_leading(L_scaled, D_norm, threshold=None) -> dict:
    """Pick the leading candidate on a frontier. If a unique knee exists, that is
    the leader. Otherwise the leader is the closest-to-utopia point, labeled
    `fallback_compromise` -- a compromise rule, NOT knee detection (CONTEXT 5.5).
    `leading_pos` indexes into the input (frontier) arrays.

    `threshold` (knee_prominence_threshold): when None, no binary call is made
    and `clear_knee` is None (prominence is still reported). When a number, a
    binary `clear_knee` = (has_knee and prominence >= threshold) is added.
    """
    info = knee_max_chord(L_scaled, D_norm)
    if info["has_knee"]:
        out = {"leading_kind": "knee", "leading_pos": info["knee_pos"]}
    else:
        dist = utopia_distance(L_scaled, D_norm)
        out = {
            "leading_kind": "fallback_compromise",
            "leading_pos": int(np.argmin(dist)),
        }
    out.update(info)
    out["clear_knee"] = (
        None
        if threshold is None
        else bool(info["has_knee"] and info["prominence"] >= threshold)
    )
    return out


def null_prominence_distribution(
    n_frontier_like: int, n_sims: int, seed: int
) -> np.ndarray:
    """Prominence values from random monotone frontier-like curves. For deriving
    a prominence null distribution INDEPENDENT of outcome labels (CONTEXT 5.5);
    never used to tune on benchmark results. Returns an array of prominences."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_sims):
        # x asc, y asc -> every point is non-dominated (maximize x, minimize y),
        # so the monotone curve is itself a frontier; take its knee directly.
        x = np.sort(rng.random(n_frontier_like))
        y = np.sort(rng.random(n_frontier_like))
        info = knee_max_chord(x, y)
        out.append(info["prominence"])
    return np.asarray(out)
