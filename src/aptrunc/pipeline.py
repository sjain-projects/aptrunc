"""Shared label-free pipeline seam (CONTEXT 5.1-5.5).

Every config read for folding/candidate-generation/scoring/selection lives here,
so cli.py, evaluate.py, figures, report, and the app all behave identically and
so config wiring is testable in one place. Uses NO outcome labels.
"""

from __future__ import annotations

import numpy as np

from .fold import fold, FoldResult
from .generate import generate_terminal, retained_indices
from . import score, select


def generate_candidates(cfg, n: int):
    """Candidate DataFrame per config. Reads candidates.min_length, step_nt and
    include_internal_deletions (internal generation is exploratory/unimplemented;
    enabling it raises, which keeps the flag behaviorally wired)."""
    if cfg.candidates.include_internal_deletions:
        raise NotImplementedError(
            "candidates.include_internal_deletions is exploratory and not "
            "implemented; the scorer supports internal deletions but the "
            "generator does not. Set it to false."
        )
    cand = generate_terminal(n, cfg.candidates.min_length)
    step = cfg.candidates.step_nt
    if step != 1:
        cand = cand[(cand["a"] % step == 0) & (cand["b"] % step == 0)].reset_index(
            drop=True
        )
    return cand


def _fold_one(args):
    """Top-level (picklable) worker: fold one candidate subsequence."""
    sub, kind, temp, salt, cache_dir = args
    return fold(sub, kind, temp, salt, cache_dir=cache_dir)


def score_all_candidates(
    cfg, seq: str, progress: bool = False, n_workers=None, cache_dir=None
):
    """Fold the parent and every candidate; return (parent_fold, cand_df) with
    D_ensemble and D_mfe columns. Reads folding.kind_default/temperature_C/salt.
    n_workers>1 folds candidates in parallel (byte-identical to serial); cache_dir
    enables the on-disk fold cache. Both default to the config values."""
    import sys

    kind = cfg.folding.kind_default
    temp = cfg.folding.temperature_C
    salt = cfg.folding.salt_molar
    n_workers = cfg.folding.n_workers if n_workers is None else n_workers
    cache_dir = cfg.folding.cache_dir if cache_dir is None else cache_dir

    cand = generate_candidates(cfg, len(seq))
    pf = fold(seq, kind, temp, salt, cache_dir=cache_dir)
    s = cand["start"].to_numpy()
    e = cand["end"].to_numpy()
    n = len(cand)
    ridxs = [retained_indices(int(s[i]), int(e[i])) for i in range(n)]
    subs = ["".join(seq[j] for j in r) for r in ridxs]
    args = [(subs[i], kind, temp, salt, cache_dir) for i in range(n)]

    if n_workers and n_workers > 1 and n > 1:
        import multiprocessing as mp

        with mp.get_context("spawn").Pool(n_workers) as pool:
            cand_folds = pool.map(_fold_one, args)
    else:
        cand_folds = []
        step = max(1, n // 10)
        for i in range(n):
            cand_folds.append(_fold_one(args[i]))
            if progress and (i % step == 0 or i == n - 1):
                pct = int(100 * (i + 1) / n)
                print(
                    f"\r  folding+scoring candidates: {pct:3d}% ({i + 1}/{n})",
                    end="" if i != n - 1 else "\n",
                    file=sys.stderr,
                    flush=True,
                )

    d_ens = np.empty(n)
    d_mfe = np.empty(n)
    for i in range(n):
        _, d_ens[i] = score.score_ensemble(pf, cand_folds[i], ridxs[i])
        _, d_mfe[i] = score.score_mfe(pf, cand_folds[i], ridxs[i])
    cand = cand.copy()
    cand["D_ensemble"] = d_ens
    cand["D_mfe"] = d_mfe
    return pf, cand


def rank_candidates(cfg, cand, tier, udist) -> np.ndarray:
    """1-based ranks: tier asc, utopia_dist asc, then config tie-break
    (selection.tie_break, e.g. length_reduction desc then start asc)."""
    keys = []
    for name in reversed(cfg.selection.tie_break):
        arr = cand[name].to_numpy(float)
        if name in ("length_reduction", "length"):
            arr = -arr  # higher reduction / longer kept first
        keys.append(arr)
    keys.append(np.asarray(udist, float))
    keys.append(np.asarray(tier, float))
    order = np.lexsort(keys)
    ranks = np.empty(len(order), int)
    ranks[order] = np.arange(1, len(order) + 1)
    return ranks


def build_shortlist(cfg, cand, col, analysis) -> list:
    """Human-facing shortlist: by rank, de-duplicated for display within 1 nt at
    both ends, always including the leading candidate. Shared by cli/report/app
    so they never diverge (CONTEXT 5.5)."""
    ranks = analysis["ranks"]
    leading_global = analysis["leading_global"]
    starts = cand["start"].to_numpy()
    ends = cand["end"].to_numpy()
    picked: list[int] = []
    for gi in np.argsort(ranks):
        s, e = int(starts[gi]), int(ends[gi])
        if any(
            abs(s - int(starts[p])) <= 1 and abs(e - int(ends[p])) <= 1 for p in picked
        ):
            continue
        picked.append(int(gi))
        if len(picked) >= cfg.selection.shortlist_size:
            break
    if leading_global not in picked:
        picked = [leading_global] + picked[: cfg.selection.shortlist_size - 1]

    rows = []
    for gi in picked:
        r = cand.iloc[gi]
        rows.append(
            {
                "a": int(r["a"]),
                "b": int(r["b"]),
                "start": int(r["start"]),
                "end": int(r["end"]),
                "length": int(r["length"]),
                "length_reduction": round(float(r["length_reduction"]), 4),
                "D_raw": round(float(r[col]), 6),
                "D_norm": round(float(analysis["D_norm"][gi]), 6),
                "tier": int(analysis["tier"][gi]),
                "rank": int(ranks[gi]),
                "on_frontier": bool(analysis["mask"][gi]),
                "is_leading": bool(gi == leading_global),
            }
        )
    return rows


def boundary_diagnostic(cfg, tvd_i) -> float:
    """Boundary-localized disruption using disruption.boundary_window_nt
    (diagnostic only, CONTEXT 5.4)."""
    return score.boundary_disruption(tvd_i, cfg.disruption.boundary_window_nt)


def analyze_method(cfg, cand, col: str) -> dict:
    """Normalize axes, Pareto frontier + tiers, knee/fallback leader, ranks.
    Reads selection.normalization, knee_prominence_threshold, tie_break."""
    L, Dn = select.normalize_axes(
        cand["length_reduction"].to_numpy(),
        cand[col].to_numpy(),
        cfg.selection.normalization,
    )
    tier = select.non_dominated_sort(L, Dn)
    mask = select.pareto_mask(L, Dn)
    udist = select.utopia_distance(L, Dn)
    fidx = np.where(mask)[0]
    lead = select.choose_leading(
        L[fidx], Dn[fidx], threshold=cfg.selection.knee_prominence_threshold
    )
    leading_global = int(fidx[lead["leading_pos"]])
    ranks = rank_candidates(cfg, cand, tier, udist)
    return {
        "L_scaled": L,
        "D_norm": Dn,
        "tier": tier,
        "mask": mask,
        "udist": udist,
        "lead": lead,
        "leading_global": leading_global,
        "ranks": ranks,
    }
