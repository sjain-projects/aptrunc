"""M3: disruption measure -- the core contribution (CONTEXT 5.4).

For each retained parent position i we form a probability distribution over
categories {unpaired} U {paired with retained position j} U {DELETED}, where
DELETED lumps parent pairing mass to positions that the candidate removed. The
candidate, folded on its own, gives a matching distribution (its DELETED mass is
always 0). The disruption at i is the total variation distance (TVD) between the
two distributions; D(C) is the mean over retained positions. Both distributions
are proper, so TVD and D lie in [0, 1] by construction.

The SAME core (`_tvd_core`) computes both scores:
  - ensemble: feed the partition-function bpp matrices.
  - MFE baseline: feed one-hot matrices built from the single MFE structure.
This identity is the fairness argument between the two methods, and it is tested.
"""
from __future__ import annotations

import numpy as np

from .fold import FoldResult, fold


def _tvd_core(parent_bpp: np.ndarray, cand_bpp: np.ndarray,
              retained_idx: np.ndarray) -> np.ndarray:
    """Per-position TVD for retained positions. Vectorized (CONTEXT 5.4).

    parent_bpp : n x n symmetric (parent), cand_bpp : m x m (candidate folded on
    its own, columns in the same order as retained_idx), retained_idx : sorted
    0-based parent indices kept (len m). Works for ensemble bpp and for one-hot
    MFE matrices -- that shared path is deliberate.
    """
    Pp = parent_bpp
    ridx = np.asarray(retained_idx)
    up = np.clip(1.0 - Pp.sum(axis=1), 0.0, None)          # n: parent unpaired
    Pp_sub = Pp[np.ix_(ridx, ridx)]                         # m x m retained block
    row_all = Pp[ridx].sum(axis=1)                          # m: mass to ALL
    row_ret = Pp_sub.sum(axis=1)                            # m: mass to retained
    deleted = np.clip(row_all - row_ret, 0.0, None)         # m: mass to deleted
    Pc = cand_bpp                                           # m x m
    uc = np.clip(1.0 - Pc.sum(axis=1), 0.0, None)           # m: candidate unpaired
    tvd_i = 0.5 * (np.abs(up[ridx] - uc)
                   + np.abs(Pp_sub - Pc).sum(axis=1)
                   + deleted)
    return tvd_i


def _onehot_bpp(fr: FoldResult) -> np.ndarray:
    """n x n one-hot matrix from the single MFE structure: 1 where i pairs j."""
    n = fr.n
    B = np.zeros((n, n))
    pt = fr.pair_table
    idx = np.where(pt >= 0)[0]
    B[idx, pt[idx]] = 1.0
    return B


def fold_candidate(parent_seq: str, retained_idx: np.ndarray, kind: str = "DNA",
                   temperature: float = 37.0, salt=None) -> FoldResult:
    """Fold the candidate defined by retained_idx, folded ON ITS OWN. For a
    terminal deletion this is a contiguous substring; for an internal deletion
    the retained pieces are concatenated (models the ligated shorter construct)."""
    sub = "".join(parent_seq[i] for i in np.asarray(retained_idx))
    return fold(sub, kind, temperature, salt)


def score_ensemble(parent_fold: FoldResult, cand_fold: FoldResult,
                   retained_idx: np.ndarray):
    """Ensemble disruption. Returns (tvd_i array, D = mean)."""
    tvd_i = _tvd_core(parent_fold.bpp, cand_fold.bpp, retained_idx)
    return tvd_i, float(tvd_i.mean())


def score_mfe(parent_fold: FoldResult, cand_fold: FoldResult,
              retained_idx: np.ndarray):
    """MFE-equivalent disruption as the degenerate (one-hot) case of the SAME
    core. Returns (tvd_i array, D = mean) = fraction of retained positions whose
    single MFE state changed."""
    tvd_i = _tvd_core(_onehot_bpp(parent_fold), _onehot_bpp(cand_fold), retained_idx)
    return tvd_i, float(tvd_i.mean())


def score_mfe_direct(parent_fold: FoldResult, cand_fold: FoldResult,
                     retained_idx: np.ndarray) -> float:
    """Independent special-case MFE score: fraction of retained positions whose
    single MFE pairing state differs between parent and candidate. Parent state
    is its partner's parent index (if retained), DELETED (if partner removed,
    always counts as changed), or unpaired. Used only to test the identity with
    `score_mfe`; NOT used in the pipeline."""
    ridx = np.asarray(retained_idx)
    m = len(ridx)
    pos_of = {int(p): k for k, p in enumerate(ridx)}
    ppt = parent_fold.pair_table
    cpt = cand_fold.pair_table
    changed = 0
    for k, p in enumerate(ridx):
        pj = int(ppt[p])
        if pj < 0:
            pstate = ("unp",)
        elif pj in pos_of:
            pstate = ("pair", pj)              # partner retained -> parent index
        else:
            pstate = ("deleted",)
        cj = int(cpt[k])
        cstate = ("unp",) if cj < 0 else ("pair", int(ridx[cj]))
        if pstate != cstate:
            changed += 1
    return changed / m


# ---- secondary diagnostics (report only, NOT part of the primary score, 5.4) --

def boundary_disruption(tvd_i: np.ndarray, k: int) -> float:
    """Mean TVD within k positions of each terminal cut site (first k and last
    k retained positions). Diagnostic only."""
    if k <= 0 or len(tvd_i) == 0:
        return float("nan")
    k = min(k, len(tvd_i))
    return float(np.concatenate([tvd_i[:k], tvd_i[-k:]]).mean())


def mean_entropy_change(parent_fold: FoldResult, cand_fold: FoldResult,
                        retained_idx: np.ndarray) -> float:
    """Candidate minus parent mean positional entropy over retained positions.
    Diagnostic only."""
    ridx = np.asarray(retained_idx)
    return float(cand_fold.positional_entropy.mean()
                 - parent_fold.positional_entropy[ridx].mean())


def score_candidate(parent_fold: FoldResult, parent_seq: str,
                    retained_idx: np.ndarray, kind: str = "DNA",
                    temperature: float = 37.0, salt=None) -> dict:
    """End-to-end: fold the candidate and score it both ways. Returns a dict
    with D_ensemble, D_mfe, the per-position ensemble TVD, and the candidate
    fold (so callers can reuse diagnostics)."""
    cand_fold = fold_candidate(parent_seq, retained_idx, kind, temperature, salt)
    tvd_ens, d_ens = score_ensemble(parent_fold, cand_fold, retained_idx)
    _, d_mfe = score_mfe(parent_fold, cand_fold, retained_idx)
    return {
        "D_ensemble": d_ens,
        "D_mfe": d_mfe,
        "tvd_ensemble": tvd_ens,
        "cand_fold": cand_fold,
    }
