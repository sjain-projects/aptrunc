"""M7 (extra): simple ranking baselines (CONTEXT 5.7).

All PROPOSED and OFF by default in config.yaml until the authors approve. Each
baseline produces a per-candidate score where HIGHER = ranked earlier; use
`ranks_from_score` to turn a score into 1-based ranks with deterministic ties.
These are alternative rankings to compare against the ensemble/MFE selection;
they are not part of the primary method.
"""
from __future__ import annotations

import numpy as np

from .fold import FoldResult


def ranks_from_score(score, length_reduction, start) -> np.ndarray:
    """1-based ranks from a preference score (higher = better). Deterministic
    tie-break: higher length_reduction, then lower start (CONTEXT trap 9)."""
    score = np.asarray(score, float)
    lr = np.asarray(length_reduction, float)
    st = np.asarray(start, float)
    # lexsort: last key is primary. We want score desc, lr desc, start asc.
    order = np.lexsort((st, -lr, -score))
    ranks = np.empty(len(order), int)
    ranks[order] = np.arange(1, len(order) + 1)
    return ranks


def score_length_only(cand) -> np.ndarray:
    """Shortest first: prefer larger length reduction."""
    return cand["length_reduction"].to_numpy(float)


def score_primer_first(cand, primer_5p_end, primer_3p_start, n) -> np.ndarray:
    """Prefer candidates that remove annotated primer regions. A candidate
    removes the 5' primer if it keeps nothing of 1..primer_5p_end (start >
    primer_5p_end); removes the 3' primer if end < primer_3p_start. Score =
    number of primer regions fully removed (0,1,2), tie-broken by reduction."""
    start = cand["start"].to_numpy(int)
    end = cand["end"].to_numpy(int)
    removed = np.zeros(len(cand), float)
    if primer_5p_end:
        removed += (start > int(primer_5p_end)).astype(float)
    if primer_3p_start:
        removed += (end < int(primer_3p_start)).astype(float)
    # +small reduction term keeps it a single score (ties handled downstream too)
    return removed + 1e-3 * cand["length_reduction"].to_numpy(float)


def score_trim_unpaired_termini(cand, parent_fold: FoldResult) -> np.ndarray:
    """Prefer cuts that remove only terminal nucleotides that are UNPAIRED in the
    parent MFE structure. Score = fraction of removed positions that were
    unpaired (higher = safer trim)."""
    n = parent_fold.n
    unpaired = (parent_fold.pair_table < 0)  # 0-based
    a = cand["a"].to_numpy(int)
    b = cand["b"].to_numpy(int)
    scores = np.empty(len(cand), float)
    for i in range(len(cand)):
        removed = list(range(0, a[i])) + list(range(n - b[i], n))
        if not removed:
            scores[i] = 0.0
        else:
            scores[i] = float(np.mean([unpaired[p] for p in removed]))
    return scores


def score_random(cand, seed) -> np.ndarray:
    """Random preference (seeded, reproducible)."""
    rng = np.random.default_rng(seed)
    return rng.random(len(cand))


def rank_baseline(name, cand, parent_fold=None, primer_5p_end=None,
                  primer_3p_start=None, seed=0) -> np.ndarray:
    """Dispatch: return 1-based ranks for the named baseline."""
    n = parent_fold.n if parent_fold is not None else int(cand["length"].max() + cand["a"].max() + cand["b"].max())
    if name == "length_only":
        s = score_length_only(cand)
    elif name == "primer_first":
        s = score_primer_first(cand, primer_5p_end, primer_3p_start, n)
    elif name == "trim_unpaired_termini":
        if parent_fold is None:
            raise ValueError("trim_unpaired_termini needs parent_fold")
        s = score_trim_unpaired_termini(cand, parent_fold)
    elif name == "random":
        s = score_random(cand, seed)
    else:
        raise ValueError(f"unknown baseline {name!r}")
    return ranks_from_score(s, cand["length_reduction"].to_numpy(float),
                            cand["start"].to_numpy(int))
