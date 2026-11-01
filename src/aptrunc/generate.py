"""M1: candidate generation (CONTEXT 5.2).

A terminal-truncation candidate is defined by how many nucleotides are removed
from each end of the parent: `a` from the 5' end, `b` from the 3' end. Deletion
NEVER renumbers -- every retained nucleotide keeps its original parent index
(CONTEXT Section 4). So a terminal candidate is fully described by (a, b), or
equivalently by the 1-based inclusive parent interval [start, end].

Relations (1-based): start = a + 1, end = N - b, length = N - a - b.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def to_zero_based(start: int, end: int) -> tuple[int, int]:
    """Convert a 1-based inclusive parent interval [start, end] to a 0-based
    Python slice (lo, hi) so that seq[lo:hi] is the retained subsequence.

    Papers state positions 1-based inclusive ("6-80" = nt 6 through 80). Python
    slices are 0-based half-open. This is THE off-by-one boundary of the whole
    project, so it lives in exactly one tested place and everything converts
    through it.
    """
    if start < 1:
        raise ValueError(f"start must be >= 1 (1-based), got {start}")
    if end < start:
        raise ValueError(f"end must be >= start, got start={start}, end={end}")
    return start - 1, end


def retained_indices(start: int, end: int) -> np.ndarray:
    """0-based parent indices retained by the 1-based interval [start, end].

    For a terminal candidate this is a contiguous range; the scorer accepts any
    sorted index array (CONTEXT 5.4 generalization), so internal deletions and
    substitutions reuse the same machinery without renumbering.
    """
    lo, hi = to_zero_based(start, end)
    return np.arange(lo, hi)


def count_terminal_candidates(n: int, min_length: int) -> int:
    """Closed-form count of terminal candidates: number of (a, b) with
    a >= 0, b >= 0, a + b <= n - min_length, excluding the parent (0, 0)."""
    m = n - min_length
    if m < 0:
        return 0
    return (m + 1) * (m + 2) // 2 - 1


def generate_terminal(n: int, min_length: int) -> pd.DataFrame:
    """All terminal-deletion candidates for a parent of length `n`.

    Columns: a, b, start, end, length, length_reduction = (n - length) / n.
    Excludes the parent itself (a = b = 0): the parent is the reference, not a
    candidate (CONTEXT Section 4). 1-nt increments.
    """
    if n < 1:
        raise ValueError("n must be >= 1")
    if min_length < 1:
        raise ValueError("min_length must be >= 1")

    rows = []
    for a in range(0, n - min_length + 1):
        for b in range(0, n - min_length - a + 1):
            if a == 0 and b == 0:
                continue  # the parent is the reference, never a candidate
            length = n - a - b
            start = a + 1
            end = n - b
            rows.append((a, b, start, end, length, (n - length) / n))

    df = pd.DataFrame(
        rows, columns=["a", "b", "start", "end", "length", "length_reduction"]
    )
    return df.reset_index(drop=True)
