"""M7 tests for ranking baselines (CONTEXT 5.7). Synthetic/toy only."""

import numpy as np

from aptrunc import baselines
from aptrunc.generate import generate_terminal
from aptrunc.fold import fold


def test_ranks_are_permutation():
    cand = generate_terminal(30, 15)
    r = baselines.rank_baseline("length_only", cand)
    assert sorted(r.tolist()) == list(range(1, len(cand) + 1))


def test_length_only_shortest_first():
    cand = generate_terminal(30, 15)
    r = baselines.rank_baseline("length_only", cand)
    best = int(np.argmin(r))  # rank 1
    assert cand["length"].iloc[best] == cand["length"].min()


def test_primer_first_prefers_removing_primers():
    n = 30
    cand = generate_terminal(n, 15)
    p5, p3 = 5, 25
    r = baselines.rank_baseline(
        "primer_first", cand, primer_5p_end=p5, primer_3p_start=p3
    )
    start = cand["start"].to_numpy()
    end = cand["end"].to_numpy()
    removed = (start > p5).astype(int) + (end < p3).astype(int)
    both = r[removed == 2]
    none = r[removed == 0]
    if len(both) and len(none):
        assert both.max() < none.min()  # all 2-primer-removers rank above 0


def test_trim_unpaired_termini_prefers_unpaired_cuts():
    toy = "AAAAGGGGGAAACCCCCAAAA"  # tails 1-4 & 18-21 unpaired, stem 5-17
    pf = fold(toy, "DNA")
    cand = generate_terminal(len(toy), 15)
    r = baselines.rank_baseline("trim_unpaired_termini", cand, parent_fold=pf)

    # Trim only the 5' A tail (a=4,b=0, all removed nts unpaired) should rank
    # above cutting into the stem (a=6,b=0; a=7 would be length 14 < min_length).
    def rank_of(a, b):
        row = cand[(cand["a"] == a) & (cand["b"] == b)]
        assert len(row) == 1, f"candidate a={a},b={b} not in set"
        return int(r[row.index[0]])

    assert rank_of(4, 0) < rank_of(6, 0)


def test_random_is_seed_deterministic():
    cand = generate_terminal(30, 15)
    r1 = baselines.rank_baseline("random", cand, seed=42)
    r2 = baselines.rank_baseline("random", cand, seed=42)
    assert np.array_equal(r1, r2)
