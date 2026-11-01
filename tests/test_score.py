"""M3 tests for the disruption measure (CONTEXT 5.4).

Includes the three checks the author flagged as most important:
  - point-mass identity (score_mfe via one-hot core == independent direct code)
  - stem-loop test (trimming A tails scores far below cutting into the stem)
  - (brute-force cross-check lives in test_bruteforce_crosscheck.py)
"""

import numpy as np
import pytest

from aptrunc.fold import fold
from aptrunc.generate import retained_indices
from aptrunc import score

TOY = "AAAAGGGGGAAACCCCCAAAA"
RNG = np.random.default_rng(20261031)


def _rand_seq(n):
    return "".join(RNG.choice(list("ACGT"), n))


def test_parent_vs_itself_zero():
    # CONTEXT 5.4 req 1: D(parent vs itself) = 0, ensemble and MFE
    pf = fold(TOY, "DNA")
    ridx = np.arange(len(TOY))
    _, de = score.score_ensemble(pf, pf, ridx)
    _, dm = score.score_mfe(pf, pf, ridx)
    assert abs(de) < 1e-12
    assert abs(dm) < 1e-12


def test_D_and_tvd_in_unit_interval():
    # CONTEXT 5.4 req 2 & 3: 0<=D<=1 and 0<=TVD_i<=1 over many candidates
    for _ in range(40):
        n = int(RNG.integers(20, 41))
        seq = _rand_seq(n)
        pf = fold(seq, "DNA")
        for _ in range(8):
            a = int(RNG.integers(0, n - 15 + 1))
            b = int(RNG.integers(0, n - 15 - a + 1))
            if a == 0 and b == 0:
                continue
            ridx = retained_indices(a + 1, n - b)
            r = score.score_candidate(pf, seq, ridx)
            assert -1e-12 <= r["D_ensemble"] <= 1 + 1e-9
            assert -1e-12 <= r["D_mfe"] <= 1 + 1e-9
            tv = r["tvd_ensemble"]
            assert (tv >= -1e-12).all()
            assert (tv <= 1 + 1e-9).all()


def test_mfe_values_are_k_over_m():
    # CONTEXT 5.4 req 4: MFE D is exactly k / n_retained for integer k
    for _ in range(30):
        n = int(RNG.integers(20, 41))
        seq = _rand_seq(n)
        pf = fold(seq, "DNA")
        a = int(RNG.integers(0, n - 15 + 1))
        b = int(RNG.integers(0, n - 15 - a + 1))
        if a == 0 and b == 0:
            a = 1
        ridx = retained_indices(a + 1, n - b)
        m = len(ridx)
        cf = score.fold_candidate(seq, ridx)
        _, dm = score.score_mfe(pf, cf, ridx)
        k = dm * m
        assert abs(k - round(k)) < 1e-9


def test_point_mass_identity():
    # CONTEXT 5.4: the fairness identity. score_mfe (one-hot through the SAME
    # core) must equal the independent fraction-differs implementation.
    for _ in range(60):
        n = int(RNG.integers(20, 41))
        seq = _rand_seq(n)
        pf = fold(seq, "DNA")
        a = int(RNG.integers(0, n - 15 + 1))
        b = int(RNG.integers(0, n - 15 - a + 1))
        if a == 0 and b == 0:
            a = 1
        ridx = retained_indices(a + 1, n - b)
        cf = score.fold_candidate(seq, ridx)
        _, dm = score.score_mfe(pf, cf, ridx)
        dd = score.score_mfe_direct(pf, cf, ridx)
        assert abs(dm - dd) < 1e-12


def test_stem_loop_tail_vs_stem():
    # CONTEXT 5.4 req 6 (key check): trimming the unpaired A tails (a=4,b=4)
    # must disrupt FAR less than cutting into the stem (a=7).
    pf = fold(TOY, "DNA")
    n = len(TOY)

    def D(a, b):
        ridx = retained_indices(a + 1, n - b)
        r = score.score_candidate(pf, TOY, ridx)
        return r["D_ensemble"], r["D_mfe"]

    de_tail, dm_tail = D(4, 4)
    de_stem, dm_stem = D(7, 0)
    assert de_tail < de_stem
    assert (de_stem - de_tail) > 0.1  # a real gap, not within noise
    assert dm_tail < dm_stem  # MFE also separates them (0.0 vs 0.5)


def test_internal_deletion_generalized():
    # CONTEXT 5.4 generalization: non-contiguous retained_idx (an internal
    # deletion) must flow through the SAME scorer. The point-mass identity is a
    # strong check that deleted-partner handling is correct in this path too.
    rng = np.random.default_rng(11)
    seq = "".join(rng.choice(list("ACGT"), 40))
    pf = fold(seq, "DNA")
    retained = np.concatenate([np.arange(0, 15), np.arange(25, 40)])  # drop 16..25
    cf = score.fold_candidate(seq, retained)
    assert cf.seq == seq[:15] + seq[25:]
    _, d_ens = score.score_ensemble(pf, cf, retained)
    assert 0.0 <= d_ens <= 1.0
    _, dm = score.score_mfe(pf, cf, retained)
    dd = score.score_mfe_direct(pf, cf, retained)
    assert abs(dm - dd) < 1e-12


def test_index_mapping_explicit():
    # CONTEXT 5.4 req 7 / trap 4: candidate position k maps to parent index
    # retained_idx[k]; the folded candidate is exactly that subsequence.
    seq = "ACGTACGTACGTACGTACGT"  # 20 nt
    ridx = retained_indices(3, 17)  # 1-based 3..17 -> 0-based 2..16
    assert list(ridx) == list(range(2, 17))
    cf = score.fold_candidate(seq, ridx)
    assert cf.seq == "".join(seq[i] for i in ridx)
    assert cf.seq == seq[2:17]
