"""M2 tests for the ViennaRNA wrapper (CONTEXT 5.3, traps 10.1-10.3)."""
import csv
from pathlib import Path

import numpy as np
import pytest

from aptrunc.fold import fold, clear_cache, _parse_pairs

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAA"
CAP = next(r["sequence"] for r in csv.DictReader(open(ROOT / "data/parents.csv"))
           if r["parent_id"] == "CAP")


def test_toy_mfe_structure_dna():
    # CONTEXT 5.4 test-6 fixture; verified fold under DNA params
    fr = fold(TOY, "DNA")
    assert fr.mfe_structure == "....(((((...)))))...."
    assert fr.param_set == "DNA_Mathews2004"
    assert fr.n == len(TOY)


def test_bpp_symmetric_zero_diag_rowsum():
    fr = fold(CAP, "DNA")
    B = fr.bpp
    assert B.shape == (len(CAP), len(CAP))
    assert np.allclose(B, B.T)
    assert np.allclose(np.diag(B), 0.0)
    assert B.sum(axis=1).max() <= 1.0 + 1e-6


def test_p_unpaired_in_range():
    fr = fold(CAP, "DNA")
    assert (fr.p_unpaired >= 0.0).all()
    assert (fr.p_unpaired <= 1.0 + 1e-9).all()


def test_positional_entropy_nonnegative():
    fr = fold(CAP, "DNA")
    assert (fr.positional_entropy >= -1e-12).all()
    assert fr.positional_entropy.shape == (len(CAP),)


def test_pair_table_matches_structure_toy():
    fr = fold(TOY, "DNA")
    pt = fr.pair_table
    # structure "....(((((...)))))....": pairs 4-16,5-15,6-14,7-13,8-12
    for i, j in [(4, 16), (5, 15), (6, 14), (7, 13), (8, 12)]:
        assert pt[i] == j and pt[j] == i
    assert pt[0] == -1 and pt[10] == -1  # unpaired positions


def test_dna_vs_rna_differ():
    # CONTEXT 5.3 required test: same sequence, different MFE under DNA vs RNA
    dna = fold(CAP, "DNA")
    rna = fold(CAP, "RNA")
    assert abs(dna.mfe_energy - rna.mfe_energy) > 1e-6
    assert dna.param_set != rna.param_set


def test_T_handling():
    assert "T" in CAP
    dna = fold(CAP, "DNA")
    assert dna.seq == CAP                      # T kept for reporting
    rna = fold(CAP, "RNA")
    assert rna.seq == CAP                       # reported seq keeps original T
    assert rna.n == len(CAP)                    # but it folded fine (T->U internally)


def test_cache_returns_same_object():
    clear_cache()
    a = fold(TOY, "DNA")
    b = fold(TOY, "DNA")
    assert a is b


def test_parse_pairs_unbalanced_raises():
    with pytest.raises(ValueError):
        _parse_pairs("(((")
    with pytest.raises(ValueError):
        _parse_pairs("())")
