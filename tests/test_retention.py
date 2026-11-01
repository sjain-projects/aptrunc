"""Task 6 (EXPLORATORY, NOT in PREREG): core-structure retention estimator.

Verifies retention in (0,1], agreement with exhaustive enumeration, the empty-core
convention, and the score table. No real labels.
"""
import numpy as np

from aptrunc import retention as rt
from aptrunc.config import load_config
from aptrunc.fold import fold
from aptrunc.generate import retained_indices

TOY = "AAAAGGGGGAAACCCCCAAAA"


def test_retention_in_unit_interval_and_matches_enumeration():
    for seq, kind, a, b in [
        ("AAAGGGGGAAACCCCC", "DNA", 2, 2),
        ("GGGGAAAACCCCAA", "RNA", 1, 2),
        ("GCGCAAAAGCGC", "RNA", 2, 2),
    ]:
        pf = fold(seq, kind)
        n = len(seq)
        ridx = retained_indices(a + 1, n - b)
        rv = rt.retention_probability(pf, seq, ridx, kind)
        assert 0.0 < rv <= 1.0 + 1e-9
        re = rt.retention_from_enumeration(pf, seq, ridx, kind)
        assert abs(rv - re) < 2e-3


def test_no_core_pairs_returns_one():
    seq = "AAAAAAAAAAAAAAAA"  # unstructured -> parent MFE has no pairs
    pf = fold(seq, "DNA")
    ridx = retained_indices(3, 14)
    assert rt.core_pairs_candidate_coords(pf, ridx) == []
    assert rt.retention_probability(pf, seq, ridx, "DNA") == 1.0


def test_score_all_retention_columns():
    cfg = load_config("config.yaml")
    cfg.folding.kind_default = "DNA"
    _, cand = rt.score_all_retention(cfg, TOY)
    assert "retention" in cand.columns and "D_retention" in cand.columns
    r = cand["retention"].to_numpy()
    assert (r >= -1e-9).all() and (r <= 1 + 1e-9).all()
    assert np.allclose(cand["D_retention"].to_numpy(), 1.0 - r)
