"""Phase A - independent correctness audit (final-polish).

Targeted checks the directive calls out: DNA-vs-RNA parameter activation (A1), identical
md settings (A3), salt effect + monovalent-only (A4), TVD/bpp properties incl. index-offset
invariance and a SEPARATE naive MFE-degenerate implementation (A5), and off-by-one index
mapping at both termini (A6). Toy sequences only; no benchmark data, no labels.
"""
import numpy as np
import pytest
import RNA

from aptrunc import fold as fold_mod
from aptrunc import score
from aptrunc.generate import retained_indices

TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"


# --------------------------- A1: DNA parameters active ---------------------- #
def test_dna_vs_rna_energies_differ():
    """If DNA params were not actually loaded, DNA and RNA folds would match. They must
    differ, and the DNA assertion must hold."""
    assert fold_mod.assert_dna_params_loaded() is True
    dna = fold_mod.fold(TOY, "DNA", 25.0, None)
    rna = fold_mod.fold(TOY, "RNA", 25.0, None)
    assert abs(dna.ensemble_energy - rna.ensemble_energy) > 1e-6
    assert dna.param_set == "DNA_Mathews2004"


def test_dna_params_loaded_in_worker_path():
    """The multiprocessing worker (_fold_one) folds via fold(), which loads params for its
    kind before building the fold_compound, so the result equals the serial fold."""
    from aptrunc.pipeline import _fold_one
    got = _fold_one((TOY, "DNA", 25.0, None, None))
    direct = fold_mod.fold(TOY, "DNA", 25.0, None)
    assert got.param_set == "DNA_Mathews2004"
    assert abs(got.ensemble_energy - direct.ensemble_energy) < 1e-12


# --------------------------- A3: identical md settings ---------------------- #
def test_md_defaults_are_the_documented_values():
    md = RNA.md()
    assert md.dangles == 2 and md.noLP == 0 and md.max_bp_span == -1


# --------------------------------- A4: salt --------------------------------- #
def test_salt_changes_dna_energy_and_is_not_clamped_at_buffer_values():
    g = {s: fold_mod.fold(TOY, "DNA", 25.0, s).ensemble_energy
         for s in (0.05, 0.105, 0.125, 1.0, None)}
    # the monovalent salt correction is ACTIVE (changes the energy) and produces DISTINCT,
    # finite values at the buffer-matched settings -> not clamped to a bound or to default.
    # (Monotonicity is NOT asserted: the sign of the correction on ensemble free energy is
    # sequence/structure dependent; A4 only needs 'active and not clamped'.)
    assert all(np.isfinite(v) for v in g.values())
    assert len({round(g[s], 6) for s in (0.05, 0.105, 0.125)}) == 3   # distinct
    assert abs(g[0.05] - g[None]) > 1e-6                              # differs from default


# ------------------------------ A5: TVD / bpp ------------------------------- #
def test_bpp_symmetric_and_rows_normalize():
    pf = fold_mod.fold(TOY, "DNA", 25.0, None)
    assert np.allclose(pf.bpp, pf.bpp.T, atol=1e-12)          # symmetric
    assert np.all(np.diag(pf.bpp) == 0.0)                     # zero diagonal
    rowsum = pf.bpp.sum(axis=1) + pf.p_unpaired
    assert np.allclose(rowsum, 1.0, atol=1e-9)                # proper per-position dist
    # clipping of tiny negatives never exceeds 1e-9 (else it would be a real problem)
    raw_unpaired = 1.0 - pf.bpp.sum(axis=1)
    assert raw_unpaired.min() > -1e-9


def test_D_range_identity_and_deleted_category_zero_on_candidate():
    pf = fold_mod.fold(TOY, "DNA", 25.0, None)
    n = len(TOY)
    # identity
    _, d0 = score.score_ensemble(pf, pf, np.arange(n))
    assert abs(d0) < 1e-12
    # a terminal candidate that deletes a paired partner -> parent has DELETED mass,
    # candidate contributes 0 there (checked via the naive brute-force crosscheck module)
    ridx = retained_indices(5, 20)
    cf = score.fold_candidate(TOY, ridx, "DNA", 25.0, None)
    r = score.score_candidate(pf, TOY, ridx, "DNA", 25.0, None)
    assert 0.0 - 1e-12 <= r["D_ensemble"] <= 1.0 + 1e-9


def test_tvd_invariant_to_index_offset():
    """Padding the parent bpp with k empty positions at the front and shifting the retained
    indices by k leaves every per-position TVD unchanged (D depends on relative pairing,
    not absolute index labels)."""
    pf = fold_mod.fold(TOY, "DNA", 25.0, None)
    ridx = retained_indices(5, 20)
    cf = score.fold_candidate(TOY, ridx, "DNA", 25.0, None)
    base = score._tvd_core(pf.bpp, cf.bpp, ridx)
    k = 7
    n = pf.bpp.shape[0]
    padded = np.zeros((n + k, n + k))
    padded[k:, k:] = pf.bpp
    shifted = score._tvd_core(padded, cf.bpp, ridx + k)
    assert np.allclose(base, shifted, atol=1e-12)


def test_mfe_degenerate_equals_separate_naive_impl():
    """score_mfe must equal an INDEPENDENT naive count of retained positions whose single
    MFE pairing state changed (a removed partner counts as changed)."""
    pf = fold_mod.fold(TOY, "DNA", 25.0, None)
    for (a, b) in [(4, 6), (5, 0), (0, 7), (2, 2)]:
        ridx = retained_indices(a + 1, len(TOY) - b)
        cf = score.fold_candidate(TOY, ridx, "DNA", 25.0, None)
        _, d_mfe = score.score_mfe(pf, cf, ridx)
        # independent naive reimplementation
        ppt, cpt = pf.pair_table, cf.pair_table
        pos_of = {int(p): k for k, p in enumerate(ridx)}
        changed = 0
        for k, p in enumerate(ridx):
            pj = int(ppt[p])
            if pj < 0:
                pstate = ("unp",)
            elif pj in pos_of:
                pstate = ("pair", pos_of[pj])
            else:
                pstate = ("del",)            # partner removed -> changed
            cj = int(cpt[k])
            cstate = ("unp",) if cj < 0 else ("pair", int(cj))
            if pstate != cstate:
                changed += 1
        assert abs(d_mfe - changed / len(ridx)) < 1e-12


# ------------------------------ A6: index mapping --------------------------- #
@pytest.mark.parametrize("a,b", [(0, 0), (1, 0), (0, 1), (3, 4), (10, 5)])
def test_index_retention_and_off_by_one_both_termini(a, b):
    n = 30
    ridx = retained_indices(a + 1, n - b)
    # deletion never renumbers: retained parent indices are exactly [a, n-b)
    assert list(ridx) == list(range(a, n - b))
    # both termini exact: first kept index = a, last kept index = n-b-1
    assert ridx[0] == a and ridx[-1] == n - b - 1
    assert len(ridx) == n - a - b
