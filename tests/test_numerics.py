"""Task 3: numerical stability checks + the entropy-vectorization guard. No labels."""
import numpy as np

from aptrunc import score, select
from aptrunc.fold import _positional_entropy, fold
from aptrunc.generate import retained_indices


def test_long_sequence_pf_is_finite_and_bounded():
    rng = np.random.default_rng(1)
    seq = "".join(rng.choice(list("ACGT"), 300))
    fr = fold(seq, "DNA")
    assert np.isfinite(fr.bpp).all()
    assert np.isfinite(fr.ensemble_energy)
    assert fr.bpp.sum(axis=1).max() <= 1 + 1e-6
    assert (fr.p_unpaired >= 0).all() and (fr.p_unpaired <= 1 + 1e-9).all()


def test_float32_vs_float64_D_close():
    rng = np.random.default_rng(2)
    seq = "".join(rng.choice(list("ACGT"), 60))
    pf = fold(seq, "DNA")
    ridx = retained_indices(6, 55)
    cf = score.fold_candidate(seq, ridx)
    _, d64 = score.score_ensemble(pf, cf, ridx)
    d32 = float(
        score._tvd_core(pf.bpp.astype(np.float32), cf.bpp.astype(np.float32), ridx).mean()
    )
    assert abs(d64 - d32) < 1e-5


def test_normalization_ties_no_divide_by_zero():
    L, Dn = select.normalize_axes(np.ones(5), np.ones(5))
    assert np.all(Dn == 0.0)
    assert np.all(np.isfinite(L))
    L2, Dn2 = select.normalize_axes(np.ones(5), np.ones(5), method="zscore")
    assert np.all(Dn2 == 0.0)
    assert np.all(np.isfinite(L2))


def test_entropy_vectorized_matches_reference_loop():
    # the vectorized _positional_entropy must equal the old per-position loop
    rng = np.random.default_rng(3)
    seq = "".join(rng.choice(list("ACGT"), 50))
    fr = fold(seq, "DNA")
    B, u = fr.bpp, fr.p_unpaired
    ref = np.zeros(len(seq))
    for i in range(len(seq)):
        probs = np.concatenate([B[i], [u[i]]])
        probs = probs[probs > 0]
        ref[i] = -(probs * np.log2(probs)).sum()
    got = _positional_entropy(B, u)
    assert np.abs(got - ref).max() < 1e-12
    assert (got >= -1e-12).all()
