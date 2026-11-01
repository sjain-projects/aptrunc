"""M3 brute-force cross-check (CONTEXT 5.4 req 5, a key check).

A slow, obviously-correct, dictionary-based TVD built independently of the
vectorized `_tvd_core`, compared to it on >= 50 random (sequence, a, b) cases.
Also asserts that both the parent-side and candidate-side category distributions
sum to 1 (CONTEXT 5.4 req 3).
"""
import numpy as np

from aptrunc.fold import fold
from aptrunc.generate import retained_indices
from aptrunc import score

RNG = np.random.default_rng(777)


def _brute_tvd(pf, cf, ridx):
    """Explicit per-position TVD over category dictionaries. Intentionally
    loop-based and unoptimized so it shares no logic with the vectorized core."""
    Pp, Pc = pf.bpp, cf.bpp
    n = Pp.shape[0]
    pos_of = {int(p): k for k, p in enumerate(ridx)}
    out = []
    for k, p in enumerate(ridx):
        qp = {"unp": max(0.0, 1.0 - Pp[p].sum())}
        deleted = 0.0
        for j in range(n):
            if j == p:
                continue
            pr = Pp[p, j]
            if pr == 0:
                continue
            if j in pos_of:
                qp[("r", j)] = qp.get(("r", j), 0.0) + pr
            else:
                deleted += pr
        qp["del"] = deleted

        qc = {"unp": max(0.0, 1.0 - Pc[k].sum())}
        for kk in range(len(ridx)):
            if kk == k:
                continue
            pr = Pc[k, kk]
            if pr == 0:
                continue
            qc[("r", int(ridx[kk]))] = qc.get(("r", int(ridx[kk])), 0.0) + pr
        qc["del"] = 0.0

        # both distributions are proper (CONTEXT 5.4 req 3)
        assert abs(sum(qp.values()) - 1.0) < 1e-6
        assert abs(sum(qc.values()) - 1.0) < 1e-6

        cats = set(qp) | set(qc)
        out.append(0.5 * sum(abs(qp.get(c, 0.0) - qc.get(c, 0.0)) for c in cats))
    return np.array(out)


def test_bruteforce_crosscheck():
    cases = 0
    for _ in range(60):
        n = int(RNG.integers(18, 45))
        seq = "".join(RNG.choice(list("ACGT"), n))
        pf = fold(seq, "DNA")
        a = int(RNG.integers(0, n - 15 + 1))
        b = int(RNG.integers(0, n - 15 - a + 1))
        if a == 0 and b == 0:
            a = 1
        ridx = retained_indices(a + 1, n - b)
        cf = score.fold_candidate(seq, ridx)
        brute = _brute_tvd(pf, cf, ridx)
        vec = score._tvd_core(pf.bpp, cf.bpp, ridx)
        assert np.abs(brute - vec).max() < 1e-10
        cases += 1
    assert cases >= 50
