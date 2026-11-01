"""Phase D1 tests: divergences on the per-position distributions + Pinsker."""
import re
from pathlib import Path

import numpy as np

from aptrunc import divergence as dv
from aptrunc import score
from aptrunc.fold import fold
from aptrunc.generate import retained_indices

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs" / "DIVERGENCES.md"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def _toy_pq(start=5, end=20):
    pf = fold(TOY, "DNA", 37.0, None)
    ridx = retained_indices(start, end)
    cand = score.fold_candidate(TOY, ridx, "DNA", 37.0, None)
    return pf, cand, ridx


def test_tvd_matches_score_core():
    pf, cand, ridx = _toy_pq()
    P, Q = dv.position_distributions(pf.bpp, cand.bpp, ridx)
    core = score._tvd_core(pf.bpp, cand.bpp, ridx)
    assert np.allclose(dv.tvd_rows(P, Q), core, atol=1e-6)


def test_rows_are_proper_distributions():
    pf, cand, ridx = _toy_pq()
    P, Q = dv.position_distributions(pf.bpp, cand.bpp, ridx)
    assert np.allclose(P.sum(axis=1), 1.0, atol=1e-9)
    assert np.allclose(Q.sum(axis=1), 1.0, atol=1e-9)
    assert (P >= 0).all() and (Q >= 0).all()


def test_jsd_symmetric_and_bounded():
    pf, cand, ridx = _toy_pq()
    P, Q = dv.position_distributions(pf.bpp, cand.bpp, ridx)
    js_pq = dv.js_rows(P, Q)
    js_qp = dv.js_rows(Q, P)
    assert np.allclose(js_pq, js_qp, atol=1e-12)        # symmetric
    assert ((js_pq >= -1e-12) & (js_pq <= 1.0 + 1e-9)).all()  # in [0, 1] bits


def test_parent_vs_itself_is_zero():
    pf = fold(TOY, "DNA", 37.0, None)
    ridx = retained_indices(1, len(TOY))               # keep everything
    P, Q = dv.position_distributions(pf.bpp, pf.bpp, ridx)
    assert np.allclose(dv.tvd_rows(P, Q), 0.0, atol=1e-9)
    assert np.allclose(dv.js_rows(P, Q), 0.0, atol=1e-9)


def test_kl_infinite_exactly_when_mass_deleted():
    # direct: candidate 0 where parent > 0 -> +inf
    P = np.array([[0.5, 0.3, 0.2]])
    Q = np.array([[0.5, 0.5, 0.0]])
    assert np.isinf(dv._kl_nats(P, Q)[0])
    # finite when supports match
    assert np.isfinite(dv._kl_nats(np.array([[0.5, 0.5, 0.0]]),
                                   np.array([[0.4, 0.6, 0.0]]))[0])
    # integration: finite iff no deleted mass
    pf, cand, ridx = _toy_pq()
    s = dv.summary(pf.bpp, cand.bpp, ridx)
    assert s["kl_parent_cand_finite"] == (s["positions_with_deleted_mass"] == 0)


def test_pinsker_holds_and_summary_bounds():
    pf, cand, ridx = _toy_pq()
    s = dv.summary(pf.bpp, cand.bpp, ridx)
    assert s["pinsker_holds"] is True
    assert s["pinsker_max_violation"] <= 1e-9
    assert 0.0 <= s["D_tvd"] <= 1.0 and 0.0 <= s["D_js_bits"] <= 1.0


def test_committed_doc_ok():
    text = DOC.read_text()
    assert "Pinsker" in text and "Jensen-Shannon" in text
    for pid in ("CAP", "BP60", "KAN"):
        assert pid in text
    assert BANNED.search(text) is None
