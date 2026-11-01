"""Phase D6 tests: EXPLORATORY Wasserstein 'stretch' lens."""
import re
from pathlib import Path

import numpy as np

from aptrunc import wasserstein as W
from aptrunc.config import load_config
from aptrunc.fold import fold
from aptrunc.generate import retained_indices

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
DOC = ROOT / "docs" / "WASSERSTEIN.md"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def test_position_w1_line_distance():
    # move a unit mass from index 0 to index 2 -> W1 = 2
    par = np.array([[1.0, 0.0, 0.0]])
    can = np.array([[0.0, 0.0, 1.0]])
    assert W.position_w1(par, can)[0] == 2.0
    # identical distributions -> 0
    assert W.position_w1(par, par)[0] == 0.0


def test_parent_vs_itself_is_zero():
    pf = fold(TOY, "DNA", 37.0, None)
    ridx = retained_indices(1, len(TOY))
    assert abs(W.d_wasserstein(pf, pf, ridx, len(TOY))) < 1e-9


def test_mass_rows_sum_to_one_and_in_unit_interval():
    pf = fold(TOY, "DNA", 37.0, None)
    ridx = retained_indices(5, 20)
    cand = fold("".join(TOY[j] for j in ridx), "DNA", 37.0, None)
    par, can = W._mass_vectors(pf, cand, ridx, len(TOY))
    assert np.allclose(par.sum(axis=1), 1.0, atol=1e-9)
    assert np.allclose(can.sum(axis=1), 1.0, atol=1e-9)
    dw = W.d_wasserstein(pf, cand, ridx, len(TOY))
    assert 0.0 <= dw <= 1.0


def test_compare_on_toy_is_distinct_lens():
    cfg = load_config(CONFIG)
    cfg.folding.kind_default = "DNA"
    c = W.compare(cfg, TOY, "DNA")
    assert 0.0 <= c["headline_tvd_vs_wasserstein"] <= 1.0
    assert 0.0 <= c["D_wasserstein_min"] <= c["D_wasserstein_max"] <= 1.0


def test_committed_doc_ok():
    text = DOC.read_text()
    assert "EXPLORATORY" in text and "Wasserstein" in text
    for pid in ("CAP", "BP60"):
        assert pid in text
    assert BANNED.search(text) is None
