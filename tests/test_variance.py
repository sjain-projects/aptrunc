"""Phase D2 tests: two-way variance decomposition of the disruption score."""
import re
from pathlib import Path

import numpy as np

from aptrunc import variance
from aptrunc.config import load_config

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
DOC = ROOT / "docs" / "VARIANCE_DECOMPOSITION.md"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def test_decomposition_is_exact_and_sums_to_one():
    rng = np.random.default_rng(0)
    M = rng.normal(size=(20, 4))
    d = variance.two_way_decomposition(M)
    assert d["reconstruction_error"] < 1e-9     # exact split on raw SS
    total = d["frac_candidate"] + d["frac_temperature"] + d["frac_interaction"]
    assert abs(total - 1.0) < 1e-3              # fractions rounded to 4 dp


def test_pure_candidate_effect():
    # value depends only on the row (candidate), constant across columns
    M = np.array([[1.0, 1.0, 1.0], [5.0, 5.0, 5.0], [9.0, 9.0, 9.0]])
    d = variance.two_way_decomposition(M)
    assert d["frac_candidate"] == 1.0
    assert d["frac_temperature"] == 0.0 and d["frac_interaction"] == 0.0


def test_pure_temperature_effect():
    # value depends only on the column (temperature)
    M = np.array([[1.0, 5.0, 9.0], [1.0, 5.0, 9.0], [1.0, 5.0, 9.0]])
    d = variance.two_way_decomposition(M)
    assert d["frac_temperature"] == 1.0
    assert d["frac_candidate"] == 0.0 and d["frac_interaction"] == 0.0


def test_pure_interaction_effect():
    # zero row and column means, all mass in the interaction
    M = np.array([[1.0, -1.0], [-1.0, 1.0]])
    d = variance.two_way_decomposition(M)
    assert d["frac_interaction"] == 1.0
    assert d["frac_candidate"] == 0.0 and d["frac_temperature"] == 0.0


def test_analyze_toy_candidate_signal_dominates():
    cfg = load_config(CONFIG)
    cfg.folding.kind_default = "DNA"
    r = variance.analyze_sequence(TOY, "DNA", cfg, temps=(25.0, 37.0, 42.0))
    assert r["reconstruction_error"] < 1e-9
    assert r["n_conditions"] == 3
    frac_sum = r["frac_candidate"] + r["frac_temperature"] + r["frac_interaction"]
    assert abs(frac_sum - 1.0) < 1e-3
    assert r["frac_candidate"] > r["frac_temperature"]   # candidate differences dominate


def test_committed_doc_ok():
    text = DOC.read_text()
    for pid in ("CAP", "BP60", "KAN"):
        assert pid in text
    assert "candidate %" in text and "interaction %" in text
    assert BANNED.search(text) is None
