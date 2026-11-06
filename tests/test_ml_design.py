"""Phase D5 tests: constrained learning + learning curves (SYNTHETIC)."""
import re
from pathlib import Path

import numpy as np

from aptrunc import ml_design as ml
from aptrunc.affinity_fold import FEATURES, make_synthetic_labels
from aptrunc.config import load_config

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
DESIGN = ROOT / "docs" / "ML_DESIGN.md"
DATAREQ = ROOT / "docs" / "DATA_REQUIREMENTS.md"
DRAFT = ROOT / "ML_PREREG_ADDENDUM_DRAFT.md"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def _synth(n=600, noise=1.0, seed=0):
    X = np.random.default_rng(seed).normal(size=(n, len(FEATURES)))
    y = make_synthetic_labels(X, noise=noise, seed=seed)
    return X, y


def test_models_have_expected_constraints():
    models = ml._models()
    assert set(models) == {"unconstrained", "monotone"}
    assert list(models["monotone"].monotonic_cst) == ml.MONOTONE_CST
    assert models["unconstrained"].monotonic_cst is None


def test_learning_curve_rises_and_is_bounded():
    X, y = _synth()
    lc = ml.learning_curve(X, y, train_sizes=(20, 100, 300), n_reps=3, seed=1)
    for name in ("unconstrained", "monotone"):
        r2 = lc["curves"][name]["r2"]
        assert len(r2) == 3
        assert r2[-1] > r2[0]                 # more data -> better held-out R2
        assert all(v <= 1.0 + 1e-9 for v in r2)


def test_monotone_helps_or_ties_at_small_n():
    X, y = _synth(noise=1.0, seed=2)
    lc = ml.learning_curve(X, y, train_sizes=(20, 300), n_reps=5, seed=2)
    mono0 = lc["curves"]["monotone"]["r2"][0]
    unc0 = lc["curves"]["unconstrained"]["r2"][0]
    # the monotone prior should not hurt at small n on a monotone target
    assert mono0 >= unc0 - 0.02


def test_learning_curve_deterministic():
    X, y = _synth(seed=4)
    a = ml.learning_curve(X, y, train_sizes=(30, 120), n_reps=3, seed=9)
    b = ml.learning_curve(X, y, train_sizes=(30, 120), n_reps=3, seed=9)
    assert a["curves"] == b["curves"]


def test_run_on_toy_structure():
    cfg = load_config(CONFIG)
    cfg.folding.kind_default = "DNA"
    res = ml.run(cfg, TOY, "DNA")
    assert res["monotone_cst"] == ml.MONOTONE_CST
    assert "unconstrained" in res["curves"] and "monotone" in res["curves"]


def test_committed_docs_and_draft_clean():
    for p in (DESIGN, DATAREQ, DRAFT):
        text = p.read_text()
        assert "not evidence about real aptamers" in text
        assert BANNED.search(text) is None
    assert "NOT FROZEN" in DRAFT.read_text()
    assert "Learning-curve conclusions" in DESIGN.read_text()
