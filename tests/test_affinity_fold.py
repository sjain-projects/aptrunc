"""Phase D3 tests: EXPLORATORY affinity-fold predictor on SYNTHETIC labels.

The recovery-vs-noise logic is tested on random synthetic features (no folding); the
feature table is checked on a toy; the committed doc + draft addendum are checked for the
EXPLORATORY/synthetic framing and no overclaim. No real Kd is read anywhere.
"""
import re
from pathlib import Path

import numpy as np

from aptrunc import affinity_fold as af
from aptrunc.config import load_config

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
DOC = ROOT / "docs" / "AFFINITY_FOLD.md"
DRAFT = ROOT / "PREREG_ADDENDUM_DRAFT.md"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def _synth_X(n=300, seed=1):
    return np.random.default_rng(seed).normal(size=(n, len(af.FEATURES)))


def test_low_noise_recovers_high_noise_collapses():
    X = _synth_X()
    y_lo = af.make_synthetic_labels(X, noise=0.1, seed=7)
    y_hi = af.make_synthetic_labels(X, noise=6.0, seed=7)
    lo = af.fit_evaluate(X, y_lo, seed=7)
    hi = af.fit_evaluate(X, y_hi, seed=7)
    assert lo["r2_test"] > 0.9 and lo["coef_recovery_corr"] > 0.95
    assert lo["r2_test"] > hi["r2_test"]          # noise degrades the fit
    assert -1.0 <= hi["spearman_test"] <= 1.0


def test_fit_evaluate_deterministic():
    X = _synth_X()
    y = af.make_synthetic_labels(X, noise=1.0, seed=3)
    assert af.fit_evaluate(X, y, seed=5) == af.fit_evaluate(X, y, seed=5)


def test_feature_table_is_label_free():
    cfg = load_config(CONFIG)
    cfg.folding.kind_default = "DNA"
    df = af.feature_table(cfg, TOY, "DNA")
    assert list(df.columns)[-4:] == af.FEATURES[-4:] or set(af.FEATURES) <= set(df.columns)
    cols = " ".join(df.columns).lower()
    assert "kd" not in cols and "affinity" not in cols
    assert len(df) > 0


def test_demo_structure_on_toy():
    cfg = load_config(CONFIG)
    cfg.folding.kind_default = "DNA"
    d = af.demo(cfg, TOY, "DNA", noises=(0.25, 2.0))
    assert set(d["by_noise"]) == {"0.25", "2"}
    for e in d["by_noise"].values():
        assert "r2_test" in e and "coef_recovery_corr" in e


def test_draft_addendum_markers(tmp_path):
    p = tmp_path / "draft.md"
    af.write_addendum_draft(str(p))
    text = p.read_text()
    assert "DRAFT" in text and "NOT FROZEN" in text
    assert "not evidence about real aptamers" in text
    assert "real labels are read ONLY at this evaluation step" in text
    assert BANNED.search(text) is None


def test_committed_doc_and_draft_exploratory_and_clean():
    doc = DOC.read_text()
    assert "EXPLORATORY" in doc and "not evidence about real aptamers" in doc
    assert "SYNTHETIC" in doc
    assert BANNED.search(doc) is None
    draft = DRAFT.read_text()
    assert "NOT FROZEN" in draft and "NOT part of the current pre-registration" in draft
    assert BANNED.search(draft) is None
