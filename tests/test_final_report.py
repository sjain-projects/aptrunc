"""Item 13: gated final-evaluation report. Synthetic parents only; must refuse
real labels while PREREG is unfrozen."""
from pathlib import Path

import numpy as np
import pytest

from aptrunc.config import load_config
from aptrunc import final_report

ROOT = Path(__file__).resolve().parents[1]


def _synthetic_parents():
    rng = np.random.default_rng(0)
    parents = []
    for pid in ("S1", "S2"):
        seq = "".join(rng.choice(list("ACGT"), 26))
        variants = [
            {"start": 1, "end": 22, "ratio": 0.5, "censored_no_binding": False},
            {"start": 5, "end": 26, "ratio": 1.2, "censored_no_binding": False},
            {"start": 1, "end": 20, "ratio": 3.0, "censored_no_binding": False},
            {"start": 3, "end": 24, "ratio": 0.8, "censored_no_binding": False},
        ]
        parents.append({"pid": pid, "name": pid, "seq": seq, "variants": variants})
    return parents


def test_final_report_synthetic_contains_sections():
    cfg = load_config(ROOT / "config.yaml")
    html = final_report.build_final_eval_report(_synthetic_parents(), cfg, synthetic=True)
    assert "Verdict (Section J)" in html
    assert "MFE-family tools" in html                 # bias disclosure present
    assert "SMALL-n WARNING" in html                  # n=2 < 5
    assert "sensitivity" in html.lower()


def test_final_report_gated_when_unfrozen():
    cfg = load_config(ROOT / "config.yaml")
    with pytest.raises(RuntimeError, match="gated"):
        final_report.build_final_eval_report(_synthetic_parents(), cfg,
                                             synthetic=False,
                                             prereg_path=str(ROOT / "PREREG.md"))
