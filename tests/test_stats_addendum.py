"""Phase B tests: post-hoc statistics (variant bootstrap, ties, resolution effect)."""
import re
from pathlib import Path

import numpy as np

from aptrunc import stats_addendum as S
from aptrunc.retro_eval import auroc

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs" / "STATISTICS_POSTHOC.md"


def test_tie_fraction_known():
    assert S.tie_fraction([1, 1, 1]) == 1.0          # all 3 pairs tied
    assert S.tie_fraction([1, 2, 3]) == 0.0
    assert S.tie_fraction([1, 1, 2, 2]) == 2 / 6     # 2 tied pairs of 6


def test_variant_bootstrap_point_matches_direct_auroc_diff():
    d_ens = np.array([0.1, 0.2, 0.3, 0.8, 0.9])
    d_mfe = np.array([0.5, 0.5, 0.5, 0.5, 1.0])
    func = np.array([True, True, True, False, False])
    point, lo, hi, disc = S.variant_bootstrap_diff(d_ens, d_mfe, func, n_boot=500, seed=1)
    assert abs(point - (auroc(-d_ens, func) - auroc(-d_mfe, func))) < 1e-9
    assert lo <= point <= hi


def test_compute_structure_and_resolution_effect():
    r = S.compute()
    assert set(r["per_parent"]) == {"ACHE", "CAP", "BP60"}
    cap = r["per_parent"]["CAP"]
    # CAP's MFE score is coarse (many ties); ensemble is near-continuous (no ties)
    assert cap["tie_fraction_mfe"] > 0.2
    assert cap["tie_fraction_ensemble"] < 0.05
    # breaking MFE ties shrinks CAP's advantage (resolution effect), still not negative
    assert cap["auroc_diff_mfe_tiebroken"] < cap["auroc_diff_point"]
    # every per-parent variant-bootstrap CI includes or touches 0 at this n
    for p in r["per_parent"].values():
        assert p["variant_bootstrap_ci95"][0] <= 0.0 + 1e-9


def test_sign_test_floor_recorded():
    r = S.compute()
    assert r["sign_test_floor"]["3_of_3"] == 0.25
    assert r["sign_test_floor"]["4_of_4"] == 0.125


def test_committed_doc_is_honest():
    text = DOC.read_text()
    assert "NOT a meaningful interval at n=3" in text
    assert "resolution effect" in text and "No multiple-comparison correction" in text
    banned = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary|"
                        r"no existing method", re.I)
    assert banned.search(text) is None
