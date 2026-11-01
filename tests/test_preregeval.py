"""Task 2: PREREG v2 evaluation rules. Pure-stat tests use controlled ParentScores
(no folding); mapping/exclusion uses a real-coordinate parent with SYNTHETIC labels."""

from pathlib import Path

import numpy as np
import pytest

from aptrunc.config import load_config
from aptrunc import preregeval as pe

ROOT = Path(__file__).resolve().parents[1]


def _ps(pid, labels, ens, mfe, lo):
    return pe.ParentScores(
        pid=pid,
        labels=np.array(labels, int),
        scores={
            "ensemble": np.array(ens, float),
            "mfe": np.array(mfe, float),
            "length_only": np.array(lo, float),
        },
    )


# ---- concordance (#1, #2) ----


def test_concordance_direction_and_ties():
    # success (label 1) should score LOWER to be concordant
    assert pe.concordance([1, 0], [0.1, 0.9]) == 1.0  # success lower -> concordant
    assert pe.concordance([1, 0], [0.9, 0.1]) == 0.0  # success higher
    assert pe.concordance([1, 0], [0.5, 0.5]) == 0.5  # exact tie
    assert np.isnan(pe.concordance([1, 1], [0.1, 0.2]))  # no failure -> no pairs


def test_pooled_pairweighted_diff():
    a = _ps("A", [1, 0], [0.1, 0.9], [0.9, 0.1], [0.1, 0.9])  # ens d=1-0=+1, 1 pair
    b = _ps("B", [1, 1, 0], [0.1, 0.2, 0.9], [0.9, 0.8, 0.1], [0, 0, 1])  # 2 pairs
    # ens conc A=1, B=1; mfe conc A=0, B=0 -> diff per parent +1; pooled weighted = +1
    assert abs(pe.pooled_pairweighted_diff([a, b], "ensemble", "mfe") - 1.0) < 1e-12


# ---- bootstrap empty-pair discard (#4) ----


def test_bootstrap_discards_degenerate_resamples():
    only_succ = _ps("X", [1, 1, 1], [0.1, 0.2, 0.3], [0.1, 0.2, 0.3], [0, 0, 0])
    lo, hi, discard, pt = pe.bootstrap_pooled_diff([only_succ], n_resamples=200, seed=1)
    assert discard == 1.0 and np.isnan(lo)  # every resample has 0 failures
    some = _ps(
        "Y", [1, 1, 1, 0], [0.1, 0.2, 0.3, 0.9], [0.1, 0.2, 0.3, 0.9], [0, 0, 0, 1]
    )
    _, _, discard2, _ = pe.bootstrap_pooled_diff([some], n_resamples=500, seed=1)
    assert 0.0 < discard2 < 1.0  # sometimes draws 0 failures


# ---- decision labels (#6) ----


def _two_parents(sign):
    # sign=+1 -> ensemble better on both; -1 -> MFE better on both
    if sign > 0:
        a = _ps("A", [1, 0], [0.1, 0.9], [0.9, 0.1], [0.1, 0.9])
        b = _ps("B", [1, 0], [0.2, 0.8], [0.8, 0.2], [0.2, 0.8])
    else:
        a = _ps("A", [1, 0], [0.9, 0.1], [0.1, 0.9], [0.1, 0.9])
        b = _ps("B", [1, 0], [0.8, 0.2], [0.2, 0.8], [0.2, 0.8])
    return [a, b]


def test_decide_ensemble_supported():
    label, d = pe.decide(_two_parents(+1), (0.5, 1.0))
    assert label == "ensemble_supported" and all(v > 0 for v in d.values())


def test_decide_mfe_supported():
    label, _ = pe.decide(_two_parents(-1), (-1.0, -0.5))
    assert label == "mfe_supported"


def test_decide_no_detectable_when_ci_includes_zero():
    label, _ = pe.decide(_two_parents(+1), (-0.2, 0.9))  # d_p>0 both but CI spans 0
    assert label == "no_detectable_difference"


def test_decide_no_detectable_when_signs_mixed():
    a = _ps("A", [1, 0], [0.1, 0.9], [0.9, 0.1], [0, 1])  # ens better
    b = _ps("B", [1, 0], [0.9, 0.1], [0.1, 0.9], [0, 1])  # mfe better
    label, _ = pe.decide([a, b], (0.4, 0.9))
    assert label == "no_detectable_difference"


# ---- robustness (#6) ----


def test_robustness_robust_and_fragile():
    assert pe.robustness_label(0.3, [0.2, 0.25, 0.1], nonnull=True)[0] == "robust"
    assert pe.robustness_label(0.3, [0.2, -0.05], nonnull=True)[0] == "fragile"
    lbl, flips = pe.robustness_label(0.0, [0.1, -0.1], nonnull=False)
    assert lbl.startswith("n/a") and flips is True


# ---- length_only (#7) ----


def test_length_only_verdict():
    # ensemble perfectly concordant; length_only anti-concordant (success has the
    # HIGHER fraction deleted), so ensemble genuinely beats length alone.
    a = _ps("A", [1, 0], [0.1, 0.9], [0.5, 0.5], [0.9, 0.1])
    b = _ps("B", [1, 0], [0.2, 0.8], [0.5, 0.5], [0.8, 0.2])
    parents = [a, b]
    assert pe.length_only_verdict(parents, (0.3, 0.9)) == "beats length_only"
    # if the pooled ensemble-vs-length CI includes 0, not above length alone
    assert pe.length_only_verdict(parents, (-0.2, 0.9)) == "no better than length alone"


# ---- mapping exclusion (#3) ----


def test_mapping_excludes_below_min_length():
    cfg = load_config(ROOT / "config.yaml")
    seq = "AAAAGGGGGAAACCCCCAAAA"  # 21 nt; min_length 15
    variants = [
        {"variant_id": "ok", "start": 1, "end": 18, "label": 1},  # length 18 >= 15
        {"variant_id": "tooshort", "start": 1, "end": 12, "label": 0},  # length 12 < 15
    ]
    ps = pe.build_parent_scores("T", seq, variants, cfg)
    assert "ok" in ps.included_ids
    assert any(vid == "tooshort" for vid, _ in ps.excluded)


# ---- gated real path ----


def test_sensitivity_grid_runner():
    cfg = load_config(ROOT / "config.yaml")
    settings = pe.sensitivity_settings(cfg)
    names = [n for n, _ in settings]
    assert names[0] == "primary"
    assert any("min_length=20" in n for n in names)
    assert any("temperature=25" in n for n in names)
    assert "no_binding_excluded" in names
    # builder ignores overrides and returns a fixed +ve-ensemble set -> all same sign
    parents = _two_parents(+1)
    grid = pe.grid_pooled_diffs(lambda ov: parents, settings)
    assert all(v == grid["primary"] for v in grid.values())
    assert (
        pe.robustness_label(
            grid["primary"], [grid[n] for n in names if n != "primary"], nonnull=True
        )[0]
        == "robust"
    )


def test_evaluate_real_refuses_when_unfrozen():
    cfg = load_config(ROOT / "config.yaml")
    with pytest.raises(RuntimeError, match="gated"):
        pe.evaluate_real(
            cfg,
            data_dir=str(ROOT / "data"),
            prereg_path=str(ROOT / "PREREG.md"),
            config_path=str(ROOT / "config.yaml"),
        )
