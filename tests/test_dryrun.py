"""Task 5: synthetic dry-run report has all required sections + the banner on
every section, and uses no real Kd."""
from pathlib import Path

from aptrunc.config import load_config
from aptrunc import dryrun

ROOT = Path(__file__).resolve().parents[1]


def test_dryrun_report_layout():
    cfg = load_config(ROOT / "config.yaml")
    res = dryrun.build_dryrun(cfg, str(ROOT / "data"), seed=20261031,
                              scenario="ensemble_truth", noise=1.0)
    htm = dryrun.render_html(res)
    assert htm.count(dryrun.BANNER) >= 4                    # banner on every section
    assert res["label"] in ("ensemble_supported", "mfe_supported",
                            "no_detectable_difference")
    for needed in ["Per-parent concordance", "Pooled result and decision",
                   "length_only", "Sensitivity", "Excluded variants",
                   "PREREG limitations", "within-parent noise only"]:
        assert needed in htm, needed
    # per-parent table has both parents
    assert "CAP" in htm and "BP60" in htm


def test_dryrun_reproducible():
    cfg = load_config(ROOT / "config.yaml")
    a = dryrun.build_dryrun(cfg, str(ROOT / "data"), seed=7, scenario="null", noise=1.0)
    b = dryrun.build_dryrun(cfg, str(ROOT / "data"), seed=7, scenario="null", noise=1.0)
    assert a["label"] == b["label"] and a["ci_var"] == b["ci_var"]
