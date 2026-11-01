"""Item 9: synthetic power study is seeded/reproducible and reports the null.
Small sizes for speed; the full study is `python -m aptrunc.powerstudy`."""
from pathlib import Path

from aptrunc.config import load_config
from aptrunc import powerstudy

ROOT = Path(__file__).resolve().parents[1]


def test_power_study_reproducible_and_reports_null(tmp_path):
    cfg = load_config(ROOT / "config.yaml")
    kw = dict(n_parents_pool=6, length=22, n_experiments=20, k_variants=6, seed=1)
    r1 = powerstudy.run_power_study(cfg, **kw)
    r2 = powerstudy.run_power_study(cfg, **kw)
    assert r1 == r2                                   # reproducible

    null_key = ("zero (null)", 5)
    assert null_key in r1                             # null case is reported
    assert 0.1 <= r1[null_key] <= 0.9                 # near chance (wide band, small n)

    powerstudy.figure(r1, tmp_path / "ps.png")
    assert (tmp_path / "ps.png").stat().st_size > 0
