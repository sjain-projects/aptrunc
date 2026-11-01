"""Task 3: decision-rule power study runs, is reproducible, and the null false
ensemble_supported rate is low. Small sizes for speed (full run is
`python -m aptrunc.powerstudy_rule`)."""
from pathlib import Path

from aptrunc.config import load_config
from aptrunc import powerstudy_rule as pr

ROOT = Path(__file__).resolve().parents[1]


def test_precompute_and_cell_reproducible():
    cfg = load_config(ROOT / "config.yaml")
    data = pr.precompute(cfg, str(ROOT / "data"))
    assert set(data) == {"CAP", "BP60"}
    assert data["CAP"]["n"] == 10 and data["BP60"]["n"] == 11

    c1, r1 = pr.simulate_cell(data, "null", 1.0, 60, 100, seed=5)
    c2, r2 = pr.simulate_cell(data, "null", 1.0, 60, 100, seed=5)
    assert c1 == c2 and r1 == r2                      # reproducible
    assert sum(c1.values()) == 60
    # SYNTHETIC labels only; null false ensemble_supported rate should be low
    assert c1["ensemble_supported"] / 60 <= 0.2
