"""Item 10: shuffle-control comparison + baseline orchestrator. Toy/synthetic,
small sizes for speed; the full 200-shuffle CAP/BP60 run is
`python -m aptrunc.controls_extra`."""
from pathlib import Path

from aptrunc.config import load_config
from aptrunc import controls_extra
from aptrunc.generate import generate_terminal

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAA"


def test_shuffle_control_compare_reproducible():
    cfg = load_config(ROOT / "config.yaml")
    kw = dict(n_shuffles=15, candidate_sample=15, seed=1)
    res = controls_extra.shuffle_control_compare(TOY, cfg, **kw)
    assert res["n_shuffles"] == 15
    assert len(res["shuffle_values"]["knee_prominence"]) == 15
    assert 0.0 <= res["real_percentile_within_shuffles"]["knee_prominence"] <= 1.0
    res2 = controls_extra.shuffle_control_compare(TOY, cfg, **kw)
    assert res["shuffle_mean"] == res2["shuffle_mean"]        # seeded + reproducible


def test_run_baselines_respects_flags():
    cfg = load_config(ROOT / "config.yaml")
    cand = generate_terminal(30, 15)
    ranks = controls_extra.run_baselines(cfg, cand)
    assert set(ranks) == {"length_only"}                     # default: only length_only
    assert sorted(ranks["length_only"].tolist()) == list(range(1, len(cand) + 1))
    cfg.baselines.random = True
    assert set(controls_extra.run_baselines(cfg, cand)) == {"length_only", "random"}
