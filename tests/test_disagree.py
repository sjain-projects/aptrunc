"""Task 1 tests: the label-free ensemble-vs-MFE disagreement diagnostic.

Covers the required cases: identical scores -> 0, reversed scores -> 1,
determinism, and reproducible pair sampling; plus a brute-force cross-check of
the headline definition and an end-to-end CLI-equivalent write test.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from aptrunc import disagree
from aptrunc.config import load_config
from aptrunc.diagnostics import load_diagnostics

ROOT = Path(__file__).resolve().parents[1]
CFG = str(ROOT / "config.yaml")
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
TOY = "AAAAGGGGGAAACCCCCAAAA"


def _bruteforce(x, y):
    """Obviously-correct O(n^2) version of the headline definition."""
    n = len(x)
    acc = 0.0
    cnt = 0
    for i in range(n):
        for j in range(i + 1, n):
            sx = np.sign(x[i] - x[j])
            sy = np.sign(y[i] - y[j])
            if sx == 0 or sy == 0:
                acc += 0.5
            elif sx != sy:
                acc += 1.0
            cnt += 1
    return acc / cnt if cnt else 0.0


def test_identical_scores_give_zero():
    x = np.arange(12, dtype=float)
    h = disagree.headline_disagreement(x, x.copy())
    assert h["score"] == 0.0
    assert h["sampled"] is False
    assert h["n_pairs_used"] == 12 * 11 // 2


def test_reversed_scores_give_one():
    x = np.arange(12, dtype=float)
    h = disagree.headline_disagreement(x, -x)
    assert h["score"] == 1.0


def test_exact_tie_counts_as_half():
    # 3 candidates: pair (0,1) ties in y -> 0.5; (0,2) and (1,2) concordant -> 0.
    x = np.array([0.0, 1.0, 2.0])
    y = np.array([0.0, 0.0, 2.0])
    assert abs(disagree._pair_disagreement_exact(x, y) - (0.5 / 3)) < 1e-12
    # the reported score is rounded for clean JSON
    assert abs(disagree.headline_disagreement(x, y)["score"] - (0.5 / 3)) < 1e-5


def test_exact_matches_bruteforce_with_ties():
    rng = np.random.default_rng(0)
    for _ in range(6):
        x = rng.integers(0, 5, size=40).astype(float)  # repeated values -> ties
        y = rng.integers(0, 5, size=40).astype(float)
        assert abs(disagree._pair_disagreement_exact(x, y) - _bruteforce(x, y)) < 1e-9


def test_pair_sampling_reproducible_and_close():
    rng = np.random.default_rng(1)
    x = rng.random(300)
    y = 0.5 * x + 0.5 * rng.random(300)
    a, na = disagree._pair_disagreement_sampled(x, y, seed=20261031, sample_size=200_000)
    b, nb = disagree._pair_disagreement_sampled(x, y, seed=20261031, sample_size=200_000)
    assert a == b and na == nb  # identical seed -> identical result
    # Forcing the sampled path (threshold below n) flags sampled and the estimate
    # stays close to the exact value.
    h = disagree.headline_disagreement(
        x, y, seed=20261031, threshold=100, sample_size=300_000
    )
    assert h["sampled"] is True
    assert h["n_candidates"] == 300
    assert abs(h["score"] - disagree._pair_disagreement_exact(x, y)) < 0.02


def test_topk_overlap_and_jaccard():
    cand = pd.DataFrame(
        {
            "a": [0, 1, 2, 3],
            "b": [0, 0, 0, 0],
            "D_ensemble": [0.1, 0.2, 0.3, 0.4],
            "D_mfe": [0.4, 0.3, 0.2, 0.1],  # opposite order
        }
    )
    tk = disagree.topk_overlap(cand, (2,))
    assert tk["2"]["overlap_count"] == 0
    assert tk["2"]["overlap_fraction"] == 0.0
    pj = disagree.pareto_jaccard([True, False, True, False], [False, True, False, True])
    assert pj["jaccard"] == 0.0
    pj2 = disagree.pareto_jaccard([True, True, False], [True, False, False])
    assert pj2["intersection"] == 1 and pj2["union"] == 2 and pj2["jaccard"] == 0.5


def test_metrics_deterministic_on_toy():
    diag = load_diagnostics(DIAG)
    cfg = load_config(CFG)
    cfg.folding.kind_default = "DNA"
    _, _, _, _, m1 = disagree.analyze(cfg, TOY, diag)
    cfg2 = load_config(CFG)
    cfg2.folding.kind_default = "DNA"
    _, _, _, _, m2 = disagree.analyze(cfg2, TOY, diag)
    assert m1 == m2
    assert 0.0 <= m1["headline_disagreement"]["score"] <= 1.0


def test_run_disagree_writes_outputs(tmp_path):
    diag = load_diagnostics(DIAG)
    cfg = load_config(CFG)
    cfg.folding.kind_default = "DNA"
    out = tmp_path / "TOY"
    summary = disagree.run_disagree(TOY, "toy", "TOY", cfg, CFG, out, diag)
    assert (out / "disagreement.json").exists()
    assert (out / "disagreement_candidates.csv").exists()
    assert (out / "disagreement_scatter.png").exists()
    assert (out / "manifest.json").exists()
    data = json.loads((out / "disagreement.json").read_text())
    assert "Label-free diagnostic" in data["disclaimer"]
    assert 0.0 <= data["headline_disagreement"]["score"] <= 1.0
    # the per-candidate CSV carries both ranks, no outcome columns
    cols = pd.read_csv(out / "disagreement_candidates.csv").columns
    assert "rank_ensemble" in cols and "rank_mfe" in cols
    assert not any(c.lower() in ("kd_value", "ratio_vs_parent", "status") for c in cols)
