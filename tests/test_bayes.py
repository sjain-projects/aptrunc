"""Phase D4 tests: Bayesian hierarchical model + synthetic coverage."""
import re
from pathlib import Path

import numpy as np

from aptrunc import bayes

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs" / "BAYES_MODEL.md"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def test_gibbs_shapes_and_sanity():
    y = np.array([1.0, -1.0, 0.5, 2.0])
    sigma = np.array([0.3, 0.3, 0.3, 0.3])
    post = bayes.gibbs(y, sigma, n_draws=1500, burn=500, seed=1)
    assert post["theta"].shape == (1500, 4)
    assert post["mu"].shape == (1500,) and post["tau"].shape == (1500,)
    # low-noise estimates: posterior theta means stay near the data
    assert np.allclose(post["theta"].mean(axis=0), y, atol=0.6)
    assert (post["tau"] > 0).all()


def test_credible_interval_orders():
    s = np.random.default_rng(0).normal(size=(2000, 3))
    lo, hi = bayes.credible_interval(s, 0.9)
    assert (lo < hi).all()
    # ~90% of draws fall inside their own 90% interval
    frac = np.mean((s >= lo) & (s <= hi))
    assert 0.86 <= frac <= 0.94


def test_coverage_near_nominal():
    cov = bayes.coverage_study(n_datasets=150, n_draws=300, burn=100, seed=7)
    # theta_g coverage should track the nominal level (correctly specified model)
    assert abs(cov["coverage_theta"]["0.9"] - 0.9) < 0.05
    assert abs(cov["coverage_theta"]["0.5"] - 0.5) < 0.06
    assert abs(cov["coverage_theta"]["0.95"] - 0.95) < 0.04


def test_coverage_deterministic():
    a = bayes.coverage_study(n_datasets=80, n_draws=200, burn=80, seed=3)
    b = bayes.coverage_study(n_datasets=80, n_draws=200, burn=80, seed=3)
    assert a["coverage_theta"] == b["coverage_theta"]


def test_shrinkage_high_sigma_pulled_more():
    shr = bayes.shrinkage_example(seed=5)
    sigma = np.array(shr["sigma"])
    y = np.array(shr["y"])
    theta = np.array(shr["theta_posterior_mean"])
    mu = shr["global_mu_posterior_mean"]
    # shrinkage ratio |theta-mu|/|y-mu|: smaller = shrunk more
    ratio = np.abs(theta - mu) / np.maximum(np.abs(y - mu), 1e-6)
    hi = ratio[sigma == 2.0].mean()
    lo = ratio[sigma == 0.5].mean()
    assert hi < lo   # high-sigma parents shrink more toward the shared mean


def test_committed_doc_ok():
    text = DOC.read_text()
    assert "not evidence about real aptamers" in text
    assert "theta_g coverage" in text and "InverseGamma" in text
    assert BANNED.search(text) is None
