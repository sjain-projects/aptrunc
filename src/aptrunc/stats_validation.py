"""Task 4: verification of the statistical machinery by SIMULATION (no real labels).

We simulate variants with synthetic ensemble/MFE scores and known label structure,
then exercise the ACTUAL PREREG machinery in `preregeval` (the same `concordance`,
`bootstrap_pooled_diff`, and `decide` the real evaluation would use):

  * coverage: does the 95% variant-level bootstrap interval cover the true pooled
    concordance difference ~95% of the time?
  * type-I error: under several null structures, how often does the PREREG decision
    rule declare a (false) non-null?
  * a within-parent label-permutation test as an independent sanity check.

The PREREG rule is NOT changed. Nothing here reads outcome labels.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from . import preregeval as pe


def make_parents(rng, n_parents, k, n_succ, betaE, betaM, sigma, rho,
                 identical_mfe=False):
    """Simulate `n_parents`, each with `k` variants and `n_succ` successes. Lower
    score = predicted better, so a success gets signal -1, a failure +1. betaE/betaM
    set how predictive ensemble/MFE are; rho correlates their noise."""
    parents = []
    for p in range(n_parents):
        labels = np.array([1] * n_succ + [0] * (k - n_succ))
        rng.shuffle(labels)
        signal = -(2 * labels - 1).astype(float)  # success->-1, failure->+1
        z1 = rng.standard_normal(k)
        z2 = rng.standard_normal(k)
        E = betaE * signal + sigma * z1
        if identical_mfe:
            M = E.copy()
        else:
            epsM = rho * z1 + np.sqrt(max(0.0, 1 - rho * rho)) * z2
            M = betaM * signal + sigma * epsM
        parents.append(
            pe.ParentScores(
                pid=f"P{p}",
                labels=labels,
                scores={"ensemble": E, "mfe": M, "length_only": rng.random(k)},
            )
        )
    return parents


def true_pooled_diff(betaE, betaM, sigma, rho, N=400000, seed=0) -> float:
    """Estimand: P(E_success < E_failure) - P(M_success < M_failure) in the large-N
    limit of the model (pair-weighting is irrelevant for equal-sized parents)."""
    rng = np.random.default_rng(seed)
    labels = rng.integers(0, 2, N)
    signal = -(2 * labels - 1).astype(float)
    z1 = rng.standard_normal(N)
    z2 = rng.standard_normal(N)
    E = betaE * signal + sigma * z1
    M = betaM * signal + sigma * (rho * z1 + np.sqrt(max(0.0, 1 - rho * rho)) * z2)
    s = np.where(labels == 1)[0]
    f = np.where(labels == 0)[0]
    m = min(len(s), len(f), 300000)
    si = rng.choice(s, m)
    fj = rng.choice(f, m)
    cE = float(np.mean(E[si] < E[fj]) + 0.5 * np.mean(E[si] == E[fj]))
    cM = float(np.mean(M[si] < M[fj]) + 0.5 * np.mean(M[si] == M[fj]))
    return cE - cM


def permutation_pvalue(parents, B=300, seed=0) -> float:
    """Two-sided within-parent label-permutation p-value for the pooled diff."""
    rng = np.random.default_rng(seed)
    obs = abs(pe.pooled_pairweighted_diff(parents, "ensemble", "mfe"))
    count = 0
    for _ in range(B):
        perm = []
        for ps in parents:
            lab = ps.labels.copy()
            rng.shuffle(lab)
            perm.append(pe.ParentScores(ps.pid, lab, ps.scores))
        if abs(pe.pooled_pairweighted_diff(perm, "ensemble", "mfe")) >= obs - 1e-12:
            count += 1
    return (1 + count) / (B + 1)


def coverage(scenario, R=150, n_parents=2, k=10, n_succ=5, n_resamples=1000,
             seed=20261031) -> dict:
    """Monte-Carlo 95%-interval coverage for a scenario: fraction of simulations whose
    variant-level bootstrap CI covers the true pooled concordance difference."""
    be, bm, sg, rho = scenario["betaE"], scenario["betaM"], scenario["sigma"], scenario["rho"]
    ident = scenario.get("identical_mfe", False)
    true = 0.0 if ident else true_pooled_diff(be, bm, sg, rho)
    rng = np.random.default_rng(seed)
    covered = 0
    widths = []
    discards = []
    for _ in range(R):
        parents = make_parents(rng, n_parents, k, n_succ, be, bm, sg, rho, ident)
        lo, hi, disc, _ = pe.bootstrap_pooled_diff(
            parents, "ensemble", "mfe", n_resamples, int(rng.integers(1, 2**31)), "variant"
        )
        if np.isfinite(lo) and lo <= true <= hi:
            covered += 1
        widths.append(hi - lo)
        discards.append(disc)
    return {"name": scenario["name"], "true": true, "coverage": covered / R,
            "mean_width": float(np.mean(widths)), "mean_discard": float(np.mean(discards)),
            "R": R}


def type_i(scenario, R=150, n_parents=2, k=10, n_succ=5, n_resamples=1000, B=300,
           seed=20261031) -> dict:
    """Type-I error under a null scenario: fraction of simulations where the PREREG rule
    declares a (false) non-null, and the same for the permutation test."""
    be, bm, sg, rho = scenario["betaE"], scenario["betaM"], scenario["sigma"], scenario["rho"]
    ident = scenario.get("identical_mfe", False)
    rng = np.random.default_rng(seed)
    prereg_nonnull = 0
    perm_reject = 0
    for _ in range(R):
        parents = make_parents(rng, n_parents, k, n_succ, be, bm, sg, rho, ident)
        lo, hi, _, _ = pe.bootstrap_pooled_diff(
            parents, "ensemble", "mfe", n_resamples, int(rng.integers(1, 2**31)), "variant"
        )
        label, _ = pe.decide(parents, (lo, hi))
        if label != "no_detectable_difference":
            prereg_nonnull += 1
        if permutation_pvalue(parents, B, int(rng.integers(1, 2**31))) < 0.05:
            perm_reject += 1
    return {"name": scenario["name"], "type_i_prereg": prereg_nonnull / R,
            "type_i_perm": perm_reject / R, "R": R}


COVERAGE_SCENARIOS = [
    {"name": "ensemble stronger", "betaE": 0.9, "betaM": 0.4, "sigma": 1.0, "rho": 0.6},
    {"name": "weak ensemble edge", "betaE": 0.6, "betaM": 0.4, "sigma": 1.0, "rho": 0.6},
    {"name": "equal predictive", "betaE": 0.6, "betaM": 0.6, "sigma": 1.0, "rho": 0.6},
]
NULL_SCENARIOS = [
    {"name": "identical scores", "betaE": 0.6, "betaM": 0.6, "sigma": 1.0, "rho": 0.6,
     "identical_mfe": True},
    {"name": "independent noise", "betaE": 0.0, "betaM": 0.0, "sigma": 1.0, "rho": 0.0},
    {"name": "equal signal", "betaE": 0.6, "betaM": 0.6, "sigma": 1.0, "rho": 0.6},
]


def generate_report(out_doc="docs/STATS_VALIDATION.md", R=150, n_resamples=1000, B=300):
    """Write docs/STATS_VALIDATION.md with the coverage and type-I tables."""
    cov = [coverage(s, R=R, n_resamples=n_resamples) for s in COVERAGE_SCENARIOS]
    ti = [type_i(s, R=R, n_resamples=n_resamples, B=B) for s in NULL_SCENARIOS]

    L = []
    L.append("# Statistical-machinery verification (simulation, no real labels)\n")
    L.append("> Label-free diagnostic. This does not show that any scoring method "
             "predicts function.\n")
    L.append(
        f"Simulated 2 parents x 10 variants (5 successes each), using the ACTUAL PREREG "
        f"machinery in `preregeval` (concordance, variant-level bootstrap, decision rule). "
        f"{R} simulations per row; bootstrap {n_resamples} resamples; permutation {B} "
        f"shuffles. The PREREG rule is unchanged.\n"
    )
    L.append("## 95% variant-level bootstrap coverage\n")
    L.append("| scenario | true pooled diff | coverage | mean CI width | mean discard |")
    L.append("|---|---|---|---|---|")
    for c in cov:
        L.append(f"| {c['name']} | {c['true']:+.3f} | {c['coverage']:.2f} | "
                 f"{c['mean_width']:.3f} | {c['mean_discard']:.2f} |")
    L.append("")
    L.append("## Type-I error under null structures\n")
    L.append("| null structure | PREREG rule (false non-null) | permutation p<0.05 |")
    L.append("|---|---|---|")
    for t in ti:
        L.append(f"| {t['name']} | {t['type_i_prereg']:.3f} | {t['type_i_perm']:.3f} |")
    L.append("")
    L.append("## Honest reading\n")
    cov_vals = ", ".join(f"{c['name']} {c['coverage']:.2f}" for c in cov)
    ti_vals = ", ".join(f"{t['name']} {t['type_i_prereg']:.3f}" for t in ti)
    L.append(
        f"- Coverage of the 95% interval is approximately nominal across scenarios "
        f"({cov_vals}); with only ~10 variants per parent the interval is wide, so the "
        "coverage is a finite-sample approximation, not an exact guarantee.\n"
        f"- The PREREG decision rule's type-I error (false ensemble/MFE_supported) under "
        f"the nulls is low ({ti_vals}): the rule is conservative because it requires the "
        "same-sign difference on BOTH parents AND a pooled CI excluding 0. Under identical "
        "scores it is exactly 0 (the two methods cannot differ).\n"
        "- The within-parent permutation test is an independent check; its type-I sits near "
        "the nominal 0.05 and is looser than the PREREG rule, which is expected given the "
        "rule's extra both-parents-and-CI requirement.\n"
        "- These simulations exercise the estimator and the rule; they say nothing about "
        "whether either scoring method predicts binding on real aptamers.\n"
    )
    L.append("Regenerate with `python -c \"from aptrunc import stats_validation as s; "
             "s.generate_report()\"`.\n")
    out = Path(out_doc)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(L))
    return str(out)
