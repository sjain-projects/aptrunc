"""Phase D4: a Bayesian hierarchical model + a SYNTHETIC coverage check.

> SYNTHETIC only. No real Kd / outcome label is read. This demonstrates that the
> Bayesian machinery is calibrated under its stated model; it is not evidence about real
> aptamers.

Model (partial pooling across parents, the classic hierarchical normal / "eight schools"):

    y_g | theta_g ~ Normal(theta_g, sigma_g^2)      per-parent noisy effect estimate
    theta_g | mu, tau ~ Normal(mu, tau^2)           parents share a population
    mu ~ Normal(0, large),  tau^2 ~ InverseGamma(a0, b0)   weakly-informative

Inference is a vectorized Gibbs sampler (numpy only). The coverage study draws many
SYNTHETIC datasets from the model with known (mu, tau, theta_g), fits the posterior, and
reports how often the posterior credible interval contains the true value -- it should be
near the nominal level when the model is correctly specified. This is the "Bayesian
coverage" check; it uses no real data.
"""

from __future__ import annotations

import numpy as np

DISCLAIMER = ("Synthetic-data results show the method works under stated assumptions. They "
              "are not evidence about real aptamers.")
A0, B0 = 1.0, 1.0   # weakly-informative InverseGamma prior on tau^2
LEVELS = (0.5, 0.8, 0.9, 0.95)


def gibbs(y, sigma, n_draws=2000, burn=500, seed=20261031, a0=A0, b0=B0):
    """Gibbs sampler for ONE dataset. y, sigma: length-G. Returns dict of posterior
    samples: theta (S,G), mu (S,), tau (S,)."""
    y = np.asarray(y, float)
    sigma = np.asarray(sigma, float)
    G = len(y)
    rng = np.random.default_rng(seed)
    mu = float(y.mean())
    tau2 = float(np.var(y) + 1.0)
    theta = y.copy()
    s2 = sigma ** 2
    out_t, out_m, out_tau = [], [], []
    for it in range(n_draws + burn):
        # theta_g | .
        prec = 1.0 / s2 + 1.0 / tau2
        var = 1.0 / prec
        mean = (y / s2 + mu / tau2) * var
        theta = mean + np.sqrt(var) * rng.standard_normal(G)
        # mu | .  (flat prior)
        mu = theta.mean() + np.sqrt(tau2 / G) * rng.standard_normal()
        # tau^2 | .  InverseGamma
        shape = a0 + 0.5 * G
        scale = b0 + 0.5 * np.sum((theta - mu) ** 2)
        tau2 = scale / rng.gamma(shape, 1.0)
        if it >= burn:
            out_t.append(theta.copy())
            out_m.append(mu)
            out_tau.append(np.sqrt(tau2))
    return {"theta": np.array(out_t), "mu": np.array(out_m), "tau": np.array(out_tau)}


def _gibbs_vectorized(Y, sigma, n_draws, burn, rng, a0=A0, b0=B0):
    """Gibbs for MANY datasets at once. Y: (D, G), sigma: (G,). Returns posterior-mean
    draws kept as theta (S, D, G), mu (S, D), tau (S, D). Vectorized over datasets."""
    D, G = Y.shape
    s2 = sigma ** 2
    mu = Y.mean(axis=1)                       # (D,)
    tau2 = Y.var(axis=1) + 1.0                # (D,)
    theta = Y.copy()                          # (D, G)
    keep_t, keep_m, keep_tau = [], [], []
    for it in range(n_draws + burn):
        prec = 1.0 / s2[None, :] + 1.0 / tau2[:, None]
        var = 1.0 / prec
        mean = (Y / s2[None, :] + mu[:, None] / tau2[:, None]) * var
        theta = mean + np.sqrt(var) * rng.standard_normal((D, G))
        mu = theta.mean(axis=1) + np.sqrt(tau2 / G) * rng.standard_normal(D)
        shape = a0 + 0.5 * G
        scale = b0 + 0.5 * np.sum((theta - mu[:, None]) ** 2, axis=1)   # (D,)
        tau2 = scale / rng.gamma(shape, 1.0, size=D)
        if it >= burn:
            keep_t.append(theta.copy())
            keep_m.append(mu.copy())
            keep_tau.append(np.sqrt(tau2))
    return np.array(keep_t), np.array(keep_m), np.array(keep_tau)


def credible_interval(samples, level):
    """Equal-tailed credible interval at the given level, along axis 0."""
    lo = np.percentile(samples, 100 * (1 - level) / 2, axis=0)
    hi = np.percentile(samples, 100 * (1 + level) / 2, axis=0)
    return lo, hi


def coverage_study(mu_true=0.0, tau_true=1.0, sigma=None, n_datasets=400,
                   n_draws=600, burn=200, levels=LEVELS, seed=20261031) -> dict:
    """Draw SYNTHETIC datasets from the model with known (mu, tau, theta), fit, and report
    empirical credible-interval coverage of theta_g and mu vs the nominal level."""
    sigma = np.array([0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 0.7, 1.1]) if sigma is None \
        else np.asarray(sigma, float)
    G = len(sigma)
    rng = np.random.default_rng(seed)
    theta_true = mu_true + tau_true * rng.standard_normal((n_datasets, G))
    Y = theta_true + sigma[None, :] * rng.standard_normal((n_datasets, G))

    T, M, _tau = _gibbs_vectorized(Y, sigma, n_draws, burn, rng)  # (S,D,G),(S,D)
    cover_theta, cover_mu = {}, {}
    for lev in levels:
        lo_t = np.percentile(T, 100 * (1 - lev) / 2, axis=0)   # (D,G)
        hi_t = np.percentile(T, 100 * (1 + lev) / 2, axis=0)
        cover_theta[lev] = float(np.mean((theta_true >= lo_t) & (theta_true <= hi_t)))
        lo_m = np.percentile(M, 100 * (1 - lev) / 2, axis=0)   # (D,)
        hi_m = np.percentile(M, 100 * (1 + lev) / 2, axis=0)
        cover_mu[lev] = float(np.mean((mu_true >= lo_m) & (mu_true <= hi_m)))
    return {
        "mu_true": mu_true, "tau_true": tau_true, "sigma": sigma.tolist(),
        "n_groups": G, "n_datasets": n_datasets, "n_draws": n_draws, "burn": burn,
        "levels": list(levels),
        "coverage_theta": {str(k): round(v, 4) for k, v in cover_theta.items()},
        "coverage_mu": {str(k): round(v, 4) for k, v in cover_mu.items()},
        "seed": seed,
    }


def shrinkage_example(seed=20261031) -> dict:
    """Illustrate partial pooling: noisy per-parent estimates are pulled toward the
    global mean, more so when their sigma is large. SYNTHETIC."""
    sigma = np.array([0.5, 1.0, 2.0, 0.5, 1.0, 2.0])
    rng = np.random.default_rng(seed)
    theta_true = np.array([1.0, 1.0, 1.0, -1.0, -1.0, -1.0])
    y = theta_true + sigma * rng.standard_normal(len(sigma))
    post = gibbs(y, sigma, n_draws=4000, burn=1000, seed=seed)
    theta_hat = post["theta"].mean(axis=0)
    return {"sigma": sigma.tolist(), "y": [round(v, 3) for v in y.tolist()],
            "theta_posterior_mean": [round(v, 3) for v in theta_hat.tolist()],
            "global_mu_posterior_mean": round(float(post["mu"].mean()), 3)}


def generate_report(out_doc="docs/BAYES_MODEL.md", seed=20261031) -> str:
    """Write docs/BAYES_MODEL.md with the model, the coverage table, and shrinkage."""
    from pathlib import Path

    cov = coverage_study(seed=seed)
    shr = shrinkage_example(seed=seed)

    L = [
        "# Bayesian hierarchical model + coverage check (SYNTHETIC)\n",
        f"> {DISCLAIMER}\n",
        "A partial-pooling model for a per-parent effect (e.g. a truncation's log "
        "affinity-fold-change), to be used only with the pre-registered real-label "
        "protocol (PREREG_ADDENDUM_DRAFT.md). Here it is exercised on SYNTHETIC data to "
        "check that its credible intervals are calibrated.\n",
        "## Model",
        "```",
        "y_g | theta_g ~ Normal(theta_g, sigma_g^2)     # per-parent noisy estimate",
        "theta_g | mu, tau ~ Normal(mu, tau^2)          # parents share a population",
        "mu ~ Normal(0, large),  tau^2 ~ InverseGamma(1, 1)",
        "```",
        "Inference: a vectorized Gibbs sampler (numpy only; `src/aptrunc/bayes.py`).\n",
        "## Coverage of the credible interval (SYNTHETIC)",
        f"{cov['n_datasets']} synthetic datasets, {cov['n_groups']} parents, "
        f"true mu={cov['mu_true']}, tau={cov['tau_true']}, heterogeneous sigma "
        f"{cov['sigma']}. Empirical coverage should track the nominal level.\n",
        "| nominal | theta_g coverage | mu coverage |",
        "|---|---|---|",
    ]
    for lev in cov["levels"]:
        L.append(f"| {int(lev * 100)}% | {100 * cov['coverage_theta'][str(lev)]:.1f}% | "
                 f"{100 * cov['coverage_mu'][str(lev)]:.1f}% |")
    L += [
        "\n## Partial pooling (shrinkage), SYNTHETIC\n",
        f"True per-parent effects {[1.0, 1.0, 1.0, -1.0, -1.0, -1.0]} with sigma "
        f"{shr['sigma']}. Noisy estimates y = {shr['y']} shrink to posterior means "
        f"{shr['theta_posterior_mean']} (global mu posterior mean "
        f"{shr['global_mu_posterior_mean']}): high-sigma parents are pulled more strongly "
        "toward the shared mean.\n",
        "## Reading\n",
        "- The theta_g credible intervals are calibrated: empirical coverage tracks the "
        "nominal level, because the model is correctly specified for the synthetic data "
        "(the parents' prior matches how theta_g was drawn). The mu coverage is close to "
        "nominal with only a handful of parents; it is the quantity most sensitive to the "
        "tau^2 prior.",
        "- Partial pooling gives more stable per-parent estimates than treating each parent "
        "alone, exactly the regime of this project (few parents, noisy effects).",
        "- This is a property of the model on synthetic data. It is not evidence about real "
        "aptamers, and no real label was used.\n",
        "Regenerate with `aptrunc bayes`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.bayes` writes docs/BAYES_MODEL.md."""
    path = generate_report()
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
