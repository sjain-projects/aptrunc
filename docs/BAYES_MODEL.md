# Bayesian hierarchical model + coverage check (SYNTHETIC)

> Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

A partial-pooling model for a per-parent effect (e.g. a truncation's log affinity-fold-change), to be used only with the pre-registered real-label protocol (PREREG_ADDENDUM_DRAFT.md). Here it is exercised on SYNTHETIC data to check that its credible intervals are calibrated.

## Model
```
y_g | theta_g ~ Normal(theta_g, sigma_g^2)     # per-parent noisy estimate
theta_g | mu, tau ~ Normal(mu, tau^2)          # parents share a population
mu ~ Normal(0, large),  tau^2 ~ InverseGamma(1, 1)
```
Inference: a vectorized Gibbs sampler (numpy only; `src/aptrunc/bayes.py`).

## Coverage of the credible interval (SYNTHETIC)
400 synthetic datasets, 8 parents, true mu=0.0, tau=1.0, heterogeneous sigma [0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 0.7, 1.1]. Empirical coverage should track the nominal level.

| nominal | theta_g coverage | mu coverage |
|---|---|---|
| 50% | 50.3% | 47.8% |
| 80% | 80.1% | 79.2% |
| 90% | 90.3% | 87.0% |
| 95% | 94.8% | 93.8% |

## Partial pooling (shrinkage), SYNTHETIC

True per-parent effects [1.0, 1.0, 1.0, -1.0, -1.0, -1.0] with sigma [0.5, 1.0, 2.0, 0.5, 1.0, 2.0]. Noisy estimates y = [2.017, 0.025, 1.032, -0.564, -1.142, 0.458] shrink to posterior means [1.689, 0.153, 0.472, -0.403, -0.489, 0.338] (global mu posterior mean 0.292): high-sigma parents are pulled more strongly toward the shared mean.

## Reading

- The theta_g credible intervals are calibrated: empirical coverage tracks the nominal level, because the model is correctly specified for the synthetic data (the parents' prior matches how theta_g was drawn). The mu coverage is close to nominal with only a handful of parents; it is the quantity most sensitive to the tau^2 prior.
- Partial pooling gives more stable per-parent estimates than treating each parent alone, exactly the regime of this project (few parents, noisy effects).
- This is a property of the model on synthetic data. It is not evidence about real aptamers, and no real label was used.

Regenerate with `aptrunc bayes`.

