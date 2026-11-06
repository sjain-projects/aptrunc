# Exploratory affinity-fold-change predictor (SYNTHETIC labels)

> Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

> EXPLORATORY. NOT part of the PREREG method. The labels are SYNTHETIC (a known linear function of the label-free fold features plus Gaussian noise); no real Kd is read. This shows the fitting machinery recovers a known relationship, not that the features predict real affinity.

## Setup
Features (label-free): length_reduction, D_ensemble, D_mfe, ens_mfe_gap. Synthetic truth (standardized coefficients): {'length_reduction': 0.5, 'D_ensemble': 1.0, 'D_mfe': 0.0, 'ens_mfe_gap': 0.0}. We generate synthetic log fold-change = standardized-X @ beta + noise, fit OLS on a 70% train split, and evaluate on the 30% held-out split. A future REAL-label evaluation is deferred to the draft `PREREG_ADDENDUM_DRAFT.md`.

## Synthetic recovery (held-out) as noise grows

### CAP (n_candidates = 2210)

| noise (SD) | test R2 | test Spearman | coef recovery corr |
|---|---|---|---|
| 0.25 | 0.965 | 0.978 | 1.000 |
| 1 | 0.632 | 0.782 | 0.998 |
| 4 | 0.099 | 0.305 | 0.965 |

### BP60 (n_candidates = 1080)

| noise (SD) | test R2 | test Spearman | coef recovery corr |
|---|---|---|---|
| 0.25 | 0.958 | 0.962 | 0.999 |
| 1 | 0.585 | 0.693 | 0.986 |
| 4 | 0.060 | 0.227 | 0.588 |

## Reading

- At low noise the held-out R2 and Spearman are high and the fitted coefficients recover the synthetic truth direction (coef recovery corr near 1); at high noise both collapse. That is the expected behaviour of a correct estimator and says nothing about real aptamers.
- The features are label-free, so this predictor could in principle be evaluated against real fold-changes LATER, but only under the pre-registered protocol in `PREREG_ADDENDUM_DRAFT.md`, never feeding selection or tuning.

Regenerate with `aptrunc affinity-fold --all`.

