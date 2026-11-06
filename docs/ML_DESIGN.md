# Constrained learning design + learning curves (SYNTHETIC)

> Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

> EXPLORATORY. NOT part of the PREREG method. Labels are SYNTHETIC (a monotone function of the label-free fold features + noise); no real Kd is read.

## Design
Domain knowledge: lower predicted shape change = predicted better, so log affinity-fold-change should be monotone NON-DECREASING in the shape-change features. We encode that as `monotonic_cst = [1, 1, 0, 0]` (order ['length_reduction', 'D_ensemble', 'D_mfe', 'ens_mfe_gap']) on a `HistGradientBoostingRegressor` and compare to the same model without constraints.

## Learning curves on CAP (n_candidates = 2210, synthetic noise 1.0)

| train size | unconstrained R2 | monotone R2 | monotone - unconstrained | unconstrained Spearman | monotone Spearman |
|---|---|---|---|---|---|
| 20 | 0.223 | 0.288 | +0.065 | 0.575 | 0.623 |
| 40 | 0.283 | 0.297 | +0.015 | 0.635 | 0.663 |
| 80 | 0.397 | 0.431 | +0.034 | 0.664 | 0.702 |
| 160 | 0.486 | 0.499 | +0.013 | 0.697 | 0.713 |
| 320 | 0.519 | 0.526 | +0.007 | 0.728 | 0.735 |

![learning curve](ml_learning_curve.png)

## Learning-curve conclusions

- At the smallest training size (20) the monotone constraint changes held-out R2 by +0.065 versus the unconstrained model; the two converge as training data grows. The monotone prior acts as regularization that helps most when data are scarce -- the regime this project is in.
- Both curves rise and plateau as training size grows, the expected behaviour of a consistent learner on a learnable (synthetic) signal; under more noise the plateau is lower (sweep the `--noise`-equivalent in `ml_design.run`).
- This is a synthetic demonstration of the ESTIMATOR, not a result about real aptamers. A real-label evaluation is deferred to ML_PREREG_ADDENDUM_DRAFT.md; data needs are in docs/DATA_REQUIREMENTS.md.

Regenerate with `aptrunc ml-design`.

