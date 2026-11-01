# ML PREREG ADDENDUM — DRAFT (constrained learner)

> **DRAFT. NOT FROZEN. NOT part of the current pre-registration.** Proposes how a monotone-constrained learner WOULD be pre-registered. The current code (`src/aptrunc/ml_design.py`) only runs on SYNTHETIC labels and reads no real Kd.

> Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

## Fixed model (to freeze before any real label)
- **Features (label-free, fixed):** length_reduction, D_ensemble, D_mfe, ens_mfe_gap.
- **Model:** `HistGradientBoostingRegressor` with monotonic constraints [1, 1, 0, 0] (non-decreasing in length reduction and ensemble shape change, free otherwise), fixed hyperparameters (max_depth 3, max_iter 200, min_samples_leaf 5, learning_rate 0.1).
- **Primary comparison:** monotone-constrained vs unconstrained, by held-out Spearman, to test whether the monotone prior helps in the small-sample regime.
## Protocol
1. Leave-one-PARENT-out cross-validation (no parent in both train and test).
2. Target: log10 Kd(truncation)/Kd(parent), one fixed buffer per parent.
3. Primary metric: held-out Spearman with a bootstrap CI; null = permuted labels; pre-registered success threshold.
4. Report the learning curve (held-out metric vs #training parents) and the projected #parents needed, consistent with docs/UT_POWER_PROJECTION.md.
## Guardrails
- Real labels are read ONLY at this evaluation; never for feature construction, candidate selection, the knee, or any threshold.
- Predictions are frozen (like `predictions.json`) before evaluation; hyperparameters and constraints are fixed in advance and not tuned on outcomes.

