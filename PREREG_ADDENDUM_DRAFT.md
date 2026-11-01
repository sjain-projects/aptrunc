# PREREG ADDENDUM — DRAFT (affinity-fold-change predictor)

> **DRAFT. NOT FROZEN. NOT part of the current pre-registration.** It proposes how an affinity-fold-change predictor WOULD be pre-registered and evaluated against real labels in the future. The current code (`src/aptrunc/affinity_fold.py`) only demonstrates the fitting machinery on SYNTHETIC labels and reads no real Kd.

> Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

## Motivation
The project ranks truncations by predicted shape change. A natural question is whether a simple model over label-free fold features can predict the affinity FOLD-CHANGE Kd(truncation)/Kd(parent). Fitting such a model on real labels must be pre-registered so it cannot leak into selection or be tuned on outcomes.

## Proposed protocol (to be frozen BEFORE touching any real label)
1. **Features (label-free, fixed):** length reduction, ensemble predicted shape change, MFE predicted shape change, and the ensemble-MFE gap, computed by `affinity_fold.feature_table`. No feature may use an affinity value.
2. **Target:** log10 Kd(truncation)/Kd(parent), measured under one fixed buffer per parent (see docs/WETLAB_PROTOCOL.md). Censored values follow the PREREG rule.
3. **Model:** ordinary least squares on standardized features (and, as a pre-registered secondary, the monotone-constrained model of docs/ML_DESIGN.md).
4. **Split:** leave-one-PARENT-out cross-validation, so no parent appears in both train and test. Report per-parent held-out R2 and Spearman.
5. **Primary metric + success criterion:** held-out Spearman between predicted and observed log fold-change, with a pre-registered threshold and a bootstrap CI; the null is permuted labels.
6. **Guardrails:** real labels are read ONLY at this evaluation step; they never feed candidate selection, ranking, the knee, or any threshold. Predictions are frozen (as in `predictions.json`) before the evaluation is run.

## Current status
Only the synthetic-label recovery demo is implemented (docs/AFFINITY_FOLD.md): it confirms the estimator recovers a KNOWN synthetic relationship at low noise and degrades at high noise. No real aptamer label has been used.

