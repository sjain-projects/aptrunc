# Data requirements to actually train/evaluate the predictor

> Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

The constrained learner is demonstrated on SYNTHETIC labels. Training or evaluating it on REAL affinity fold-changes would require data the project does not yet have, and must follow the pre-registered protocol (ML_PREREG_ADDENDUM_DRAFT.md). Requirements:

- **Parents:** many more than the current 2 rich terminal series. The synthetic power projection (docs/UT_POWER_PROJECTION.md) and the learning curves here both show the small-sample regime is the binding constraint; leave-one-PARENT-out CV needs enough parents that each held-out fold is informative.
- **Variants per parent:** a terminal truncation series with measured Kd for each, under ONE fixed buffer/temperature per parent (docs/WETLAB_PROTOCOL.md).
- **Measurement quality:** replicate Kd with reported error; censored/no-binding handled by the PREREG rule. Noisy labels flatten the learning curve (shown here by sweeping synthetic noise).
- **Label hygiene:** real labels enter ONLY at the pre-registered evaluation; they never touch feature construction, candidate selection, the knee, or any threshold.
- **Features:** the fixed label-free fold features (length_reduction, D_ensemble, D_mfe, ens_mfe_gap); adding features requires a new pre-registration.

Regenerate with `aptrunc ml-design`.

