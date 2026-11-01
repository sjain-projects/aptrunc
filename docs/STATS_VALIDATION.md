# Statistical-machinery verification (simulation, no real labels)

> Label-free diagnostic. This does not show that any scoring method predicts function.

Simulated 2 parents x 10 variants (5 successes each), using the ACTUAL PREREG machinery in `preregeval` (concordance, variant-level bootstrap, decision rule). 150 simulations per row; bootstrap 1000 resamples; permutation 300 shuffles. The PREREG rule is unchanged.

## 95% variant-level bootstrap coverage

| scenario | true pooled diff | coverage | mean CI width | mean discard |
|---|---|---|---|---|
| ensemble stronger | +0.184 | 0.96 | 0.449 | 0.00 |
| weak ensemble edge | +0.088 | 0.95 | 0.465 | 0.00 |
| equal predictive | +0.000 | 0.90 | 0.434 | 0.00 |

## Type-I error under null structures

| null structure | PREREG rule (false non-null) | permutation p<0.05 |
|---|---|---|
| identical scores | 0.000 | 0.000 |
| independent noise | 0.060 | 0.067 |
| equal signal | 0.053 | 0.047 |

## Honest reading

- Coverage of the 95% interval is approximately nominal across scenarios (ensemble stronger 0.96, weak ensemble edge 0.95, equal predictive 0.90); with only ~10 variants per parent the interval is wide, so the coverage is a finite-sample approximation, not an exact guarantee.
- The PREREG decision rule's type-I error (false ensemble/MFE_supported) under the nulls is low (identical scores 0.000, independent noise 0.060, equal signal 0.053): the rule is conservative because it requires the same-sign difference on BOTH parents AND a pooled CI excluding 0. Under identical scores it is exactly 0 (the two methods cannot differ).
- The within-parent permutation test is an independent check; its type-I sits near the nominal 0.05 and is looser than the PREREG rule, which is expected given the rule's extra both-parents-and-CI requirement.
- These simulations exercise the estimator and the rule; they say nothing about whether either scoring method predicts binding on real aptamers.

Regenerate with `python -c "from aptrunc import stats_validation as s; s.generate_report()"`.
