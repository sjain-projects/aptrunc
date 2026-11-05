# Post-hoc statistics (Phase B) — original vs corrected

> POST-HOC / EXPLORATORY. The pre-registered PRIMARY AUROCs and per-parent ensemble-minus-MFE differences are UNCHANGED (see docs/RESULTS_PHASE5.md and `results/frozen_primary_snapshot/`). This page only improves the UNCERTAINTY reporting, which was not meaningful at n = 3 parents. Nothing is tuned to outcomes.

## B1 - uncertainty: original vs corrected
| quantity | value | note |
|---|---|---|
| ORIGINAL parent-level bootstrap CI of the mean diff | [0.1, 0.1875] | **NOT a meaningful interval at n=3** (it is essentially the min-max of three numbers) |
| ORIGINAL mean ensemble-minus-MFE | 0.1514 | direction only |
| exact sign-test floor | p = 0.25 | 3/3 positive; the smallest possible value at n=3 is 0.25, so significance is UNREACHABLE (4 parents would floor at 0.125) |

**Corrected (per-parent VARIANT-level paired bootstrap, 10,000 resamples, seed 20261101):**

| parent | AUROC diff (ens - MFE) | 95% variant-bootstrap CI | pos/neg (pairs) | minority n | MFE tie frac | ens tie frac | diff after MFE tie-break |
|---|---|---|---|---|---|---|---|
| ACHE | +0.100 | [-0.1667, 0.3492] | 10/6 (60) | 6 | 0.008 | 0.000 | +0.100 |
| CAP | +0.167 | [0.0, 0.5556] | 7/3 (21) | 3 | 0.333 | 0.000 | +0.048 |
| BP60 | +0.188 | [0.0, 0.5] | 8/3 (24) | 3 | 0.018 | 0.000 | +0.167 |

## B2 - ties and the resolution effect
AUROC and Spearman use mid-rank tie handling (ties contribute 0.5). The MFE-degenerate score is COARSE (its disruption is a fraction k/m, so many candidates tie), while the ensemble score is near-continuous (few ties). A coarse score with many ties is mechanically penalised in AUROC relative to a continuous one (a 'resolution effect'), so part of the ensemble's AUROC advantage may be resolution, not biology. The last column breaks MFE ties by a fixed, outcome-independent rule (fewer deleted nt first) and recomputes the difference: where it shrinks toward 0, the advantage was partly a tie-resolution artefact; where it persists, it was not.

## B3 - 'grouped leave-one-aptamer-out'
No weights are fitted anywhere, so there is no training step and grouped leave-one-aptamer-out reduces to INDEPENDENT per-parent evaluation. There is no cross-validation claim and no train/test leakage by construction. The LOO grouping code is therefore a no-op for this analysis and is documented as such.

## B4 - label-threshold sensitivity + class balance
Results at every pre-registered fold-change threshold (1.5 / 2.0 / 3.0) are in docs/SENSITIVITY.md. Minority-class counts are shown above; any parent with < 3 minority-class variants has an UNRELIABLE AUROC (flagged). The pos/neg pair count behind each AUROC is small (single digits x single digits), which is the real reason the intervals are wide.

## B5 - length confound
Partial Spearman of disruption controlling for length, and length-only vs residual AUROC, are reported per parent in docs/RESULTS_PHASE5.md (CAP retains a beyond-length signal; BP60 does not). A within-length-bin comparison is NOT estimable at this n (bins would hold 1-3 variants).

## B6 - multiple comparisons
This project reports many quantities (3 primary AUROC parents x {ensemble, MFE, length-only, residual}; 5 baselines; Spearman + partial Spearman; a 36-cell sensitivity grid; shuffle-null percentiles). **No multiple-comparison correction was applied; all results are descriptive, not confirmatory.**

Regenerate with `python -m aptrunc.stats_addendum`.

