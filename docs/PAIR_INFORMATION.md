# Pair information at the measured coordinates (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

Using ONLY the measured variants' (start, end) coordinates (never Kd, ratio, or status), this asks how much the ensemble-minus-MFE pairwise concordance could ever differ from 0 at these coordinates, for ANY labeling.

## Summary

Correlations are Spearman / Kendall vs fraction deleted. `ens~MFE` is the rank agreement between the two disruption scores at these coordinates. `diff pairs` = variant pairs the two scores order differently (the only pairs that can move the ensemble-minus-MFE concordance).

| parent | n | #variants | ensemble | MFE | length_only | ens~MFE (Sp/Kd) | diff pairs |
|---|---|---|---|---|---|---|---|
| CAP | 80 | 10 | 0.552 / 0.349 | 0.658 / 0.518 | 1.000 / 1.000 | 0.827 / 0.719 | 7/45 (0.156) |
| BP60 | 60 | 11 | 0.654 / 0.455 | 0.570 / 0.294 | 1.000 / 1.000 | 0.879 / 0.697 | 9/55 (0.164) |

## CAP — Chloramphenicol aptamer (Mehta 2011) (DNA, n=80)

| variant | start-end | length | fraction deleted | D_ensemble | D_mfe | length_only |
|---|---|---|---|---|---|---|
| CAP_seq2 | 6-80 | 75 | 0.062 | 0.0559 | 0.0000 | 0.062 |
| CAP_seq3 | 1-75 | 75 | 0.062 | 0.2605 | 0.1733 | 0.062 |
| CAP_seq4 | 6-75 | 70 | 0.125 | 0.2628 | 0.1857 | 0.125 |
| CAP_seq5 | 21-80 | 60 | 0.250 | 0.2036 | 0.1333 | 0.250 |
| CAP_seq6 | 1-60 | 60 | 0.250 | 0.2388 | 0.3500 | 0.250 |
| CAP_seq7 | 21-60 | 40 | 0.500 | 0.4913 | 0.7250 | 0.500 |
| CAP_seq8 | 31-80 | 50 | 0.375 | 0.0581 | 0.0000 | 0.375 |
| CAP_seq9 | 1-50 | 50 | 0.375 | 0.1629 | 0.2000 | 0.375 |
| CAP_seq10 | 31-50 | 20 | 0.750 | 0.4239 | 0.5000 | 0.750 |
| CAP_seq11 | 41-80 | 40 | 0.500 | 0.3585 | 0.3250 | 0.500 |

Differently-ordered variant pairs: **7 of 45** (0.156) — strict-opposite 6, one-side-tie 1.
  Pairs: CAP_seq2~CAP_seq8 (one_side_tie), CAP_seq3~CAP_seq6 (strict_opposite), CAP_seq3~CAP_seq9 (strict_opposite), CAP_seq4~CAP_seq6 (strict_opposite), CAP_seq4~CAP_seq9 (strict_opposite), CAP_seq5~CAP_seq9 (strict_opposite), CAP_seq6~CAP_seq11 (strict_opposite).

## BP60 — Bisphenol A aptamer BP60 (DNA, n=60)

| variant | start-end | length | fraction deleted | D_ensemble | D_mfe | length_only |
|---|---|---|---|---|---|---|
| BP55 | 1-55 | 55 | 0.083 | 0.1278 | 0.0727 | 0.083 |
| BP50 | 1-50 | 50 | 0.167 | 0.1188 | 0.0800 | 0.167 |
| BP45 | 1-45 | 45 | 0.250 | 0.1294 | 0.0889 | 0.250 |
| BP40 | 1-40 | 40 | 0.333 | 0.0325 | 0.0250 | 0.333 |
| BP35 | 1-35 | 35 | 0.417 | 0.0350 | 0.0000 | 0.417 |
| BP34 | 2-35 | 34 | 0.433 | 0.0797 | 0.0000 | 0.433 |
| BP33 | 1-33 | 33 | 0.450 | 0.4439 | 0.7576 | 0.450 |
| BP31 | 2-32 | 31 | 0.483 | 0.4036 | 0.7419 | 0.483 |
| BP29 | 3-31 | 29 | 0.517 | 0.4344 | 0.7586 | 0.517 |
| BP27 | 4-30 | 27 | 0.550 | 0.4442 | 0.7407 | 0.550 |
| BP25 | 5-29 | 25 | 0.583 | 0.4246 | 0.7200 | 0.583 |

Differently-ordered variant pairs: **9 of 55** (0.164) — strict-opposite 8, one-side-tie 1.
  Pairs: BP55~BP50 (strict_opposite), BP40~BP35 (strict_opposite), BP40~BP34 (strict_opposite), BP35~BP34 (one_side_tie), BP33~BP29 (strict_opposite), BP33~BP27 (strict_opposite), BP31~BP27 (strict_opposite), BP31~BP25 (strict_opposite), BP29~BP27 (strict_opposite).

## What this bounds, and whether it explains the near-zero power

The PREREG primary metric is pairwise concordance over (success, failure) variant pairs. For a pair both scores order the same way, the ensemble and MFE concordance contributions are identical, so the pair cancels in the ensemble-minus-MFE difference. Therefore:

- The ensemble-minus-MFE concordance difference at these coordinates is carried ENTIRELY by the differently-ordered pairs above. Every other pair contributes 0 to the difference for any labeling.
- If a parent has **0** differently-ordered pairs, the ensemble and MFE concordances are equal for EVERY possible success/failure labeling, so the per-parent difference d_p is pinned at exactly 0 no matter what the real Kd values are.
- With d differently-ordered pairs out of P total, the absolute ensemble-minus-MFE concordance difference cannot exceed d / (number of success-failure pairs) for any labeling; the differently-ordered pairs are the only ones that can ever straddle success and failure.

**CAP**: 7/45 differently-ordered pairs; the two scores order 84% of pairs identically (those cancel exactly). Only those 7 pairs can move the ensemble-minus-MFE concordance, and only when one of them straddles a success and a failure.

**BP60**: 9/55 differently-ordered pairs; the two scores order 84% of pairs identically (those cancel exactly). Only those 9 pairs can move the ensemble-minus-MFE concordance, and only when one of them straddles a success and a failure.

### Does the bound already explain the near-zero power?

**Plainly: partly.** Neither parent has zero differently-ordered pairs, so the bound does not force the per-parent difference d_p to be exactly 0. But it does most of the work: the two scores order the large majority of variant pairs identically (see CAP and BP60 above), and those pairs cancel exactly in the ensemble-minus-MFE difference. Only a handful of pairs per parent can carry any difference, and only if they happen to straddle success and failure. Combined with n = 2 parents, the within-parent variant bootstrap, and the rule's requirement of a same-sign difference on BOTH parents with a pooled CI excluding 0, that leaves very little power, matching the ~0 power the synthetic study found. The remaining cause is small n, not label noise.

The label-free fix is to screen additional candidate parents BEFORE seeing any labels, for coordinates where the ensemble and MFE scores order the measured variants DIFFERENTLY (many differently-ordered pairs). That is what the screening tool ranks on (see `docs/PARENT_SELECTION.md`).

Regenerate with `python -m aptrunc.pair_information`.
