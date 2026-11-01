# Exactness vs exhaustive enumeration (ViennaRNA cross-check)

> Label-free diagnostic. This does not show that any scoring method predicts function.

For short sequences (n <= 16) every nested canonical structure is enumerated independently and given exact Boltzmann weights, then compared to ViennaRNA 2.7.2 (partition function, base-pair probabilities, MFE) and to our disruption D. Enumeration shares no code with McCaskill/Zuker.

| seq | kind | n | #structures | bpp max err | G err (kcal/mol) | MFE energy err | MFE match |
|---|---|---|---|---|---|---|---|
| GGGAAAUCCC | RNA | 10 | 35 | 1.04e-04 | 6.50e-05 | 0.00e+00 | yes |
| GCGCAAAAGCGC | RNA | 12 | 26 | 2.90e-09 | 2.24e-07 | 0.00e+00 | yes |
| GGGAAATCCC | DNA | 10 | 35 | 2.76e-04 | 4.68e-04 | 0.00e+00 | yes |
| ACGTAAAACGTACG | DNA | 14 | 69 | 5.27e-04 | 5.54e-04 | 0.00e+00 | yes |
| GGGGAAAACCCCAA | RNA | 14 | 70 | 2.75e-09 | 5.67e-08 | 0.00e+00 | yes |
| AAAGGGGGAAACCCCC | DNA | 16 | 252 | 2.91e-04 | 2.63e-04 | 0.00e+00 | yes |

**Maximum errors across the battery:** base-pair probability 5.27e-04, ensemble free energy 5.54e-04 kcal/mol, MFE energy 0.00e+00 kcal/mol.

## D from ViennaRNA bpp vs D from the exact ensemble

| seq | kind | (a,b) | D_ensemble (ViennaRNA) | D_ensemble (enumeration) | error |
|---|---|---|---|---|---|
| AAAGGGGGAAACCCCC | DNA | (2,2) | 0.482598 | 0.482625 | 2.74e-05 |
| GGGGAAAACCCCAA | RNA | (1,3) | 0.088087 | 0.087997 | 8.93e-05 |
| GCGCAAAAGCGC | RNA | (2,2) | 0.375089 | 0.375089 | 2.12e-09 |

**Maximum D error:** 8.93e-05.

Reading: ViennaRNA's partition function, base-pair probabilities, and MFE agree with first-principles enumeration to within ViennaRNA's internal dekacal-rounding (sub-1e-3), and D computed from ViennaRNA's bpp matches D from the exact ensemble to the same order. The MFE structure is identical in every battery case. Regenerate with `python -c "from aptrunc import exact_enum; exact_enum.generate_report()"`.
