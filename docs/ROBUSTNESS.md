# Robustness of the shortlist and knee to folding conditions (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

Baseline = **37 C, DNA_Mathews2004, ViennaRNA default salt**. Available DNA parameter sets: DNA_Mathews1999, DNA_Mathews2004. Salt varied: yes. `top5 overlap` = fraction of the baseline's top-5 shortlist that survives; `knee shift` = |Δstart|+|Δend| (nt) of the leading candidate vs baseline. **No setting was tuned to improve stability.**

## CAP — Chloramphenicol aptamer (Mehta 2011) (DNA, n=80)

Baseline leading candidate 10-26 (knee, prominence 0.198); headline disagreement 0.2101.

| axis | setting | top5 overlap | knee loc | knee shift (nt) | knee? | prominence | headline |
|---|---|---|---|---|---|---|---|
| temperature | 25 C | 0.00 | 9-26 | 1 | yes | 0.079 | 0.1495 |
| temperature | 30 C | 0.40 | 10-26 | 0 | yes | 0.141 | 0.1559 |
| temperature | 42 C | 0.80 | 6-29 | 7 | yes | 0.210 | 0.2613 |
| param_set | DNA_Mathews1999 | 0.20 | 6-30 | 8 | yes | 0.234 | 0.1165 |
| salt | 0.15 M | 0.60 | 6-30 | 8 | yes | 0.251 | 0.2266 |
| salt | 1 M | 1.00 | 10-26 | 0 | yes | 0.199 | 0.2115 |

## BP60 — Bisphenol A aptamer BP60 (DNA, n=60)

Baseline leading candidate 39-60 (knee, prominence 0.203); headline disagreement 0.2187.

| axis | setting | top5 overlap | knee loc | knee shift (nt) | knee? | prominence | headline |
|---|---|---|---|---|---|---|---|
| temperature | 25 C | 0.60 | 39-60 | 0 | yes | 0.243 | 0.2823 |
| temperature | 30 C | 0.60 | 39-60 | 0 | yes | 0.228 | 0.2582 |
| temperature | 42 C | 0.60 | 39-60 | 0 | yes | 0.191 | 0.2222 |
| param_set | DNA_Mathews1999 | 0.20 | 37-60 | 2 | yes | 0.176 | 0.1359 |
| salt | 0.15 M | 0.80 | 39-60 | 0 | yes | 0.180 | 0.1483 |
| salt | 1 M | 1.00 | 39-60 | 0 | yes | 0.203 | 0.2181 |

## KAN — Kanamycin aptamer s12_13_82 (DNA, n=98)

Baseline leading candidate 81-98 (knee, prominence 0.171); headline disagreement 0.4523.

| axis | setting | top5 overlap | knee loc | knee shift (nt) | knee? | prominence | headline |
|---|---|---|---|---|---|---|---|
| temperature | 25 C | 0.80 | 81-98 | 0 | yes | 0.207 | 0.4611 |
| temperature | 30 C | 0.80 | 81-98 | 0 | yes | 0.171 | 0.4677 |
| temperature | 42 C | 0.40 | 81-98 | 0 | yes | 0.146 | 0.3346 |
| param_set | DNA_Mathews1999 | 0.00 | 50-66 | 63 | yes | 0.227 | 0.2643 |
| salt | 0.15 M | 0.40 | 81-98 | 0 | yes | 0.131 | 0.1993 |
| salt | 1 M | 1.00 | 81-98 | 0 | yes | 0.170 | 0.4525 |

## Honest reading

- **CAP**: top-5 shortlist overlap ranges 0.00-1.00 across conditions; knee shift up to 8 nt; the knee stays present/absent as at baseline.
- **BP60**: top-5 shortlist overlap ranges 0.20-1.00 across conditions; knee shift up to 2 nt; the knee stays present/absent as at baseline.
- **KAN**: top-5 shortlist overlap ranges 0.00-1.00 across conditions; knee shift up to 63 nt; the knee stays present/absent as at baseline.

A high top-5 overlap and small knee shift mean the recommendation is stable to that folding choice; a low overlap or large shift means the recommendation is sensitive to it, which is a caveat on any single-condition result. These are properties of the predicted structures only and say nothing about binding.

Regenerate with `python -m aptrunc.robustness`.
