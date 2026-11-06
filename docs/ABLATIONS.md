# Ablations of design choices (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

Each row re-scores or re-ranks the SAME candidates under one changed design choice and reports the ensemble top-5 shortlist overlap and the knee shift (nt) vs the baseline (min-max normalization, lumped DELETED, config tie-break, 37 C / DNA_Mathews2004). **Nothing is tuned.** Temperature and parameter-set rows are read from docs/robustness.json.

## CAP — Chloramphenicol aptamer (Mehta 2011) (DNA, n=80)

Baseline knee at 10-26 (knee).

| choice | variant | top5 overlap | knee shift (nt) | knee? |
|---|---|---|---|---|
| normalization | z-score (vs min-max) | 0.60 | 58 | yes |
| tie-break | [length_reduction, end] (vs [.., start]) | 1.00 | 0 | yes |
| deleted partners | exclude (renormalize) vs lump | 0.20 | 75 | yes |
| boundary window | 5 vs 10 nt (diagnostic only) | 1.00 | 0 | yes |
| temperature | 25 C (vs 37 C) | 0.00 | 1 | yes |
| parameter set | Mathews1999 (vs 2004) | 0.20 | 8 | yes |

## BP60 — Bisphenol A aptamer BP60 (DNA, n=60)

Baseline knee at 39-60 (knee).

| choice | variant | top5 overlap | knee shift (nt) | knee? |
|---|---|---|---|---|
| normalization | z-score (vs min-max) | 0.80 | 7 | no |
| tie-break | [length_reduction, end] (vs [.., start]) | 1.00 | 0 | yes |
| deleted partners | exclude (renormalize) vs lump | 0.60 | 3 | yes |
| boundary window | 5 vs 10 nt (diagnostic only) | 1.00 | 0 | yes |
| temperature | 25 C (vs 37 C) | 0.60 | 0 | yes |
| parameter set | Mathews1999 (vs 2004) | 0.20 | 2 | yes |

## KAN — Kanamycin aptamer s12_13_82 (DNA, n=98)

Baseline knee at 81-98 (knee).

| choice | variant | top5 overlap | knee shift (nt) | knee? |
|---|---|---|---|---|
| normalization | z-score (vs min-max) | 0.80 | 98 | yes |
| tie-break | [length_reduction, end] (vs [.., start]) | 1.00 | 0 | yes |
| deleted partners | exclude (renormalize) vs lump | 0.20 | 159 | no |
| boundary window | 5 vs 10 nt (diagnostic only) | 1.00 | 0 | yes |
| temperature | 25 C (vs 37 C) | 0.80 | 0 | yes |
| parameter set | Mathews1999 (vs 2004) | 0.00 | 63 | yes |

## Honest reading

- **Boundary window** has no effect on the shortlist or knee by construction: it feeds only the boundary-localized diagnostic, not D or the frontier.
- **Tie-break** changes only the ranked ordering among equal-length candidates, so it can reshuffle the shortlist but leaves the knee (frontier geometry) unchanged.
- **Normalization** (min-max vs z-score) and **deleted-partner handling** change D or its normalization and therefore can move both the shortlist and the knee; the tables show by how much on each parent.
- **Temperature** and **parameter set** are folding choices; their effect is often larger than the method knobs (see docs/ROBUSTNESS.md for the full grid).
- A low overlap or large knee shift for a choice means any single-setting shortlist is sensitive to it and should be read as one option among several, not a fixed answer. These are properties of predicted structures only.

Regenerate with `python -c "from aptrunc import ablations; ablations.generate_report()"`.
