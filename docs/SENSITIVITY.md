# Phase 6 — sensitivity and honesty checks

> Retrospective, computational-only; zero experimental results from us. Pre-registered
> sensitivity grid from `config/prereg.yaml`: folding temperature {25, 37} C x salt
> {buffer-matched, default} x functional label ratio {1.5, 2.0, 3.0} x length floor
> {15, 20, 30} = 36 cells. Full grid in `results/retro/sensitivity.json`. Each cell is the
> per-parent AUROC(ensemble) - AUROC(MFE) on AChE, CAP, BP60.

## Does the headline (ensemble beats single-shape MFE) survive?
- **Mean difference stays positive in 33 of 36 cells** (the direction is mostly preserved).
- **But the ensemble wins on ALL THREE parents in only 12 of 36 cells, and every one of
  those is at 25 C.** At 37 C the ensemble wins all three in ZERO cells.

### The conclusion IS sensitive — chiefly to folding temperature
| temperature | typical ensemble-minus-MFE (mean) | parents where ensemble wins |
|---|---|---|
| 25 C (prereg primary) | +0.07 to +0.19 | usually all 3 (ACHE, CAP, BP60) |
| 37 C | ~0.00 to +0.05 (one cell negative) | usually BP60 only |

At 37 C the CAP and AChE advantages collapse to ~0 or slightly negative (e.g. 37 C /
default / ratio 3.0 / floor 30: CAP -0.38, mean -0.059). **The headline result depends on
folding at 25 C; it is not robust to the 37 C folding condition.** This is the most important
honesty finding of the sensitivity analysis.

### Length floor
Raising the floor to 30 nt removes CAP's shorter informative truncations and drops CAP's
advantage to ~0 (CAP diff +0.00 at floor 30, 25 C). AChE and BP60 are unaffected (their
variants are longer). So part of CAP's signal lives in short truncations.

### Label threshold
Moving the functional cutoff between 1.5, 2.0 and 3.0 does not change the 25 C direction
(ensemble still wins all 3 at floors 15-20), but at 37 C a looser cutoff (3.0) makes CAP
negative. The primary 2.0 behaves like 1.5.

## Rivas concern (shuffle null) — stated plainly
From Phase 5: each real truncation's predicted disruption, as a percentile against 500
dinucleotide-preserving shuffles at the same cut, scatters around the 50th percentile (CAP
2.6-81.8; AChE 22-91; BP60 1.8-75). **Shuffled, composition-matched sequences fold about as
"distinctively" as the real truncations** by this measure: there is no clean separation from
generic foldability. This does not invalidate the AUROC signal (which is about ranking the
real truncations), but it means the disruption magnitude is not special relative to shuffles,
and the Rivas concern is live.

## MFE / Mfold selection-bias disclosure
Every benchmark parent's published truncations were DESIGNED with MFE-family tools (CAP and
BP60 with Mfold, confirmed in their Methods; KAN with NUPACK/UNAFold/RNAfold). The tested set
therefore already encodes single-structure (MFE) intuition, which biases this retrospective
comparison TOWARD the MFE baseline. The ensemble still edged the MFE baseline at 25 C despite
that bias, which is mildly reassuring; but a prospective test on truncations NOT designed with
MFE tools would be far stronger. Retrospective results are suggestive only.

## Honest bottom line
The ensemble's advantage over the single-MFE shape is **real in direction but fragile**: it
is consistent across all three parents only at 25 C, weak-to-absent at 37 C, partly
length-driven (CAP), rivaled by a trivial trim-unpaired-termini baseline (AChE), and sits
against an MFE-design selection bias and a live shuffle-null concern. With n = 3 both-class
parents, none of this is confirmatory. The appropriate claim is a weak, temperature-dependent,
retrospective signal that the full ensemble can add information over a single predicted shape
— strongest on CAP at 25 C — motivating a larger, prospective test.
