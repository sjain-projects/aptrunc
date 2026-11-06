# Phase 5 — pre-registered retrospective evaluation (results)

> **Retrospective, computational-only. ZERO experimental results from us.** Real Kd labels
> are used for EVALUATION only; the disruption score reads no label and fits nothing. Run
> once under the frozen `prereg-v1` rules (`config/prereg.yaml`), folding at 25 C with
> buffer-matched monovalent salt. n = **4 DNA parents** (AChE, CAP, BP60 have both classes;
> KAN has one terminal variant -> context only). Raw artifacts + git commit + package
> versions are in `results/retro/` (`metrics.json`, `per_variant.csv`, `manifest.json`).

## Headline — ensemble vs the single-shape (MFE) baseline
AUROC separating functional (Kd ratio <= 2.0) from nonfunctional terminal truncations
(lower predicted disruption = predicted functional):

| parent | n func / nonfunc | AUROC ensemble | AUROC MFE-only | ensemble - MFE | Spearman(D, log10 ratio) ens / mfe |
|---|---|---|---|---|---|
| AChE | 10 / 6 | 0.717 | 0.617 | **+0.100** | 0.104 / -0.080 |
| CAP | 7 / 3 | 0.810 | 0.643 | **+0.167** | 0.406 / 0.143 |
| BP60 | 8 / 3 | 0.625 | 0.438 | **+0.188** | -0.212 / -0.468 |

**The ensemble beat the single-MFE baseline on all 3 parents** (mean AUROC gain +0.151).
The exact sign test gives p = 0.25 — with only 3 parents this is the SMALLEST possible
two-sided p, so the result CANNOT reach significance at this n. The parent-level bootstrap CI
of the mean difference is [0.10, 0.19], but that interval only reflects that all three
happened to be positive and similar; it is not strong evidence at n = 3. **Lead with the
effect size (~0.15 AUROC) and direction (3/3), not the p-value.** This is a suggestive,
directionally-consistent retrospective signal, not a confirmatory result.

![ensemble vs MFE AUROC](results_phase5/03_auroc_ensemble_vs_mfe.png)

## The test that matters — does disruption add information BEYOND length?
| parent | AUROC ensemble | AUROC residual (length removed) | AUROC length-only | partial Spearman (D given length) |
|---|---|---|---|---|
| AChE | 0.717 | 0.617 | 0.308 | 0.006 |
| CAP | 0.810 | 0.619 | 0.619 | **0.634** |
| BP60 | 0.625 | 0.333 | **0.875** | -0.667 |

**Mixed, and this is the honest core finding.** For **CAP**, disruption adds real information
beyond length (partial Spearman 0.63; residual AUROC 0.62 still > 0.5). For **AChE**, length
alone is anti-predictive (0.31) and the ensemble residual (0.62) carries the signal, but the
partial Spearman is ~0, so the beyond-length evidence is weak/mixed. For **BP60**, **length
alone explains the outcome (AUROC 0.875)** and the ensemble adds NOTHING beyond it (residual
0.33, partial Spearman -0.67). So "ensemble beats a single shape" does not cleanly survive
length adjustment on every parent.

![length-adjusted](results_phase5/04_length_adjusted.png)

## Baselines (AUROC; all fixed, pre-registered)
| parent | ensemble | MFE-only | length-only | primer-first | trim-unpaired-termini | random (mean [95%]) |
|---|---|---|---|---|---|---|
| AChE | 0.717 | 0.617 | 0.308 | 0.567 | **0.900** | 0.504 [0.20, 0.80] |
| CAP | 0.810 | 0.643 | 0.619 | 0.381 | 0.714 | 0.503 [0.10, 0.90] |
| BP60 | 0.625 | 0.438 | 0.875 | 0.125 | 0.625 | 0.501 [0.13, 0.88] |

**Honest caveat:** the simple **trim-unpaired-termini** baseline is strong — it beats the
ensemble on AChE (0.90) and nearly matches it on CAP (0.71). A cheap "don't cut paired
bases" physics rule is a serious competitor; the ensemble is not uniquely good. The random
baseline sits at ~0.50 with very wide CIs (small n).

## Enumerated frontier vs the published truncations (descriptive)
Across all parents, **none of the published FUNCTIONAL truncations lies on the tool's Pareto
frontier or in its top-3 lowest-disruption candidates**. The tool's knee picks (AChE 15-32,
CAP 10-26, BP60 39-60) are not the sequences the original authors made and tested. This is
descriptive only: untested candidates are not failures, and the published set was designed
with Mfold (MFE-family) tools, so it need not overlap the ensemble's favorites. But it does
mean the tool is not simply re-deriving the published truncations.

![frontier + knee](results_phase5/02_frontier_knee.png)

## Shuffle null (generic-foldability control; NOT a validity proof)
Each real truncation's D as a percentile against 500 dinucleotide-preserving shuffles at the
same cut. Percentiles are scattered around 50 (e.g. CAP 2.6-81.8; AChE 22-91; BP60 1.8-75),
with no clean "real << shuffle" separation. **The Rivas concern is live:** real truncations
do not uniformly fold more distinctively than composition-matched shuffles.

![shuffle null](results_phase5/05_shuffle_null_percentiles.png)

![disruption vs fold-change](results_phase5/01_disruption_vs_foldchange.png)

## Reading, in one paragraph
On these 4 retrospective DNA parents, scoring truncations by the full folded-shape ensemble
separated functional from nonfunctional truncations better than the single-MFE shape on
every parent (mean +0.15 AUROC, 3/3), which is the direction the research question asks
about. But the effect is small, cannot reach significance at n = 3 (sign-test floor p =
0.25), does not consistently survive adjustment for truncation length (it clearly helps only
CAP), is rivaled by a trivial trim-unpaired-termini baseline on AChE, and the published
functional truncations are not the tool's own top picks. Combined with the MFE-design
selection bias and the live shuffle-null concern, the honest conclusion is a **weak,
directionally-consistent, non-confirmatory signal** that the ensemble adds something over a
single shape, strongest on CAP. More parents (especially ones not designed with MFE tools)
are needed before any claim.
