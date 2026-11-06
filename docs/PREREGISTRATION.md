# Pre-registration (prereg-v1)

> **Retrospective, computational-only project. There are ZERO experimental results from us.**
> Everything is evaluated on published affinity data. This document fixes the evaluation
> rules BEFORE any real-data evaluation is run. It is frozen at the git tag `prereg-v1`
> (commit this file + `config/prereg.yaml`, then `git tag prereg-v1`). After the tag, these
> rules MUST NOT change; any later change is recorded in `docs/DEVIATIONS.md` with a reason,
> and results are reported BOTH ways. Toy tests and the shuffle machinery may run before the
> tag; real-data scoring for the evaluation may not.

> The DEFAULT values are **PROPOSED - pending Lalith / Dr. Conn**; they are not team-confirmed.
> They live in `config/prereg.yaml` so they can be set deliberately.

## Research question (verbatim, not reworded)
"Can scoring aptamer truncations by their full range of possible folded shapes predict which
ones actually retain function better than scoring by a single predicted shape?"

## 1. Method under test (fixed; see docs/MATH.md)
Terminal-deletion candidates (5' cut a, 3' cut b, 1-nt steps, minimum remaining length).
Fold parent and each candidate with ViennaRNA DNA parameters (asserted loaded). Score
**predicted disruption** D = mean total-variation distance between the parent and candidate
per-position partner distributions. The **MFE-only baseline** is the degenerate one-hot case
of the SAME formula. Direction: lower disruption = predicted-better (predicted-functional).
Nothing in the score is fitted.

## 2. Folding settings
DNA parameters (`DNA_Mathews2004`); primary temperature **25 C** (PROPOSED); salt taken from
each parent's own assay buffer where reported, else the ViennaRNA default; every value is
recorded with the results. Sensitivity grid (reported, not tuned): temperature {25, 37} C x
salt {default, buffer-matched}.

## 3. Candidate floor
Minimum remaining length **15 nt** (PROPOSED; a placeholder, acknowledged as unjustified).
Results are ALSO reported at floors 20 and 30.

## 4. Functional label
A variant is **functional** iff the fold-change versus its OWN parent in the SAME assay,
`Kd(variant) / Kd(parent)`, is <= **2.0** (PROPOSED). Sensitivity at 1.5 and 3.0.
Not-detected / no-binding = censored, labeled **nonfunctional**. Raw Kd is NEVER compared
across studies.

## 5. Primary metrics
Per parent: (a) **AUROC** of disruption separating functional from nonfunctional variants
(lower disruption should mean functional); (b) **Spearman rho** between D and log10
fold-change. AUROC is computed for parents with both classes present: **AChE, CAP, BP60**.
**KAN** has a single terminal truncation and is **context-only** (no AUROC/rho).

## 6. Length-adjusted test (the one that matters)
Repeat both metrics after regressing out the fraction of the parent removed (partial
correlation; residual AUROC), and compare against the **length-only baseline**. The claim
that matters is whether predicted disruption adds information BEYOND length. A disruption
score that merely tracks "shorter = worse" would not.

## 7. Statistics
No parameters are fitted, so leave-one-aptamer-out cross-validation reduces to per-parent
evaluation (the grouped-split code is kept for any later nested fitting). Report the
**ensemble-minus-MFE paired difference per parent**, then a **parent-level bootstrap CI**
(this will be VERY wide at n = 4) and an **exact sign test**. Lead with effect sizes and
confidence intervals, not p-values. Explicitly distinguish "no evidence of an effect" from
"too little data to detect one".

## 8. Baselines (all fixed)
MFE-only (matched degenerate case), length-only (shortest-first), primer-first removal,
trim-unpaired-termini (terminal bases unpaired in the parent MFE), and random truncations of
equal length (1000 draws, fixed seed).

## 9. Shuffle null (control)
Dinucleotide-preserving shuffles of each parent (500, fixed seed; Altschul-Erikson) run
through the identical pipeline. Each real truncation's D is reported as a percentile against
the shuffled null at the same length. This is a control for generic foldability, **NOT** a
validity proof (the Rivas concern).

## 10. Disclosures / limitations
Retrospective only; zero experimental results from us. n = 4 parents; DNA only. Published
truncations were designed with Mfold / NUPACK-family tools (which favor the MFE baseline).
Free-state folding, not target-induced folding. AChE has 7 binding-embedded 5' primer
nucleotides required for binding.

## Prior art (use exactly)
"Based on the literature reviewed to date, no identified method uses thermodynamic ensemble
structural information to guide truncation of an already-confirmed binder directly from
sequence alone, without requiring target-specific experimental calibration."

- ValFold: do NOT state that it uses a single MFE structure.
- RaptScore reported a 10-nt truncation; do NOT downplay it.
- Cho et al. 2025 (CSBJ, structure-distribution-guided truncation) is UNREAD and is the
  closest prior art; it is listed as a to-read, not characterized.

## Freeze procedure
Commit this file and `config/prereg.yaml`, then `git tag prereg-v1`. No real-data evaluation
(Phase 5) runs before the tag.
