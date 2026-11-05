# Final report (final-v1)

> **Retrospective, computational-only project. There are ZERO experimental results from us.**
> Every number below is a prediction of secondary-structure folding, evaluated against
> previously PUBLISHED affinity data. The scoring reads no label and fits nothing; labels are
> used only for the pre-registered evaluation. This is an enabling/optimization tool, not a
> binding assay.

Research question (verbatim): "Can scoring aptamer truncations by their full range of
possible folded shapes predict which ones actually retain function better than scoring by a
single predicted shape?"

Reproduce: `./run_all.sh`. Versions pinned (ViennaRNA 2.7.2, numpy 2.3.5, scipy 1.18.1,
pandas 2.3.3, Python 3.13.3; `requirements-lock.txt`). Seeds in `config/prereg.yaml`. Rules
frozen at tag `prereg-v1`; this report is tagged `final-v1`.

## 1. What was run
Terminal-deletion candidates of each parent were folded with ViennaRNA DNA parameters
(`DNA_Mathews2004`, asserted in code) at 25 C with buffer-matched monovalent salt. Predicted
disruption D = mean total-variation distance between the parent and candidate per-position
partner distributions (`docs/MATH.md`); the MFE-only baseline is the one-hot degenerate case
of the SAME formula. Selection uses a Pareto frontier (length reduction vs normalized D) and
a max-chord-distance knee (continuous prominence, no binary threshold). The pre-registered
evaluation (`prereg-v1`) computed, per parent, AUROC and Spearman of D against the published
functional outcome, a length-adjusted version, the ensemble-minus-MFE paired difference, five
fixed baselines, and a dinucleotide-shuffle null. Data: **n = 4 DNA parents** — AChE (ELONA),
chloramphenicol/CAP (BLI), bisphenol-A/BP60 (ITC), kanamycin/KAN (ITC). AChE, CAP, BP60 carry
both functional and nonfunctional terminal variants; KAN has a single terminal variant
(context only). Every variant sequence was verified to equal `parent[start-1:end]`.

## 2. Headline result (with CIs)
AUROC separating functional (Kd ratio <= 2.0) from nonfunctional truncations (lower predicted
disruption = predicted functional):

| parent | AUROC ensemble | AUROC MFE-only | ensemble - MFE |
|---|---|---|---|
| AChE | 0.717 | 0.617 | +0.100 |
| CAP | 0.810 | 0.643 | +0.167 |
| BP60 | 0.625 | 0.438 | +0.188 |

The ensemble beat the single-MFE baseline on **all three** both-class parents, mean
**+0.151 AUROC**. Parent-level bootstrap 95% CI of the mean difference [0.10, 0.19]; exact
sign test **p = 0.25** (with 3 parents this is the smallest possible value, so the result
**cannot** reach significance at this n). **Lead with the effect size and the 3/3 direction,
not the p-value.** This is a suggestive, directionally-consistent retrospective signal, not a
confirmatory result.

## 3. Length-adjusted result (the test that matters)
Does predicted disruption add information BEYOND truncation length?

| parent | residual AUROC (length removed) | length-only AUROC | partial Spearman (D given length) |
|---|---|---|---|
| AChE | 0.617 | 0.308 | 0.006 |
| CAP | 0.619 | 0.619 | 0.634 |
| BP60 | 0.333 | 0.875 | -0.667 |

**Mixed.** CAP shows a genuine beyond-length signal (partial Spearman 0.63). AChE's ensemble
residual (0.62) beats length-only (0.31) but its partial Spearman is ~0 (weak). For BP60,
length alone explains the outcome (AUROC 0.875) and the ensemble adds nothing beyond it
(residual 0.33). And the sensitivity sweep (`docs/SENSITIVITY.md`) shows the whole
ensemble>MFE advantage is **fragile to folding temperature**: consistent across all three
parents only at 25 C, mostly gone at 37 C.

## 4. Limitations (all of them)
- **n = 3-5 parents** (3 with both classes; KAN single terminal variant). No confirmatory
  statistics are possible; CIs are very wide; sign-test floor is p = 0.25.
- **DNA only.** All parents are DNA; RNA is untested.
- **MFE / Mfold selection bias.** The published truncations were designed with Mfold /
  NUPACK-family (single-structure) tools, biasing the retrospective comparison TOWARD the MFE
  baseline. A prospective test on non-MFE-designed truncations would be far stronger.
- **Fragile to folding temperature** (Phase 6): the headline holds at 25 C, mostly vanishes
  at 37 C.
- **Rivaled by a trivial baseline:** trim-unpaired-termini beats the ensemble on AChE (0.90)
  and nearly matches it on CAP (0.71).
- **Shuffle null is not clean:** real truncations' D sits around the 50th percentile of
  dinucleotide-preserving shuffles — no clear separation from generic foldability (Rivas
  concern is live).
- **Free-state folding, not target-induced folding:** we fold the aptamer alone, not bound to
  its target; the functional conformation may differ.
- **Primer-embedded binding nucleotides:** AChE's 5' 7 nt are primer-derived and required for
  binding; the tool does not know which nucleotides are functionally essential.
- **The tool's own top picks are not the published truncations:** no published functional
  truncation lies on the enumerated Pareto frontier or in the top-3 lowest-D candidates for
  any parent (descriptive; untested candidates are not failures).
- **Retrospective only; ZERO experimental results from us.**

## 5. UNVERIFIED items
- **VEa5 (VEGF165) parent — [UNVERIFIED], excluded.** We did not confirm an open full-text
  source for its truncation sequences and will not guess them from figures.
- **AChE text-vs-supplement discrepancy — [recorded].** The main text states the 5'-13-nt
  deletion is ~1000x worse; the supplement gives ~395x. We used the supplement (395x) and
  flagged the discrepancy (`docs/DATA_NOTES.md`).
- **CAP full per-variant Kd table — [partially verified].** The published article's headline
  (86.93% reduction -> 0.092 uM for the 30-base 3' truncation), the truncation POSITIONS
  (Table 1), buffer, and Mfold design were confirmed from the open-access full text; the 10
  individual Kd values match the preprint and the directive but were not each re-extracted
  from the published Table 2 (MDPI HTML blocks scraping; PMC abstract/Table 1 were used).
- **Cho et al. 2025 (CSBJ, structure-distribution-guided truncation) — [UNREAD].** The closest
  prior art; listed as a to-read, not characterized.

## 6. Deviations from the pre-registration
**None.** See `docs/DEVIATIONS.md`. All Phase 5-6 analyses followed `config/prereg.yaml` as
frozen at tag `prereg-v1`.

## Prior art
"Based on the literature reviewed to date, no identified method uses thermodynamic ensemble
structural information to guide truncation of an already-confirmed binder directly from
sequence alone, without requiring target-specific experimental calibration." ValFold is not
characterized as single-MFE here; RaptScore's reported 10-nt truncation is acknowledged; Cho
et al. 2025 is the closest prior art and remains to-read.

## One-paragraph conclusion
On four retrospective DNA parents, scoring truncations by the full folded-shape ensemble
separated functional from nonfunctional truncations better than a single predicted shape on
every both-class parent (mean +0.15 AUROC, 3/3), the direction the research question asks
about. But the signal is weak and fragile: it cannot reach significance at n = 3, holds only
at 25 C folding, survives length adjustment cleanly only for CAP, is matched by a trivial
trim-unpaired baseline on AChE, and runs against an MFE-design selection bias and an
unconvincing shuffle null. The honest verdict is a **weak, directionally-consistent,
non-confirmatory** indication that the ensemble can add information over a single shape —
strongest for CAP — which motivates a larger, prospective, non-MFE-designed test rather than
any claim of success.
