# PREREG (DRAFT v2: filled in, NOT frozen)

Status: DRAFT. Edit freely until the freeze.
Freeze = commit this file + config.yaml, then `git tag prereg-v1`, BEFORE the first real-benchmark run of evaluate.py.
Development and debugging use data/toy/ and synthetic data only.

Frozen on (date): ____    config.yaml sha256: ____    git commit: ____

## Decisions (authors: Lalith + Samvar; consult Dr. Conn)

1. **success_ratio = 2.0** (Kd_variant / Kd_parent <= 2.0 = "retained function"), using point-estimate Kd.
   Sensitivity: 1.5, 3.0. (Kd error bars are not propagated; disclosed limitation.)
2. **Primary metric = pairwise concordance.** Over all (success, failure) variant pairs within a parent,
   fraction where the method scores the success as less disrupted. Ties count 0.5. Chance = 0.5.
   Ensemble and MFE are scored on the SAME pairs (paired comparison).
   Secondary (reported, not decisive): top-1 reciprocal rank, Spearman of disruption vs log10 ratio.
3. **min_length = 15.** Sensitivity: 20, 25 (25 drops the 20-nt CAP variant 31-50; reported as such).
4. **Folding:** DNA params Mathews2004, 37 C, ViennaRNA default salt. Sensitivity: 25 C
   (assay temperatures for CAP and BP60 are not stated in the main texts; salt correction not applied).
5. **Baselines:** length_only ON (guards against the confound that failures are usually the shortest variants).
   All others OFF. MFE point-mass comparison is the research question and always on. Shuffle control ON (diagnostic).
6. **Primary parents:** CAP (10 variants) and BP60 (11 variants), verified terminal series only.
   Kanamycin and AChE are descriptive only, excluded from rank metrics.
7. **Censored "no binding" variants** (e.g. BP25) = failure. Sensitivity: excluded.

## Decision rules (fixed in advance)

Let d_p = ensemble concordance minus MFE concordance for parent p, at the primary settings.
Bootstrap (10000 resamples for real evaluation, seeded from config; 2000 inside simulations) RESAMPLES
VARIANTS with replacement within each parent (stratified), not pairs, because pairs share variants and a
pair-level bootstrap gives intervals that are too narrow. The same resample is applied to ensemble, MFE and
length_only (paired). Resamples with zero successes or zero failures are discarded and the discard rate is
reported. This gives a 95% interval for d_p and for the pooled statistic, which is the pair-weighted mean
concordance difference across parents (resampling stays stratified within parent). A pair-level bootstrap is
also reported as a secondary, clearly labeled number. These intervals capture within-parent noise only; with
2 parents they do NOT show the result generalizes to other aptamers.

- **Ensemble supported:** d_p > 0 for BOTH parents AND the pooled 95% interval excludes 0.
- **MFE supported:** d_p < 0 for BOTH parents AND the pooled 95% interval excludes 0.
- **No detectable difference:** everything else. This is a valid, reportable answer to the research question.
- **Robustness rule:** any non-null conclusion is called "robust" only if the pooled direction is unchanged
  under every sensitivity setting (1.5/3.0, min_length 20/25, 25 C). Otherwise report it as "fragile".
- Also report ensemble vs length_only; an "ensemble supported" result that does not beat length_only is
  described as "no better than length alone".
- No p-values (n < 5 parents). Per-parent results always shown next to any pooled number.

## Known limitations (disclosed up front)

- n = 2 primary parents; low power; "no detectable difference" is a likely outcome.
- Published truncation series were designed using Mfold/MFE-style intuition (selection bias toward MFE).
- Secondary structure only; "predicted disruption" wording, not measured structure.
- Kd error bars (and BP34's very large one) are not used in labeling.

## Statement (include only once true)

"Scoring and evaluation rules were fixed before final results were examined."

## Amendments

Dated entries only; never silently edit above after the freeze.
