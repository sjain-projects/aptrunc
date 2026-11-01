# Wet-lab protocol for testing an aptrunc plan

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.

`aptrunc` predicts, from secondary-structure folding, which terminal truncations change a parent aptamer's predicted shape the least (lower predicted shape change = predicted better). That is a HYPOTHESIS. This protocol tests it. A truncation keeping its binding is evidence about binding; the prediction alone is not.

## 1. Design (done by aptrunc)
- Take `plan.csv` for the parent: it lists the shortlisted truncations (kept positions, length, sequence) ranked by predicted shape change, each with an applicability flag.
- Register `predictions.json` (the frozen predicted ranking) BEFORE any assay, so the prediction cannot be retrofitted to the result.

## 2. Synthesize
- Each shortlisted truncation.
- The **full-length parent** (positive control).
- A **scrambled parent** of the same length/base composition (negative control).
- Use the same chemistry as the parent (DNA vs RNA; keep any required modifications). Do not mix DNA and RNA in one construct.

## 3. Assay (use the parent paper's method and buffer)
- Measure the dissociation constant (Kd) of every construct against the target under ONE identical buffer and temperature (e.g. ITC or BLI, matching the parent's source paper). Run replicates.
- Keep the target, buffer, salt, and temperature identical across constructs so only the sequence differs.

## 4. Read out (pre-registered)
- For each truncation compute the ratio Kd(truncation) / Kd(parent). Call it a success if the ratio stays within the threshold fixed in `PREREG.md` (the project uses a primary ratio of 2.0). Censored / no-binding cases follow the PREREG rule.
- Compare the OBSERVED success ordering to the frozen predicted ranking. Agreement is evidence the predicted shape change tracks tolerated truncation; disagreement is equally informative.

## 5. Interpretation and caveats
- A good predicted shape change does NOT mean the truncation binds; only the assay shows that. A poor predicted shape change does not rule binding out either.
- Parents flagged by `aptrunc check` (e.g. G-quadruplex: CAP, BP60) may not fold as the canonical model assumes, so their predictions are weaker (see `docs/APPLICABILITY.md`). Prefer independent structure probing for those.
- With only a few parents the project-level decision rule has low power (`docs/POWER_STUDY.md`, `docs/UT_POWER_PROJECTION.md`); treat a single parent's result as a case study, not a general claim.

