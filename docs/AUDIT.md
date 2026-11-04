# Phase 0 — Repository audit (read-only)

> Retrospective, computational-only project. There are ZERO experimental results from us.
> Everything is retrospective on published data. This audit is read-only; nothing was
> deleted. Conflicting modules are quarantined behind a flag defaulting OFF (see below).

Date: 2026-11-01. Commit: recorded in the Phase 0 commit. ViennaRNA / package versions are
pinned in requirements-lock.txt and printed by `make verify`.

## 1. What exists and already matches the method spec

The physics scoring core already implements the specified method:

| Spec item | Where | Status |
|---|---|---|
| Terminal-deletion enumeration (5' a, 3' b, 1-nt steps, min length) | `generate.py` `generate_terminal` | MATCHES |
| Index preservation (deletion never renumbers) | `generate.py` `retained_indices` | MATCHES |
| Fold parent + candidate (MFE + partition function bpp + entropy) | `fold.py` (`DNA_Mathews2004`) | MATCHES |
| Per-position partner distribution + lumped "deleted" category | `score.py` `_tvd_core` | MATCHES |
| TVD disruption D in [0,1], mean over retained i | `score.py` `score_ensemble` | MATCHES |
| MFE degenerate case = same formula, one-hot point masses | `score.py` `score_mfe` / `_onehot_bpp` | MATCHES |
| Pareto frontier (length reduction up, D min-max down) | `select.py` `pareto_mask` | MATCHES |
| Max chord-distance knee, continuous prominence, "no unique knee" fallback | `select.py` `knee_max_chord` | MATCHES |
| Secondary diagnostics (entropy change, boundary disruption) | `score.py` | MATCHES |
| Baselines: MFE-only, length-only, primer-first, trim-unpaired-termini, random | `score.py` + `baselines.py` | MATCHES |
| Dinucleotide-preserving shuffle null (Altschul-Erikson) | `controls.py` | MATCHES |
| Exactness vs exhaustive enumeration | `exact_enum.py` | MATCHES |

The labeled retrospective benchmark **already exists and is Kd-bearing**: `data/parents.csv`
(CAP, BP60, KAN, ACHE with verified parent sequences + parent Kd + DOI) and
`data/variants.csv` (per-variant start/end/length/sequence/kd_value/kd_sd/ratio_vs_parent/
censored_no_binding/source_doi/status). CAP's 10 variants match the directive's list
exactly; BP60 (11 variants) and KAN (1 terminal + 6 figure-only, correctly marked
non-terminal) are present and consistent with the directive's notes.

## 2. Gaps vs the directive (work for later phases)

- **Parent A (AChE) has a verified parent but ZERO variants.** `parents.csv` marks it
  `BLOCKED_variant_sequences_in_supplement`. The directive now supplies the 17 supplement
  variants with Kd (pM). Phase 3 will add them (verifying each is `parent[start-1:end]`) and
  unblock AChE. The directive's AChE parent sequence matches the existing `ACHE` row.
- **G4 check is miscalibrated (Phase 1).** `applicability.py` flags a G-quadruplex from four
  `G{2,}` runs. Verified false positive: CAP has ZERO `GGG` tracts, BP60 has 2 (a canonical
  G4 needs four G3+ tracts), KAN has 1 — none is a canonical G4. Phase 1 replaces this with
  G3+ tracts + a G4Hunter score and soft flags (never auto-exclude).
- **DNA-param assertion.** `fold.py` loads `DNA_Mathews2004` but does not explicitly ASSERT
  the DNA parameters are active post-load. Phase 1/2 adds an assertion (directive hard
  limit).
- **Pre-registration framing differs.** The existing `PREREG.md` + `evaluate.py` /
  `preregeval.py` use a pairwise-concordance decision rule. The directive's Phase 4-5 want
  per-parent **AUROC** + **Spearman(D, log10 fold-change)** + a **length-adjusted** partial
  correlation / residual-AUROC vs a length-only baseline, with a parent-level bootstrap CI
  and an exact sign test on the ensemble-minus-MFE paired difference. Phase 4 writes a NEW
  `docs/PREREGISTRATION.md` + `config/prereg.yaml` and tags `prereg-v1`; Phase 5 implements
  this evaluation in a new module. The existing `PREREG.md` is left intact (not modified)
  and noted as the prior framing, superseded for this retrospective study.

## 3. Conflicts with the HARD SCOPE LIMITS — QUARANTINED (flag OFF by default)

The directive forbids machine learning, learned/confidence heads, and synthetic-label
training. These modules from a prior "build-out" pass conflict and are **quarantined**: their
user-facing CLI commands refuse to run unless `APTRUNC_ALLOW_EXPLORATORY=1` is set (default
unset = OFF). Nothing is deleted; their unit tests call the functions directly and still run,
but they are NOT part of the physics-only pipeline or the pre-registered evaluation.

| Module / command | Why it conflicts | Quarantine |
|---|---|---|
| `affinity_fold.py` / `aptrunc affinity-fold` | OLS fit on SYNTHETIC labels (learned) | CLI guarded OFF |
| `ml_design.py` / `aptrunc ml-design` | scikit-learn model on SYNTHETIC labels (learned) | CLI guarded OFF |
| `bayes.py` / `aptrunc bayes` | Bayesian model fit on SYNTHETIC data | CLI guarded OFF |
| `power_projection.py` / `aptrunc power-projection` | power simulation using SYNTHETIC labels | CLI guarded OFF |
| `powerstudy.py`, `powerstudy_rule.py` | SYNTHETIC-label rule simulations (no CLI subcommand; `python -m` only) | policy-quarantined; documented |

Borderline but KEPT (not learned, not calibrated, no fitting):
- `applicability.py` — rule-based soft structural flags (G4 / length / low-complexity /
  entropy / ensemble-MFE disagreement) with FIXED thresholds. It is NOT a confidence head
  (no learning, no calibration against outcomes). Kept as a secondary diagnostic; its G4 rule
  is fixed in Phase 1. Wording will say "soft flag", never "confidence".
- `igem.py` figure 4 calls `power_projection.project()` directly; it is a poster artifact,
  not part of the evaluation. Left as-is but noted as using the quarantined simulation.

## 4. Frozen-file status (checked for STOP conditions)

- **No git tags** exist (no `prereg-v1`, no `final-v1`).
- `PREREG.md` header: "DRAFT ... NOT frozen ... Edit freely until the freeze" with blank
  freeze fields -> the pre-registration is NOT frozen, and `data/parents.csv` /
  `data/variants.csv` are NOT under a freeze tag.
- No repo file carries a literal "FROZEN / DO NOT EDIT" marker.

Conclusion: there is no active freeze, so adding AChE variants and extending the data per the
directive is permitted and is NOT a STOP condition. To stay non-destructive I will EXTEND the
existing verified data additively and re-verify every row programmatically in Phase 3, rather
than rewrite from scratch. Any true conflict found later will be written to
`docs/BLOCKERS.md`.

## 5. Scope correction logged

A design suggestion from the immediately prior conversation turn (an AlphaFold-style two-stage
representation trunk + a calibrated confidence/pLDDT-like head) is **explicitly out of scope**
under this directive (no ML, no confidence heads) and will NOT be built. Recorded here so the
reversal is on the record.

## 6. Plan for the remaining phases

1. **Phase 1** — G4 fix (G3+ tracts + G4Hunter, soft flags) + DNA-param assertion; unit tests
   (thrombin 15-mer -> possible; CAP -> none; GGGTTGGGTTGGGTTGGG -> canonical; AChE -> none).
   Record the kanamycin CD exclusion as separate experimental evidence.
2. **Phase 2** — toy-sequence pytest suite for every asserted invariant.
3. **Phase 3** — add AChE variants (verify substrings), re-verify CAP vs the PUBLISHED
   Biosensors article, confirm KAN/BP60; `docs/DATA_NOTES.md`; VEa5 only if text-extractable.
4. **Phase 4** — `docs/PREREGISTRATION.md` + `config/prereg.yaml`; tag `prereg-v1`.
5. **Phase 5** — run the prereg'd AUROC + Spearman + length-adjusted evaluation + baselines +
   shuffle-null percentiles; save to `results/` with commit hash + versions.
6. **Phase 6** — folding grid / label-threshold / length-floor sensitivity; Rivas shuffle
   check; disclose MFE/Mfold selection bias.
7. **Phase 7** — pin versions, `run_all.sh`, `docs/devlog.md`, `docs/FINAL_REPORT.md`; tag
   `final-v1`.
