# PROGRESS — autonomous build run

> Running log kept by the build agent. Newest status at the top; milestone
> detail below in order. Uses the venv's `python3` throughout. Branch: `kiro-build`.

# ===== BUILD-OUT PASS (Nov 1, 2026): data pipeline + practical + learning =====

> UTexas/AptaDB lead pipeline, iGEM package, practical core features, and
> synthetic-data mathematics/learning. Branch `main`; `.venv/bin/python3`. No UI. No real
> affinity values / benchmark labels used for any selection, ranking, fitting, or power.

# ============== BUILD-OUT FINAL REPORT (read first) ==============

> No real affinity value / benchmark label was used for any selection, screening, ranking,
> fitting, tuning, or power calculation. Prediction outputs are "predicted shape change" /
> "predicted melting midpoint"; learning/divergence/Tm/Bayes/Wasserstein outputs are
> EXPLORATORY and run on SYNTHETIC labels or coordinates only.

**1. Per-task status + tests.** All tasks DONE: Preflight, Inventory, A1-A5, B0, C1-C6,
D1-D6, E. One git commit per task on `main`; nothing pushed. Test count **332** vs baseline
**221** (+111; none weakened or deleted). Two deps pinned (openpyxl 3.1.5, scikit-learn
1.9.1) across requirements/pyproject/lock.

**2. Gates (all green).** `make verify` PASS (determinism + the 8 CAP/BP60 CSV hashes
unchanged); `make prereg-check` PASS (UNFROZEN); `scripts/check.py` overclaim scan clean.
The four frozen files re-hash to their preflight values (variants 74487bd2…, parents
2957adf5…, config 6ca19c1f…, PREREG 06b7be3f…). Existing `run` output is byte-identical
(the new `--consensus` and `--keep/--max-length/--trim-primers` flags are opt-in).

**3. Mining regressions.** Route B (post-SELEX keyword) = **146 flagged rows / 82 papers /
13 papers with >=3**, reproduced EXACTLY. Route A (substring) literal rule = **50 child
sequences / 39 groups**; the `unambiguous_leaf` subset = **34** (headline) / 32 groups,
**both-ends = 23** (both match the stated headline). Explicit parent-serial rows = 12.
PARTIAL: the stated Route-A per-type (25 ssDNA / 6 ssRNA / 3 2'F) and per-cut (23/10/1)
split could NOT be reproduced from the underspecified substring description; I shipped the
literal rule + leaf tag and reported my composition honestly (ssDNA 17 / ssRNA 12 / 2'F 5;
3'-only 7 / 5'-only 4). Nothing was tuned; no affinity value was used.

**4. Counts by route.** Merged **162 leads** keyed on a stable `row_id` (serials are not
unique): A-only **16**, AB **34**, B-only **112**; **50** have coordinates; **108** need
paper reading (curator-flagged, no in-database substring parent).

**5. Reconciliation (UTexas <-> AptaDB, aggregates only).** ut_sequences **1495**,
aptadb_sequences **1258**, aptadb_pmids **467**, exact-sequence matches **94**, PMID matches
**508**, length discrepancies **0**. Row-level detail stays in gitignored `data/private/`.

**6. Top screened leads (coordinates-only; a high rank = more INFORMATION, not better
binding).** Top 15 in docs/UT_LEADS.md. #1 = DOI 10.1021/jf801957h (parent_serial 10000654,
ssDNA 61 nt, 4 variants, 4/6 differently-ordered pairs) — flagged **UNRELIABLE** by
applicability, so shown but not recommended. #2 jmbi.1997.1275 (1/1), #3 nar/gki867 (ssRNA,
OK), #4 ab.2007.09.007 (1/1). Most leads have 1-2 variants, so the ranking is driven by a
handful of measured coordinates.

**7. Projected power by #parents (SYNTHETIC, docs/UT_POWER_PROJECTION.md).** Clean signal
(noise 0): 0.00 (k=2) -> 0.22 (k=6) -> **0.975 (k=8)** -> 1.00 (k>=12). Noisy signal
(noise 1): stays <=0.052 and DECLINES as parents are added; noise 2 similar. Because the
ensemble and MFE scores are nearly collinear on CAP/BP60 (r=0.931/0.992) and the PREREG
rule requires EVERY parent to agree, adding CAP/BP60-like parents helps only with a clean
per-parent signal; real power needs parents where the two scores genuinely DISAGREE.

**8. Applicability flags (`aptrunc check`, docs/APPLICABILITY.md).** CAP **UNRELIABLE**
(G-quadruplex), BP60 **UNRELIABLE** (G-quadruplex), KAN **CAUTION** (high entropy + high
disagreement), thrombin consensus GGTTGGTGTGGTTGG **UNRELIABLE** (G4 + short + low
complexity), a varied 40-mer control **OK**. The CAP/BP60 G4 flags are a genuine caveat:
their `g4_status` is NOT_ASSESSED and the canonical model does not represent G4 folding.

**9. Sample CAP plan (docs/plans/CAP/, frozen predictions.json).** Leading truncation keeps
positions **10-26** (length 17, `GAGGTCAGATGACTTCA`), knee prominence 0.198; shortlist of 5
with per-candidate applicability flags; parent applicability UNRELIABLE. Pre-registration
record carries config_sha256 + seed and a "register before testing" note.

**10. Predicted melting (Tm, docs/MELTING.md).** The full-length parents show a WEAK
predicted transition over 10-90 C (amplitude 0.045/0.033/0.018, all < 0.05) so their
predicted midpoint is n/a; the shorter leading truncations melt more sharply: CAP 43.4 C,
BP60 35.4 C, KAN 34.0 C.

**11. Consensus vs single-condition (docs/CONSENSUS.md + docs/VARIANCE_DECOMPOSITION.md).**
The leading candidate AGREES between the 37 C single condition and the 25/30/37/42 C
consensus for all three parents (CAP 10-26, BP60 39-60, KAN 81-98); shortlist overlap
0.40 / 1.00 / 0.40 and Spearman 0.994 / 0.993 / 0.972. The two-way variance decomposition
attributes **96-97%** of D's variance to real candidate differences, <0.5% to temperature,
and **2-4% to the candidate x temperature interaction** — exactly the reshuffle that lowers
CAP/KAN shortlist overlap below 1.

**12. Bayesian coverage (SYNTHETIC, docs/BAYES_MODEL.md).** The hierarchical-model credible
intervals are calibrated: theta_g coverage **50.3 / 80.1 / 90.3 / 94.8%** at nominal
50/80/90/95%; mu coverage close but slightly low at high levels (87.0% at 90%) with only 8
groups (most sensitive to the tau^2 prior).

**13. Learning-curve conclusions (SYNTHETIC, docs/ML_DESIGN.md).** A monotone-constrained
gradient-boosted model beats the unconstrained one most when data are scarce: held-out R2
gain +0.065 at train size 20, shrinking to +0.007 at 320; both plateau as data grow. The
monotone prior is regularization that pays off in this project's small-sample regime.

**14. Concerns for the authors.**
(a) **CAP and BP60 trip the G-quadruplex flag** — the canonical secondary-structure model
may not capture their real fold, so their predicted shape change (and Tm) carry that
caveat; prefer independent structure probing before relying on them.
(b) **Power at n=2 is ~0**; a non-null real result needs more parents, or parents where the
ensemble and MFE scores genuinely disagree (the screened UTexas leads point at these).
(c) **Route-A per-type/per-cut split unreproduced** from the underspecified rule; the
shipped literal + leaf rule matches the 34/both-ends-23 headline but a different composition
(logged under A2). Decide the exact filter deliberately before any headline count.
(d) **Pre-existing flaky test surfaced (not caused by this pass):**
`test_exact_enum.py::test_small_sequences_match_enumeration_property` can fail (~0.3% of
random short sequences, bpp error up to ~5e-3 vs its 2e-3 tolerance). Verified root cause:
ViennaRNA's default `dangles=2` partition function is NOT an exact Boltzmann sum over
discrete structures (at `dangles=0` the enumeration matches the pf to 3.7e-9). score.py /
fold.py / exact_enum.py were never modified this pass; the test passed all 13 earlier
full-suite runs. I did NOT change the test, its tolerance, or the pipeline's folding; I only
cleared the untracked local `.hypothesis` cache. Recommend validating the pf cross-check at
`dangles=0` or widening/annotating the tolerance with the dangles rationale.
(e) The learning / divergence / Tm / Bayes / Wasserstein outputs are EXPLORATORY and run on
SYNTHETIC labels or coordinates only; real-label work is deferred to the two draft addenda
(PREREG_ADDENDUM_DRAFT.md, ML_PREREG_ADDENDUM_DRAFT.md) and is NOT part of the frozen PREREG.

**15. Exact commands to reproduce.**
```
.venv/bin/aptrunc ut-ingest --aptadb data/private/aptadb   # label-blind clean CSV + schema
.venv/bin/aptrunc ut-mine                                  # 162 leads
.venv/bin/aptrunc ut-screen                                # docs/UT_LEADS.md + reconciliation
.venv/bin/aptrunc igem-package                             # docs/IGEM_CURRENT_WORK.md + 4 figures
.venv/bin/aptrunc check --all                              # docs/APPLICABILITY.md
.venv/bin/aptrunc plan --all                               # docs/WETLAB_PROTOCOL.md + docs/plans/
.venv/bin/aptrunc melting --all                            # docs/MELTING.md
.venv/bin/python -m aptrunc.consensus                      # docs/CONSENSUS.md
.venv/bin/aptrunc power-projection                         # docs/UT_POWER_PROJECTION.md
.venv/bin/aptrunc ut-worksheet && .venv/bin/aptrunc ut-check-worksheet \
    --worksheet data/staging/example_filled_worksheet.csv  # staging workflow
.venv/bin/aptrunc divergence && .venv/bin/aptrunc variance --all   # D1, D2
.venv/bin/aptrunc affinity-fold --all && .venv/bin/aptrunc bayes   # D3, D4
.venv/bin/aptrunc ml-design && .venv/bin/aptrunc wasserstein       # D5, D6
.venv/bin/aptrunc run --parent CAP --consensus --keep 46-50 --max-length 40   # C2/C3 flags
.venv/bin/aptrunc batch --fasta examples/batch_example.fasta       # C6
make verify && make prereg-check && .venv/bin/python scripts/check.py
```

**16. Next steps.** (i) Resolve the four concerns above (G4 handling for CAP/BP60, the
exact-enum tolerance, the Route-A filter, the n=2 power) deliberately before freezing. (ii)
Acquire more parents / disagreeing parents per the power projection, then freeze PREREG and
run the gated real-label evaluation and the two draft addenda. (iii) Promote any staged
parents via the manual worksheet workflow. Nothing in this pass touched the frozen inputs or
read a real label.

<!-- end BUILD-OUT FINAL REPORT -->

## PREFLIGHT (build-out)
- Branch `main`; baseline tests **221**; UTexas workbook md5 OK (39e4838d14d7837be021f24daa87021d).
- sha256 (unchanged at end): variants 74487bd2…, parents 2957adf5…, config 6ca19c1f…, PREREG 06b7be3f….
- Deps added, pinned in requirements.txt + pyproject + requirements-lock.txt:
  `openpyxl==3.1.5`, `scikit-learn==1.9.1`.
- UTexas acknowledged (CC BY 3.0 US, Zenodo 10.5281/zenodo.8264921) in README + CITATION.cff.

## INVENTORY (existing vs new)
- Existing CLI: run/report/figures/validate-data/dryrun/disagree/screen. Existing modules
  REUSED (not reimplemented): fold, score, select, pipeline, disagree, pair_information,
  screen, robustness, exact_enum, stats_validation, retention, powerstudy_rule, preregeval,
  diagnostics, evaluate(gated). Existing docs: MATH, PAIR_INFORMATION, DISAGREEMENT,
  ABLATIONS, ROBUSTNESS, POWER_STUDY, EXACTNESS, COMPLEXITY, STATS_VALIDATION,
  PARENT_SELECTION, REPRODUCE, ARCHITECTURE.
- None of the build-out features (ut-*, igem-package, check, consensus, melting, plan,
  batch, constraints, KL/JS/Pinsker, variance decomposition, affinity-fold predictor,
  Bayesian eval, constrained learning) existed, so nothing was skipped.

## Decisions (build-out; newest first)
- Clean CSV `data/ut/ut_aptamers_clean.csv` is TRACKED and includes UTexas sequences
  (CC BY; sequences are not affinities) plus `has_numeric_kd`/`censoring` only. Affinity
  VALUES go to `data/ut/sealed/` (gitignored) behind `is_prereg_frozen`. raw + sealed dirs
  gitignored; `.DS_Store` gitignored.
- `post_selex` + `additional_info` curator free-text ARE kept in the clean CSV because
  Route-B mining needs the truncat|minimal|minimum|shorten keywords. They are curator
  notes used only for keyword matching, never as affinity for selection/ranking (HARD
  LIMIT 1 is about USING affinity to select, which never happens). Flagged for authors.
- `kind` = DNA if the type name contains 'DNA' else RNA (for folding); DNA/RNA never mixed.

## C6 — batch over a FASTA (DONE)
- `src/aptrunc/batch.py` + `aptrunc batch --fasta FILE [--kind] [--full]`. Parses a FASTA
  (multi-line sequences), infers DNA/RNA per sequence (U→RNA, T→DNA) unless `--kind` forces
  it, folds/scores each via the pipeline, and writes `batch_summary.csv` + `batch_summary.json`
  with one row per sequence (leading candidate, knee prominence, applicability flag).
  `--full` also writes the usual per-sequence run outputs. Label-free.
- Bad/too-short sequences are recorded in an `errors` list (not crashes). Example
  `examples/batch_example.fasta` (toy DNA + RNA hairpins) scores 3/3.
- Tests (tests/test_batch.py = 5): FASTA parse (multi-line, header id); kind inference;
  run_batch on the example (3 scored, DNA+RNA, required fields, label-free); error handling
  (illegal/too-short recorded); CLI. Full suite 322 + 5 = **327**; overclaim clean.

## C2 — candidate-space constraints for run (DONE)
- `src/aptrunc/constraints.py` + three OPT-IN flags on `aptrunc run`: `--keep START-END`
  (candidate must retain those 1-based positions), `--max-length L` (kept length <= L),
  `--trim-primers` (remove both primer regions: retained region strictly inside
  (primer_5p_end, primer_3p_start), from the parent row). They filter the candidate set
  before scoring; the score itself is unchanged.
- Default `run` (no flag) is **byte-identical** — confirmed by `make verify` (CAP/BP60
  hashes unchanged + determinism PASS). When a constraint is active the summary gains a
  `constraints` field and the candidate set shrinks (e.g. CAP: 2210 → 596 with
  `--keep 46-50 --max-length 40` → leading 46-73; → 351 with `--trim-primers` → leading
  44-58). Empty result or `--trim-primers` without primers fails with a clear message.
- Tests (tests/test_constraints.py = 8): parse_keep; is_active; keep/max_length/trim_primers
  filtering; no-constraint passthrough; empty-result SystemExit; CLI opt-in (default has no
  constraints key, `--max-length` shrinks the set). Full suite 314 + 8 = **322**; overclaim
  clean; `make verify` PASS.

## E — self-review (DONE)
- Frozen-file re-hash: variants/parents/config/PREREG all UNCHANGED vs preflight
  (74487bd2…, 2957adf5…, 6ca19c1f…, 06b7be3f…). `make prereg-check` PASS (UNFROZEN);
  `make verify` PASS (determinism + 8 CAP/BP60 CSV hashes unchanged + full suite);
  `scripts/check.py` overclaim scan clean.
- Label-leak gate hunt: nothing tracked under data/private, data/ut/raw, data/ut/sealed;
  the clean + leads CSVs carry only `has_numeric_kd` (existence) + `censoring`, never a
  value; sealed-affinity loading and every evaluation path (preregeval, final_report,
  figures_eval) are gated behind `is_prereg_frozen`; none of the new D-series modules read
  sealed/raw/private. Forbidden-word scan: deliverables clean; the only hits are
  meta-references inside PROGRESS.md (an internal log), not claims.
- Re-ran `aptrunc igem-package`: igem_data.json + the data JSONs are byte-identical; only
  the 4 SVGs differed by matplotlib's embedded timestamp/glyph-IDs (reverted).
- Final test count **332** (collected + passed) vs baseline **221** (+111; none weakened or
  deleted). FINAL REPORT written at the top of this file.

## D6 — Wasserstein 'stretch' lens (EXPLORATORY) (DONE)
- `src/aptrunc/wasserstein.py` + `aptrunc wasserstein` + `docs/WASSERSTEIN.md`. An
  exploratory 1-Wasserstein (earth-mover) companion to the TVD disruption score: it charges
  for HOW FAR pairing mass moves along the sequence (mass on the genomic line, unpaired at
  self, deleted partners must move at a cost = genomic distance), averaged over retained
  positions and normalized by (n-1) to [0,1]. Label-free; not part of PREREG.
- Distinct lens: headline disagreement vs TVD ranking is 0.191 (CAP) / 0.153 (BP60) over
  all candidates — it penalizes long-range rearrangements TVD cannot see. D_wass range
  0.002-0.205 (CAP) / 0.005-0.316 (BP60). Offered for context only (like the retention
  estimator in MATH §9); no label, no binding claim.
- Tests (tests/test_wasserstein.py = 5): position_w1 line distance (move mass 2 → W1 2);
  parent-vs-itself = 0; mass rows sum to 1 + D_wass in [0,1]; compare-on-toy distinct lens;
  committed doc EXPLORATORY + parents + no overclaim. Full suite 327 + 5 = **332**;
  overclaim clean.

## D5 — constrained learning + learning curves (DONE)
- `src/aptrunc/ml_design.py` + `aptrunc ml-design` + `docs/ML_DESIGN.md` +
  `docs/DATA_REQUIREMENTS.md` + **`ML_PREREG_ADDENDUM_DRAFT.md`** (new draft; PREREG.md
  untouched). EXPLORATORY; SYNTHETIC labels only; no real Kd.
- Encodes domain knowledge (lower predicted shape change = predicted better → log
  fold-change monotone non-decreasing in the shape-change features) as
  `monotonic_cst=[1,1,0,0]` on scikit-learn `HistGradientBoostingRegressor`, and compares
  its learning curve to the unconstrained model on synthetic monotone data.
- **Learning-curve conclusions (for the final report):** on CAP features with a synthetic
  monotone target (noise 1.0), the monotone constraint helps most when data are scarce —
  held-out R2 gain monotone−unconstrained is +0.065 at train size 20, shrinking to +0.007
  at 320 (Spearman 0.575→0.623 at n=20); both curves rise and plateau. The monotone prior
  acts as regularization in the small-sample regime, exactly this project's situation.
- `docs/DATA_REQUIREMENTS.md` (parents, variants, measurement quality, label hygiene,
  leave-one-parent-out) + `ML_PREREG_ADDENDUM_DRAFT.md` (fixed features + constrained model
  + CV protocol + guardrails; DRAFT / NOT FROZEN).
- Tests (tests/test_ml_design.py = 6): model constraints set correctly; learning curve
  rises + bounded; monotone helps-or-ties at small n; deterministic; run-on-toy structure;
  committed docs + draft clean + DRAFT marker. Full suite 308 + 6 = **314**; overclaim
  clean (~2:16).

## D4 — Bayesian hierarchical model + coverage (DONE)
- `src/aptrunc/bayes.py` + `aptrunc bayes` + `docs/BAYES_MODEL.md`. A partial-pooling
  hierarchical normal model (parents share a population: y_g ~ N(theta_g, sigma_g^2),
  theta_g ~ N(mu, tau^2), tau^2 ~ InvGamma(1,1)) with a numpy-only vectorized Gibbs
  sampler. SYNTHETIC only; no real label.
- **Bayesian coverage (for the final report):** over 400 synthetic datasets (8 parents,
  heterogeneous sigma), the theta_g credible intervals are calibrated — empirical coverage
  50.3% / 80.1% / 90.3% / 94.8% at nominal 50/80/90/95%. mu coverage is close but slightly
  low at high levels (87.0% at 90%, 93.8% at 95%) with only 8 groups (the quantity most
  sensitive to the tau^2 prior) — reported honestly.
- Partial pooling shown: high-sigma parents' noisy estimates shrink more strongly toward
  the shared mean than low-sigma parents — the right behaviour for this project's regime
  (few parents, noisy effects).
- Tests (tests/test_bayes.py = 6): Gibbs shapes + low-noise sanity; credible-interval
  ordering + self-coverage; theta coverage near nominal (0.9 within 0.05); deterministic;
  shrinkage increases with sigma; committed doc has model + coverage + disclaimer + no
  overclaim. Full suite 302 + 6 = **308**; overclaim clean.

## D3 — exploratory affinity-fold predictor (SYNTHETIC) (DONE)
- `src/aptrunc/affinity_fold.py` + `aptrunc affinity-fold` (`--parent` / `--all`) +
  `docs/AFFINITY_FOLD.md` + **`PREREG_ADDENDUM_DRAFT.md`** (new draft file; PREREG.md
  untouched). EXPLORATORY, not part of the PREREG method.
- Features are label-free fold features (length reduction, ensemble/MFE predicted shape
  change, their gap) from the pipeline. Labels are **SYNTHETIC** (a known linear function of
  standardized features + Gaussian noise); **no real Kd is read**. An OLS predictor is fit
  on a 70% train split and evaluated held-out.
- Synthetic recovery behaves correctly (held-out): CAP R2 0.965→0.632→0.099 and Spearman
  0.978→0.782→0.305 as noise rises 0.25→1→4; coefficient recovery ~1.0 at low noise. This
  shows the fitting MACHINERY works on synthetic data and collapses under noise; it is not
  evidence about real aptamers.
- `PREREG_ADDENDUM_DRAFT.md` proposes the future real-label protocol (fixed label-free
  features; leave-one-PARENT-out CV; held-out Spearman + bootstrap; real labels read ONLY at
  evaluation, never for selection/tuning; predictions frozen first). Marked DRAFT / NOT
  FROZEN / NOT part of current pre-registration.
- Tests (tests/test_affinity_fold.py = 6): low-noise recovery vs high-noise collapse;
  deterministic fit; label-free feature table; demo structure; draft markers + synthetic
  disclaimer; committed doc + draft EXPLORATORY/clean. Full suite 296 + 6 = **302**;
  overclaim clean.

> NOTE (pre-existing flaky test, surfaced this pass, NOT caused by the build-out): during
> D3's full-suite run, the hypothesis property test
> `test_exact_enum.py::test_small_sequences_match_enumeration_property` drew the short RNA
> `GGCAAAAGC` and failed (bpp error 5.1e-3 > its 2e-3 tolerance). Root cause (verified):
> ViennaRNA's default `dangles=2` partition function is NOT an exact Boltzmann sum over
> discrete structures — at `dangles=0` the enumeration matches the pf to 3.7e-9, but at
> `dangles=2` the bpp differs by up to ~5e-3 for ~0.3% of short sequences. This is
> independent of the build-out (score.py/fold.py/exact_enum.py were never modified this
> pass) and passed all 13 earlier full-suite runs. I did NOT weaken the test or its
> tolerance, and did NOT change the pipeline's folding; I only cleared the untracked local
> `.hypothesis` example cache to restore the pre-session state. Recommendation for the
> authors: validate the pf cross-check at `dangles=0` (where it is exact) or widen/annotate
> the property-test tolerance deliberately with the dangles-model rationale.

## D2 — variance decomposition (DONE)
- `src/aptrunc/variance.py` + `aptrunc variance` (`--parent` / `--all`) +
  `docs/VARIANCE_DECOMPOSITION.md`. Scores every terminal candidate at 25/30/37/42 C and
  splits the total sum of squares of ensemble D EXACTLY into candidate + temperature +
  interaction (balanced two-way ANOVA, one obs/cell). Reuses the C3 scoring; reads no label.
- **Result (for the final report):** the score's variation is overwhelmingly real
  candidate differences — CAP 96.0% candidate / 0.2% temperature / 3.8% interaction; BP60
  97.4% / 0.5% / 2.1%; KAN 96.8% / 0.4% / 2.8% (reconstruction error 0.0). Temperature is a
  tiny main effect; the 2-4% interaction is exactly what reorders the shortlist across
  temperatures (ties directly to the C3 consensus overlap < 1).
- Tests (tests/test_variance.py = 6): exact split + fractions sum to 1; pure
  candidate/temperature/interaction matrices give 100% to the right term; toy integration
  (candidate signal dominates, exact reconstruction); committed doc has parents + reading +
  no overclaim. Full suite 290 + 6 = **296**; overclaim clean.

## D1 — divergences + Pinsker (DONE)
- `src/aptrunc/divergence.py` + `aptrunc divergence` + `docs/DIVERGENCES.md` (+ a static
  Section 10 added to docs/MATH.md pointing to it). Adds, on the SAME per-position
  distributions that define D (score.py), the Jensen-Shannon divergence (bits, symmetric,
  bounded [0,1]) and the KL divergence (nats), plus a numerical Pinsker check. Diagnostic
  only; does NOT change the primary score; reads no label.
- Mathematical finding: `KL(parent || candidate)` is **+infinity exactly when the
  truncation deletes parent pairing mass** (candidate puts 0 on the DELETED category) — the
  generic case — so KL is unusable as a score; the bounded JSD is the companion. Pinsker
  (TVD <= sqrt(KL/2)) is verified on epsilon-smoothed distributions and holds with slack at
  every position. `tvd_rows` reproduces `score._tvd_core` (D_tvd for CAP's leading = 0.0819,
  matching its D_raw).
- Benchmark (leading truncation): CAP D_tvd 0.0819 / D_JS 0.0340 bits; BP60 0.0257 / 0.0050;
  KAN 0.0888 / 0.0298; KL +inf for all three (17/22/18 positions with deleted mass);
  Pinsker holds for all.
- Tests (tests/test_divergence.py = 7): TVD equals score._tvd_core; rows are proper
  distributions; JSD symmetric + in [0,1]; parent-vs-itself = 0; KL +inf iff deleted mass;
  Pinsker holds + bounds; committed doc has Pinsker/JS + parents + no overclaim. Full suite
  283 + 7 = **290**; overclaim clean.

## C5 — wet-lab plan + frozen predictions (DONE)
- `src/aptrunc/plan.py` + `aptrunc plan` (`--parent` / `--sequence` / `--all`). Turns the
  label-free shortlist into a testable plan: per parent it writes **plan.csv** (rank, kept
  positions, length, length reduction, predicted shape change, per-candidate applicability
  flag, and the truncated SEQUENCE), **plan.md** (human-readable, with controls +
  disclaimers), and **predictions.json** (a FROZEN pre-registration record of the predicted
  ranking). Reuses pipeline + applicability; reads no label.
- `predictions.json` is deterministic (NO wall-clock; provenance = config_sha256 + seed) so
  it does not churn on re-run; it carries the folding disclaimer + a "register before
  testing; do not edit after" note. The git commit timestamps it.
- `docs/WETLAB_PROTOCOL.md` (generic): design → register predictions → synthesize (each
  truncation + full-length parent positive control + scrambled negative control) → assay
  with the parent paper's method/buffer (ITC/BLI) → pre-registered Kd-ratio readout (PREREG
  2.0) → interpretation. States plainly that a good predicted shape change is a hypothesis,
  not a result, and repeats the G-quadruplex (CAP/BP60) + low-power caveats.
- Example plans committed under `docs/plans/CAP/` and `docs/plans/BP60/`. CAP leading =
  10-26 (len 17), parent applicability UNRELIABLE (G4); the predicted ranking's sequences
  are exact subsequences of the parent (test-verified).
- Tests (tests/test_plan.py = 6): build_plan writes label-free artifacts; plan sequences
  match their coordinates; predictions.json deterministic; committed CAP/BP60 examples
  (CAP leading 10-26, UNRELIABLE, config hash matches live config); protocol has disclaimer
  + controls + PREREG + no overclaim; CLI `plan --sequence`. Full suite 266 + 6 = **272**;
  overclaim clean.

## C4 — predicted melting midpoint (Tm) (DONE)
- `src/aptrunc/melting.py` + `aptrunc melting` (`--parent` / `--sequence` / `--all`). Folds
  a sequence across a 10-90 C sweep (reusing the `fold` seam, cached per temperature) and
  tracks foldedness theta(T) = 1 - mean(P_unpaired) = expected fraction of paired
  nucleotides. The **predicted melting midpoint** is where theta crosses halfway between
  its low- and high-temperature plateaus (linear interpolation). Context only; not a
  ranking signal and not a measured Tm.
- **Tm behavior (for the final report):** the full-length parents show a WEAK predicted
  transition over 10-90 C (amplitude 0.045 CAP / 0.033 BP60 / 0.018 KAN, all below the 0.05
  threshold), so their predicted midpoint is reported as **n/a** (ill-defined) — an honest
  result: foldedness stays ~0.46-0.53 across the sweep. The shorter leading truncations
  melt more sharply and DO get a midpoint: CAP 10-26 → 43.4 C, BP60 39-60 → 35.4 C,
  KAN 81-98 → 34.0 C. Tm shift vs parent is n/a because the parent midpoints are n/a.
- `docs/MELTING.md` + `docs/melting_curves.png` (curves with the predicted midpoint marked).
  Carries the folding disclaimer and repeats the CAP/BP60 G-quadruplex caveat.
- Tests (tests/test_melting.py = 6): midpoint interpolation on a synthetic linear melt
  (Tm = 50 C); flat curve → n/a; foldedness + curve in [0,1] and ascending temps; analyze
  keys; CLI `melting --sequence`; committed doc has disclaimer + parents + no overclaim.
  Full suite 260 + 6 = **266**; overclaim clean.

## C3 — consensus across folding temperatures (DONE)
- `src/aptrunc/consensus.py` re-scores the SAME terminal candidates at 25/30/37/42 C and
  ranks them by a **consensus** (mean rank across temperatures), then reports how much the
  consensus shortlist agrees with the single-condition (37 C) shortlist. Reuses the
  existing pipeline (score_all_candidates / analyze_method / build_shortlist); candidate
  generation is identical across temperatures so rows align by index. Reads no label.
- Exposed as **`aptrunc run --parent <ID> --consensus`** (opt-in: writes consensus.json +
  consensus_candidates.csv into the run dir and adds a consensus block to the summary; the
  default `run` output is byte-identical — confirmed by `make verify`, CAP/BP60 hashes
  unchanged) and `python -m aptrunc.consensus` (writes docs/CONSENSUS.md over CAP/BP60/KAN).
- **Consensus vs single-condition (for the final report):** CAP leading 10-26 single =
  10-26 consensus (agree), overlap 0.40, Spearman 0.994; BP60 39-60 = 39-60 (agree),
  overlap 1.00, Spearman 0.993; KAN 81-98 = 81-98 (agree), overlap 0.40, Spearman 0.972.
  The leading candidate agrees for all three, but CAP/KAN shortlists reshuffle below the
  leader (overlap 0.40) and CAP's per-temperature leader moves (25 C 9-26, 42 C 6-29) — a
  genuine temperature caveat on any single-condition shortlist. BP60 is fully stable.
- Tests (tests/test_consensus.py = 5): structure + bounds on a toy; determinism; files
  written are label-free and the caller's cfg temperature is restored; `--consensus` is
  opt-in via the CLI (no consensus.json without the flag); committed doc has disclaimer +
  the three parents + no overclaim. Full suite 255 + 5 = **260**; overclaim clean;
  `make verify` PASS.

## C1 — applicability check (DONE)
- `aptrunc check` (CLI around the existing src/aptrunc/applicability.py): `--sequence`
  (+`--kind`), `--parent`, `--parent-csv`, `--no-fold` (cheap checks only), and `--all`
  (writes docs/APPLICABILITY.md). Short sequences are allowed on purpose (flagging them is
  the point), so `check` bypasses the run-time min-length gate.
- Verdict precedence UNRELIABLE (any G-quadruplex; ViennaRNA cannot model G4) > CAUTION
  (length out of [25,150], low complexity <=6 distinct 3-mers, mean positional entropy
  >1.5 bits, or ensemble-vs-MFE disagreement >0.30) > OK. Thresholds come from
  configs/diagnostics.yaml (uncalibrated warnings, not tuned cutoffs).
- **Honest finding (flagged for authors + final report):** the two primary parents CAP and
  BP60 BOTH trip the G-quadruplex flag → **UNRELIABLE**. Their `g4_status` in
  data/parents.csv is NOT_ASSESSED and the canonical secondary-structure model does not
  represent G4 folding, so their predicted shape change assumes a fold that may not be the
  real one. Stated plainly in docs/APPLICABILITY.md. KAN → **CAUTION** (high entropy + high
  disagreement). thrombin consensus GGTTGGTGTGGTTGG → **UNRELIABLE** (G4 + short + low
  complexity). A varied 40-mer control → **OK**.
- docs/APPLICABILITY.md documents the rules/thresholds + the benchmark/example verdict
  table + the CAP/BP60 caveat; carries the folding disclaimer.
- Tests (tests/test_applicability.py = 6): G4 detection; cheap benchmark/example verdicts
  (CAP/BP60 UNRELIABLE, KAN not-UNRELIABLE, thrombin UNRELIABLE, control OK); entropy +
  disagreement rules via an injected fold result (no enumeration); thresholds load from
  diagnostics; committed doc has the disclaimer + CAP/BP60 caveat + no overclaim; verdict is
  label-free. Full suite 249 + 6 = **255**; overclaim scan clean.

## B0 — iGEM package (DONE)
- `aptrunc igem-package` (src/aptrunc/igem.py) writes docs/IGEM_CURRENT_WORK.md and
  docs/igem_figures/ with **four captioned figures** (PNG + SVG + .md caption each):
  (1) `cap_tradeoff` — CAP length reduction vs predicted shape change, Pareto frontier +
  shortlist circled + leading knee (10-26, len 17) annotated; (2) `disagreement_scatter`
  — ensemble vs MFE predicted shape change over all 2210 CAP truncations (headline 0.210,
  Spearman 0.777); (3) `leads_funnel` — 1902 UTexas rows → 940 mineable → 162 leads → 50
  with coordinates → 39 screenable parents; (4) `power_projection` — projected PREREG-rule
  power vs number of parents (SYNTHETIC labels).
- **Every annotated number is read from a source file**, and the provenance is recorded in
  docs/igem_figures/igem_data.json (figure → {number: value, source file}). The CAP numbers
  come from docs/igem_figures/cap_shortlist.json / cap_disagreement.json (written from the
  same fold/score pass); the funnel from the tracked UTexas CSVs; the projection from
  docs/igem_figures/power_projection.json.
- New shared module `src/aptrunc/power_projection.py` (reused by A5): projects the EXACT
  PREREG rule's ensemble_supported rate for k parents built by sampling CAP/BP60 templates
  with replacement and planting a SYNTHETIC signal (no real Kd). Honest finding: with a
  clean signal power rises to ~1.0 by ~8 parents, but under noise the rule's unanimity
  requirement (every parent must point the same way) keeps power near 0 and even declines —
  so power comes from parents where the two scores genuinely DISAGREE, not from more
  CAP/BP60-like parents. Grid/sims configurable in configs/diagnostics.yaml
  (`power_projection:`); default 400 sims × 400 boot, seed 20261031.
- Reuses existing machinery: `disagree.analyze` (one fold/score pass feeds both CAP
  figures), `pipeline.build_shortlist`, `viz.disagreement_scatter_fig`,
  `powerstudy_rule.{precompute,_plant,_M,_point_dp,_pooled_boot_ci}`.
- Disclaimers carried on the page + captions: folding ("Computer predictions of folding.
  They do not show that a shortened aptamer binds its target.") and synthetic
  ("Synthetic-data results show the method works under stated assumptions. They are not
  evidence about real aptamers.").
- Tests (tests/test_igem.py = 9): artifacts present; each figure's numbers match its source
  JSON; funnel RE-DERIVED from the tracked UTexas CSVs equals the recorded funnel (and is
  monotone); funnel_counts pure logic; doc carries both disclaimers + no overclaim; power
  projection deterministic, bounded [0,1], rejects k<2; igem_data.json has no affinity
  terms. Full suite 240 + 9 = **249**; overclaim scan clean. (Re-run in Phase E.)

## A5 — power projection by number of parents (DONE)
- `aptrunc power-projection` (CLI around the `src/aptrunc/power_projection.py` module built
  in B0) writes `docs/UT_POWER_PROJECTION.md` + `docs/ut_power_projection.png` +
  `docs/ut_power_projection.json`. Same projection the iGEM figure 4 uses; here it is
  written up as a standalone, label-blind deliverable.
- **Projected ensemble_supported rate (for the final report):** at noise 0 (clean planted
  signal) power climbs 0.00 (k=2) → 0.22 (k=6) → 0.975 (k=8) → 1.00 (k>=12); at noise 1 it
  stays <=0.052 and DECLINES as parents are added (2→0.010, 4→0.052, 8→0.030, 16→0.000); at
  noise 2 similar. The honest conclusion: because the ensemble and MFE scores are nearly
  collinear on CAP/BP60 (r=0.931/0.992) and the PREREG rule requires EVERY parent to point
  the same way, more CAP/BP60-like parents only help when the per-parent signal is clean;
  under noise the unanimity requirement makes more parents worse. Power comes from parents
  where the two scores genuinely DISAGREE, not from more similar parents.
- 400 sims/cell × 400 bootstrap, seed 20261031, grid [2,3,4,6,8,12,16,24,32] × noise
  {0,1,2}; all configurable in configs/diagnostics.yaml `power_projection:`.
- Tests (tests/test_power_projection.py = 3): settings loader; write_doc from a small
  result carries the synthetic disclaimer + table + correlations; committed doc↔json
  consistent, bounded [0,1], no overclaim. (Core determinism/bounds/k>=2 covered in
  test_igem.py.) Full suite 280 + 3 = **283**; overclaim clean.

## A4 — staging worksheet for new parents (DONE)
- `src/aptrunc/ut_worksheet.py` + `aptrunc ut-worksheet` / `aptrunc ut-check-worksheet`.
  Respects HARD LIMIT 3: new parents go to `data/staging/`, never into the frozen
  parents.csv/variants.csv/config.yaml/PREREG.md; promotion is a deliberate human step the
  tool does NOT perform.
- `ut-worksheet` writes a label-blind worksheet seeded from the top screenable UTexas leads
  (parent sequence + child start/end coordinates pre-filled; parent_id/name/variant_id
  blank). Columns: parent_id, name, kind, parent_sequence, source_doi, variant_id, start,
  end, notes — **no affinity column**.
- `ut-check-worksheet` validates: required columns; **hard refusal of any affinity/Kd
  column** (kd|affinity|ic50|ec50|dissoc, HARD LIMIT 1); non-empty parent_id not already in
  the frozen parents.csv; kind DNA/RNA; alphabet matches kind (no mixed DNA/RNA);
  1<=start<=end<=len and kept length>=min_length; consistent parent_sequence per id. Exits
  non-zero on failure.
- Committed: `data/staging/new_parents_worksheet.csv` (seeded template, 12 rows/5 parents)
  + `data/staging/example_filled_worksheet.csv` (a completed, check-passing example) +
  `docs/ADDING_PARENTS.md` (the 4-step workflow + the frozen-files rule).
- Tests (tests/test_ut_worksheet.py = 8): worksheet is label-blind; blank template fails;
  committed filled example passes; affinity column rejected; bad kind/mixed-alphabet/
  out-of-range/short-length flagged; duplicate of a frozen parent flagged; CLI exit codes;
  doc + example clean. Full suite 272 + 8 = **280**; overclaim clean.

## A3 — screening + database reconciliation (DONE)
- `aptrunc ut-screen` (src/aptrunc/ut_screen.py): ranks the Route-A leads that carry
  in-database coordinates by the EXISTING `pair_information` machinery only (predicted
  shape change on real coordinates; no affinity value ever read). **39 screenable parents.**
  Each lead gets an applicability flag from the new shared `applicability.py` (G-quadruplex
  regex, low-complexity / entropy, length, ensemble-vs-MFE disagreement → OK / CAUTION /
  UNRELIABLE). Output: docs/UT_LEADS.md (ranked, captioned, label-blind).
- Top lead by predicted shape change: DOI 10.1021/jf801957h, parent_serial 10000654
  (4 differently-ordered variant pairs across 4 variants) — flagged **UNRELIABLE** by
  applicability (short / low-complexity), so it is shown but not recommended. This is a
  predicted folding result, not evidence that a shortened aptamer binds.
- Reconciliation against AptaDB (src/aptrunc/ut_screen.py `reconcile`): aggregate counts
  and identifiers only, never a sequence/affinity copied out of `data/private/`.
  ut_sequences **1495**, aptadb_sequences **1258**, aptadb_pmids **467**, exact-sequence
  overlaps **94**, PMID overlaps **508**, length discrepancies **0**. Row-level detail is
  written to data/private/ut_aptadb_reconciliation_detail.csv (gitignored); the tracked
  docs/DATABASE_RECONCILIATION.md carries only the aggregate counts.
- `applicability.py` built here as shared infra (the screen needs a per-lead flag); the
  `aptrunc check` CLI + docs/APPLICABILITY.md + its own tests come in C1. Applicability
  thresholds live in configs/diagnostics.yaml (uncalibrated; not tuned against any label).
- Tests (tests/test_ut_screen.py = 5): screen ranks by predicted shape change and is
  coordinate-only (no affinity col in output); applicability flags thrombin consensus
  UNRELIABLE; reconciliation regression counts (94 / 508 / 0); reconciliation copies no
  sequence into tracked output; screen output carries the folding-prediction disclaimer.
  Full suite 235 + 5 = **240**; overclaim scan clean.

## A2 — lead mining (DONE; Route A regression PARTIAL)
- `aptrunc ut-mine` (src/aptrunc/ut_mine.py): Route A (exact substring within DOI+type,
  >=12 nt, cut type + all match positions, `unambiguous_leaf` tag) + Route B (post-SELEX
  keyword `truncat|minimal|minimum|shorten`) merged into a label-blind lead table keyed on
  a stable `row_id` (serials are NOT unique: 45 repeat, 407 blank -> added `row_id` to the
  clean CSV).
- **Route B EXACT regression: 146 flagged rows / 82 papers / 13 papers with >=3.** The
  additional-information field matches 11 more (reported separately, not in the 146).
- Route A literal substring = **50** child sequences / 39 groups; `unambiguous_leaf` subset
  = **34** (stated headline) / 32 groups, **both-ends = 23** (stated). Explicit
  parent-serial rows = **12** (reported separately).
- PARTIAL/BLOCKER: could not reproduce the stated Route-A per-type (25/6/3) and per-cut
  (23/10/1) split from the task's substring description (the original filtering is
  underspecified). My documented rule matches the 34 headline + both-ends 23 but a
  different composition (ssDNA 17 / ssRNA 12 / 2'F 5; 3'-only 7 / 5'-only 4). Reported
  honestly; nothing was tuned, and no affinity value was used.
- Merged: **162 leads** (route A-only 16, AB 34, B-only 112); 50 have coordinates; 108
  need paper reading (curator-flagged with no in-database substring parent). The lead
  table carries `has_numeric_kd` (existence only), never an affinity value.
- Tests (tests/test_ut_mine.py = 5): cut-type; Route B 146/82/13; Route A 50 + leaf 34 +
  both-ends 23 + parent-serial 12; merge is a row_id union (50/146/162); no affinity cols.

## A1 — UTexas ingestion (DONE)
- `aptrunc ut-ingest [--aptadb DIR]` (src/aptrunc/ut_ingest.py): md5 guard (fails loudly);
  sequence parsing (strip 5'/3' labels/whitespace, uppercase, flag non-ACGTU → excluded
  from mining); length-vs-reported check; label-blind clean CSV; sealed affinity file +
  `load_sealed_affinities` gated on `is_prereg_frozen`; aggregate ingest report;
  docs/APTADB_SCHEMA.md (file + column names + row counts only — no AptaDB rows).
- Counts: 1902 rows; **940 mineable**, 407 empty, 555 modified-excluded; 1112 numeric-Kd
  (existence only), 26 censored. Clean CSV has NO affinity column; `censoring` ∈ {<,>,~,''}.
- Tests (tests/test_ut_ingest.py = 9): parse/censoring/kind units; md5 guard rejects a
  wrong file; sealed loader refuses while unfrozen; clean CSV has no affinity cols +
  regression counts (1902/940/1112); `data/private/` is untracked (HARD LIMIT 2); full
  end-to-end ingest when the workbook is present. Full suite 221 + 9 = 230.

# ======== CREDIBILITY PASS (Nov 1, 2026): core-model scientific review ========

> Scientific-credibility pass on the core disruption model: formal spec, exact-
> enumeration validation, numerical/complexity analysis, statistical-machinery
> verification, ablations, an exploratory second estimator, reproducibility, and a
> self-review. No outcome labels. Branch `main`; `.venv/bin/python3`.

# ============== CREDIBILITY-PASS FINAL REPORT (read first) ==============

**1. Per-task status (all DONE) + tests.** Preflight + Tasks 1-8 all DONE. Test count
**221** vs **baseline 197** (+24; none weakened or deleted). One commit per task on
`main`; nothing pushed. `hypothesis==6.170.14` added as a pinned test dependency.

**2. Gates.** `make verify` = determinism PASS **and** the 8 CAP/BP60 CSV hashes match the
recorded values (new regression guard). `make prereg-check` = PASS (UNFROZEN).
`scripts/check.py` overclaim scan = clean. The four preflight files re-hash to their
start-of-run values (variants 74487bd2…, parents 2957adf5…, config 6ca19c1f…, PREREG
06b7be3f…); `git diff` of config.yaml and PREREG.md vs session start is empty.

**3. Task 2 — exactness (max errors vs exhaustive enumeration, ViennaRNA 2.7.2).** bpp
**5.3e-4**, ensemble free energy **5.5e-4 kcal/mol**, MFE energy **0.0** (and the MFE
structure identical in every case), and D(ViennaRNA) vs D(exact ensemble) **8.9e-5**. The
exploratory retention estimator matches enumeration to **4.1e-5**. A version/results guard
test fails loudly if a different ViennaRNA shifts the recorded values.

**4. Task 4 — statistical machinery (simulation; rule unchanged).** 95% bootstrap coverage
= **0.96 / 0.95 / 0.90** (ensemble-stronger / weak-edge / equal-predictive; the 0.90 is at
the true=0 boundary with ~10 variants). PREREG decision-rule type-I = **0.000** (identical
scores) / **0.060** (independent noise) / **0.053** (equal signal) — conservative. A
within-parent permutation test sits near nominal 0.05 (0.000 / 0.067 / 0.047).

**5. Task 5 — ablation summary (top-5 overlap / knee shift vs baseline).** Tie-break and
boundary window: no effect by construction (1.00 / 0 nt — they don't enter D or the
frontier). z-score normalization: large (CAP knee +58, KAN +98 nt). Excluding deleted
partners (vs lumping): large (CAP overlap 0.20 / knee +75; KAN overlap 0.20 / knee +159,
knee flips to none). Temperature (25 C) and parameter set (Mathews1999) also material (see
docs/ROBUSTNESS.md). So the deleted-partner and normalization choices move the
recommendation materially.

**6. Concerns for authors.** (a) The deleted-partner handling and the normalization choice
materially change the shortlist/knee (docs/ABLATIONS.md); they should be fixed and recorded
deliberately before freezing. (b) The kept Evaluation dry-run reaches the pre-existing
`powerstudy_rule.load_real_coords`, which reads the full variants.csv incl. `status`
(SYNTHETIC labels, never real Kd); unchanged. (c) The Dockerfile and GitHub Actions CI are
UNTESTED here (no Docker/Actions locally). (d) `complexity.py` timings are wall-clock (not
byte-reproducible); its numerical-stability numbers are deterministic across fresh
processes. (e) Data-provenance: 9 BP60 variant rows have empty `notes`, so the verification
note falls back to the `status` provenance field (not a Kd/outcome).

**7. Next steps.** (i) Decide + record the deleted-partner and normalization choices in
PREREG given the ablation sensitivity. (ii) Push to exercise CI/Docker (not pushed here).
(iii) If the retention estimator is pursued, pre-register it separately — it is EXPLORATORY
and ranks truncations very differently from both ensemble and MFE. (iv) Real-label
evaluation stays gated until PREREG is frozen. Nothing here is described as validated;
real-label evaluation has not been run.



## PREFLIGHT (credibility pass)
- Branch `main`, clean tree. Baseline tests: **197**.
- sha256: variants `74487bd2…`; parents `2957adf5…`; config `6ca19c1f…`; PREREG
  `06b7be3f…` (re-checked in Task 8).

## Decisions (credibility pass; newest first)
- Added `hypothesis==6.170.14` as a pinned TEST dependency (requirements.txt +
  pyproject `[dev]`) for Task 2 property tests. Not a runtime dependency; the property
  tests also guard with `importorskip`, and CI installs requirements.txt so it is present.

## Task 8 — self-review (DONE)
- Gate hunt (git grep): the NEW credibility modules (exact_enum, complexity,
  stats_validation, ablations, retention) read no variants.csv and no kd_value/
  ratio_vs_parent/censored_no_binding; none reference any real-label entrypoint
  (evaluate_real/load_benchmark/evaluate_parent/aggregate_paired/build_final_eval_report/
  generate_eval_figures) from cli/app/examples. variants.csv is read only by the gated
  evaluate.py, the usecols pair_information, the synthetic dryrun path, and validate_data.
- Forbidden words (validated/proves/proven/prove/discovery/revolutionary): none in tracked
  files (excl. PROGRESS/CONTEXT/PREREG); overclaim scan clean.
- Re-hashed the four preflight files: all identical to start (variants/parents/config/
  PREREG). `git diff 63cfc22 -- config.yaml PREREG.md` empty.
- Determinism of new scripts (fresh process): exact_enum.measure, stats coverage/type_i
  (seeded), ablations, retention comparison, and complexity.numerical_summary all
  reproduce; complexity's wall-clock TIMINGS are inherently non-deterministic (noted).
- make verify = determinism + key-hash regression PASS; make prereg-check PASS (UNFROZEN);
  full suite **221** passed.

## Task 7 — reproducibility and engineering (DONE)
- **Dockerfile** (python:3.13-slim; ViennaRNA 2.7.2 via requirements.txt; `pip install -e .`;
  CMD `make check PY=python`). UNTESTED locally (no Docker here); a build recipe only, like CI.
- **requirements-lock.txt**: full transitive `pip freeze` (51 pins) alongside the direct
  requirements.txt.
- **docs/REPRODUCE.md**: the exact command for every doc (DISAGREEMENT / PAIR_INFORMATION /
  PARENT_SELECTION / ROBUSTNESS / EXACTNESS / COMPLEXITY / STATS_VALIDATION / ABLATIONS +
  MATH S9 retention) plus env setup, make verify/prereg-check/check, and the version guard.
- **make verify now regenerates + checks the 8 CAP/BP60 CSV sha256 against recorded values**
  (regression guard), in addition to the two-run determinism check.
- Docstrings added to all 28 remaining public functions (manifest/plots/viz + the new
  diagnostic/validation modules); a scan confirms 0 public functions left undocumented.
- docs/ARCHITECTURE.md updated with a "Label-free diagnostic, screening, and credibility
  modules" section.
- **Data-provenance test** (tests/test_data_provenance.py = 3): every parents.csv (4) and
  variants.csv (28) row has a DOI (`10.xxxx/...`) and a verification note; the loader reads
  only provenance columns via a usecols allow-list EXCLUDING kd_value/kd_sd/ratio_vs_parent/
  censored_no_binding (a guard test asserts this).
- Decision: 9 BP60 variant rows have empty `notes` but are DOI'd + peer-reviewed; since data
  is immutable (sha must not change), the verification note falls back to the `status`
  provenance field (verified/...), which is not a Kd/outcome value. Logged.
- Full suite **221**.

## Task 6 — exploratory second estimator: core-structure retention (DONE; NOT in PREREG)
- `src/aptrunc/retention.py`: retention = Z_constrained / Z_unconstrained via ViennaRNA
  hard constraints (`hc_add_bp` ENFORCE) on the parent's retained MFE pairs =
  exp(-(F_c - F_u)/RT) in (0,1]. `D_retention = 1 - retention` (lower = better). Reuses the
  cached unconstrained candidate fold; only the constrained pf is new.
- Derived in docs/MATH.md Section 9 (relation to ensemble free energies). Verified against
  the Task-2 exhaustive enumeration: **max error 4.1e-5**. Marked EXPLORATORY / NOT in
  PREREG everywhere (module docstring, MATH.md, tests).
- Comparison via the Task-1 disagreement tool (headline): retention vs ensemble / vs MFE =
  0.54 / 0.46 (CAP), 0.50 / 0.40 (BP60), 0.74 / 0.49 (KAN) — larger than ensemble-vs-MFE
  (0.21 / 0.22 / 0.45), so retention is a genuinely distinct ranking lens.
- Tests (tests/test_retention.py = 3): in (0,1] + matches enumeration; empty core -> 1.0;
  score_all_retention columns valid. Full suite **218**.

## Task 5 — label-free ablations of design choices (DONE)
- `src/aptrunc/ablations.py` + docs/ABLATIONS.md: ensemble top-5 shortlist overlap and knee
  shift vs the baseline (min-max, lumped DELETED, config tie-break, 37 C / Mathews2004) on
  CAP/BP60/KAN. **Nothing tuned.**
- Findings (real numbers): tie-break `[.,end]` vs `[.,start]` overlap 1.00 / knee 0 (only
  reshuffles ties); boundary window is diagnostic-only -> 1.00 / 0 by construction; z-score
  normalization moves a lot (CAP knee +58 nt, KAN +98); **excluding deleted partners
  (renormalize) vs lumping moves a lot** (CAP overlap 0.20 / knee +75; KAN overlap 0.20 /
  knee +159, knee flips to none) -> the deleted-handling choice is material; temperature
  25 C and parameter-set Mathews1999 read from robustness.json (also material).
- Decision: boundary-window and tie-break do not enter D or the frontier geometry, so
  their shortlist/knee effect is reported structurally (1.0 / 0); the exclude-deleted
  variant is an ALTERNATIVE aggregation implemented only in ablations.py (score.py is
  unchanged).
- Tests (tests/test_ablations.py = 3): helper math; ablate_sequence on the toy returns
  in-range rows for all method axes; exclude-vs-lump differs for >=1 candidate. Full
  suite **215**.

## Task 4 — statistical-machinery verification (simulation) (DONE)
- `src/aptrunc/stats_validation.py` simulates 2 parents x 10 variants (5 successes each)
  with synthetic ensemble/MFE scores and runs the ACTUAL PREREG machinery (`preregeval`
  concordance, variant-level bootstrap, `decide`). The PREREG rule is NOT changed.
- docs/STATS_VALIDATION.md (R=150, 1000 bootstrap resamples, 300 permutations):
  - **95% bootstrap coverage:** ensemble-stronger 0.96, weak-edge 0.95, equal-predictive
    0.90 (slightly low at the true=0 boundary with ~10 variants — finite-sample, wide CIs).
  - **Type-I of the decision rule:** identical scores 0.000, independent noise 0.060,
    equal signal 0.053 — low/conservative (needs both parents same sign AND pooled CI
    excluding 0; exactly 0 when the two scores are identical).
  - **Permutation sanity check:** type-I near nominal (0.000 / 0.067 / 0.047), looser than
    the PREREG rule, as expected.
- Honest reading: the estimator/rule are approximately calibrated; this says nothing about
  whether either method predicts binding on real aptamers.
- Tests (tests/test_stats_validation.py = 5): true-diff sign; identical -> type-I exactly
  0; null type-I controlled; coverage reasonable + deterministic; permutation p in (0,1].
  Full suite **212**.

## Task 3 — numerical and computational analysis (DONE)
- Vectorized `fold._positional_entropy` (was an O(n^2) per-position Python loop called on
  every fold). **BYTE-IDENTICAL pipeline outputs:** `make verify` CAP/BP60 CSV hashes are
  unchanged (7ca2…/ecc1…/159c…/a579… and c09f…/f5b0…/b627…/a0d4…); a test asserts the
  vectorized entropy equals the old loop to 1e-12.
- src/aptrunc/complexity.py + docs/COMPLEXITY.md (measured): runtime ~ **n^3.44** and ~
  **candidates^1.03** over n=20..80 (candidates Theta(n^2)); 4-worker speedup **2.89x**;
  warm on-disk cache **15.1x**. Profiled hotspot = ViennaRNA folding (C). Numerics:
  n=300 pf stays finite (bpp row-sum max 0.990 via `exp_params_rescale`), float32-vs-
  float64 D delta 1.4e-9, normalization ties -> all-zero D_norm (no divide-by-zero).
- Decision: the only clear Python inefficiency safe to fix without changing outputs was
  the entropy loop (a diagnostic, not in the hashed CSVs); vectorized + verified. Folding
  itself is C and already scaled; left unchanged.
- Tests (tests/test_numerics.py = 4): long-seq pf finite/bounded; float32≈float64 D;
  normalization ties (minmax + zscore); entropy vectorization vs reference loop.
  Full suite **207**.

## Task 2 — exactness validation vs exhaustive enumeration (DONE)
- `src/aptrunc/exact_enum.py`: an INDEPENDENT enumerator of all nested canonical (incl.
  GU/GT wobble) structures with min hairpin TURN=3 for short sequences; exact Boltzmann
  weights from `fc.eval_structure` (same energy model as the pf); exact Z/G, bpp
  marginals, and MFE. Shares no code with McCaskill/Zuker.
- Verified vs ViennaRNA 2.7.2 (docs/EXACTNESS.md): **max bpp err 5.3e-4, max ensemble
  free-energy err 5.5e-4 kcal/mol, MFE energy err 0.0 and the MFE structure identical in
  every case; D from ViennaRNA bpp vs D from the exact ensemble max err 8.9e-5.** Errors
  are ViennaRNA's internal dekacal rounding; the canonical+wobble pair set reproduces
  Vienna's ensemble (tight agreement confirms it).
- Tests (tests/test_exact_enum.py = 6): enumeration matches pf/bpp/MFE within tol;
  D(vienna) == D(enum) within tol; DNA+RNA both covered; a ViennaRNA version/results
  GUARD with hardcoded 2.7.2 values (TOY mfe -4.8, ens -5.0246, D(4,4)=0.206168/0.0,
  D(7,0)=0.412214/0.5) that fails loudly on drift; and TWO hypothesis property tests
  (invariants P1/P2/P4 on random candidates; short-sequence enumeration agreement).
- Decision: tolerances set ~4x above measured maxima (bpp/G 2e-3, MFE 1e-6, D 1e-3).
  hypothesis pinned (Task 1); property tests guard with importorskip. Full suite **203**.

## Task 1 — formal specification docs/MATH.md (DONE)
- Notation + definitions: Boltzmann ensemble, partition function Z and RT, bpp matrix,
  per-position categorical distribution over {unpaired, paired-with-retained-j, lumped
  DELETED}, positional TVD, disruption D, and MFE as a point mass. Selection described as
  layered on top of D (not part of it).
- Properties with proofs/sketches, each cross-referenced to its test: P0 proper
  distributions; P1 D∈[0,1]; P2 D(parent,parent)=0; P3 TVD is a metric on distributions
  but D is NOT a metric between candidates (different per-candidate domains, asymmetric
  parent-only reference, no identity of indiscernibles / triangle); P4 point-mass identity
  D_MFE = fraction of retained positions whose MFE state differs; **P5 lumping deleted
  partners is EXACT** (candidate mass there is identically 0), not an approximation; P6
  complexity (candidates Θ(n²), folding O(n³)/O(n²) mem, full run O(n⁵) naive, cache helps).
- Section 9 reserved for the Task-6 exploratory estimator. Overclaim-clean.

<!-- ============================================================================ -->
<!-- CONTINUATION RUN (Nov 1, 2026): label-free disagreement / screening tools.   -->
<!-- Newest-at-top. The FINAL REPORT for this run is filled at the very end.       -->
<!-- ============================================================================ -->

# ============ CONTINUATION RUN: label-free disagreement tools (read me first) ============

> This run adds label-free diagnostics (ensemble-vs-MFE disagreement), a
> candidate-parent screening tool, an interactive UI, robustness checks, an RNA/CI
> pass, and examples. Nothing here reads real Kd / outcome labels. Branch: `main`.
> Uses the project-local `.venv/bin/python3`.

# ===================== FINAL REPORT (this run; read first) =====================

**1. Per-task status (all DONE) and tests.** Preflight, Task 0, 1, 2, 3, 4, 5, 6, 7, 8
all DONE. Test count **197** vs **baseline 156** (+41 added; none weakened or deleted;
one logged navigation change in tests/test_app.py). One commit per task on `main`,
nothing pushed.

**2. Gate checks.** `make prereg-check` = PASS (UNFROZEN as expected; config.yaml
sha256 6ca19c1f… unchanged). `make verify` = determinism PASS + full suite 197 passed.
`scripts/check.py` overclaim scan = clean. data/variants.csv and data/parents.csv
re-hash to the preflight values; `git diff` for config.yaml and PREREG.md vs session
start is empty.

**3. Headline disagreement + why power was ~0.** Over ALL enumerated candidates
(Task 1): CAP **0.210**, BP60 **0.219**, KAN **0.452** (0 = identical ranking, 1 =
fully reversed). At the MEASURED variant coordinates (Task 2, coordinates only):
CAP **7/45** variant pairs (0.156) and BP60 **9/55** (0.164) are ordered differently
by ensemble vs MFE; the other ~84% are ordered identically and cancel exactly in the
ensemble-minus-MFE pairwise concordance. So only ~7-9 pairs per parent can move d_p,
and only if they straddle success/failure. Plain verdict: this bound PARTLY explains
the ~0 power — it tightly limits how large d_p can be — but since neither parent has
0 differently-ordered pairs, the bound does not pin d_p to exactly 0; the remaining
cause is small n (2 parents, within-parent bootstrap, the both-parents-plus-CI rule).
The fix is label-free screening of more parents (Task 3) chosen for many
differently-ordered pairs, recorded before unblinding.

**4. Launch the UI.** From this folder:
```
./run_demo.sh                 # opens your browser at http://localhost:8501
./run_demo.sh --headless      # serve without opening a browser
```
Pages: **Home** (one-click toy/CAP/BP60/KAN demos: shortlist + ensemble-vs-MFE
frontier + headline disagreement); **Run** (bring your own sequence); **Explore**
(parent + temperature 20-45 C + min_length + method; frontier with knee/fallback,
shortlist, candidate picker -> parent vs candidate bpp heatmaps + per-position trace;
a saved-robustness panel); **Disagreement** (live headline + scatter + top-k table +
the CAP/BP60 differently-ordered-pairs panel); **Screen** (upload a CSV or use the
example -> ranked table + figure); **Evaluation (dry run)** (SYNTHETIC banner + lock
panel); **PREREG status** (read-only). No page offers a real-label path.

**5. Robustness summary (label-free, nothing tuned).** Top-5 shortlist overlap vs the
37 C / DNA_Mathews2004 baseline, and knee shift: CAP overlap 0.00-1.00, knee shift
<=8 nt; BP60 overlap 0.20-1.00, knee shift <=2 nt (most stable); KAN overlap
0.00-1.00, knee jumps 63 nt under DNA_Mathews1999. Only two DNA parameter sets are
available (Mathews2004, Mathews1999); salt is supported. Reading: the recommendation
can move materially with temperature, parameter set, and salt, so any single-condition
shortlist is a caveat, not a fixed answer. Full table in docs/ROBUSTNESS.md.

**6. Concerns for authors.** (a) The KEPT Evaluation dry-run reaches
`powerstudy_rule.load_real_coords`, which is pre-existing and reads the full
variants.csv incl. the `status` column (to filter verified rows); it uses SYNTHETIC
labels and never real Kd, but if strict status/Kd isolation is wanted it could switch
to a usecols allow-list. I left it unmodified to preserve existing behavior/tests.
(b) The CI workflow is UNTESTED here (GitHub Actions can't run locally); the strict
pins are assumed to have cp311 Linux wheels. (c) `disagree`/`screen --parent` resolve
sequences via the pre-existing `cli.load_parent_row`, which loads the whole parents.csv
row (the parent's own kd_value sits unused in the dict); never variants.csv, never a
variant outcome. (d) Across ALL candidates the two scores disagree more (0.21-0.45)
than at the few measured coordinates; the power problem is specifically coordinate-level.
(e) Screening ranks on disagreement: label-free, but it does NOT guarantee a top-ranked
parent is informative about function.

**7. What to do next.** (i) Fix and RECORD the screening rule + candidate list, then
run `aptrunc screen` and pick new benchmark parents with many differently-ordered
pairs, all BEFORE unblinding any Kd. (ii) Push to confirm the GitHub Actions CI runs
green (I did not push). (iii) If a notebook is wanted, `pip install nbformat` and add
examples/quickstart.ipynb (skipped here). (iv) Freezing PREREG remains the authors'
step and is not needed for these label-free tools. Nothing here is described as
validated; real-label evaluation has not been run.



## PREFLIGHT (this run)
- Branch `main`; working tree clean at start; remote `mine` = github.com/jismv/aptrunc (never pushed).
- Baseline test count: **156 passed** (`.venv/bin/python -m pytest -q`).
- data/variants.csv sha256 = `74487bd2addab79fba8305a1eb58c2a84e8d757b33893d4b4cc151dca58a9f4c`
- data/parents.csv  sha256 = `2957adf565f60fe8d58217d77f0731343672ccfdfba0eb3c90dd117307afc8c6`
- config.yaml sha256 = `6ca19c1fd36c37824b52b19bb5c1c0d391639b9a8f4f5f232829476815777524` (must stay unchanged)
- (All four re-checked at the end in Task 8.)

## Decisions (this run; newest at top)
- **Headline disagreement score (fixed once, detail #1):** fraction of candidate
  PAIRS whose ordering by ensemble disruption differs from ordering by MFE
  disruption; an exact tie in EITHER score for a pair counts as 0.5 for that pair.
  0 = identical ranking, 1 = fully reversed. Defined in one code function and in the
  docs; not changed after seeing numbers.
- **Python base:** `.venv` built with python3.13 (3.13.3) to match the frozen pins
  (ViennaRNA 2.7.2, numpy 2.3.5, ...). System `python3` is 3.14 and is not used.
  Conservative: matches the environment the deps were frozen against.
- **Parent Kd columns:** HARD LIMIT 1 forbids variants.csv Kd/ratio/status. Being
  conservative I also avoid parents.csv `kd_value`/`kd_sd`: the label-free tools read
  only parent_id/name/kind/length/sequence (+ primer boundaries) and variant
  start/end coordinates.

## Task 8 — self-review (DONE)
- Gate hunt (git grep): the only variants.csv readers are `pair_information` (usecols
  allow-list, coordinates only — new), and the pre-existing `evaluate.py` (gated by
  is_prereg_frozen), `powerstudy_rule.py` (dryrun, synthetic labels), `validate_data.py`
  (integrity), `build_data.py` (writer). No real-label entry point
  (evaluate_real/build_final_eval_report/generate_eval_figures/aggregate_paired/
  load_benchmark/evaluate_parent) is referenced by cli.py, app.py, examples, or the
  Makefile. So no CLI command, Makefile target, UI page, or example reads variant Kd or
  runs real-label evaluation while unfrozen.
- Forbidden words (#4: validated/proves/proven/prove/discovery/revolutionary): git grep
  across tracked files (excluding PROGRESS/CONTEXT/PREREG) finds none; overclaim scan clean.
- data/variants.csv = 74487bd2…, data/parents.csv = 2957adf5… — identical to preflight.
  `git diff 63cfc22 -- config.yaml PREREG.md` empty (both unchanged since session start).
- Determinism: `aptrunc disagree --parent CAP` twice and `aptrunc screen` on the example
  twice gave byte-identical JSON + CSV (sha256 match).
- make prereg-check PASS (UNFROZEN); make verify determinism PASS + full suite **197**.

## Task 7 — examples (DONE)
- examples/quickstart.py: a commented Python-API walkthrough on the toy that mirrors the
  CLI (score_all_candidates -> analyze_method/build_shortlist -> headline disagreement ->
  screen.screen_one/rank_results). Runs from anywhere (ROOT-relative paths), no labels,
  writes no files.
- examples/walkthrough.md: exact commands for setup, run, disagree (+ --all), screen,
  pair_information, robustness, the Python API, and the UI (`./run_demo.sh`), with the
  label-free disclaimer.
- **quickstart.ipynb SKIPPED + logged:** nbformat/jupyter are not installed (not in
  requirements); the notebook was not added and nothing was auto-installed.
- Tests (tests/test_examples.py = 2): quickstart.py runs end-to-end (exit 0, expected
  output) and walkthrough.md lists the core commands + the disclaimer. Full suite **197**.

## Task 6 — RNA path and CI (DONE)
- tests/test_rna_path.py (7): an RNA sequence folds under **RNA_Turner2004**; DNA and RNA
  never share a param set (and keep their `kind`); the pipeline, `disagree`, and `screen`
  paths all work for RNA (record RNA_Turner2004); mixed alphabets raise (T under RNA, U
  under DNA) in `validate_sequence` and in `screen.load_candidates`. Plus an Explore-page
  AppTest on "toy RNA".
- .github/workflows/ci.yml: on push + pull_request, Python 3.11, `pip install -r
  requirements.txt` + the package, then `make check PY=python` (overrides the Makefile's
  `.venv` default to the CI interpreter; runs the overclaim scan + full suite).
  `fetch-depth: 0` so the git/PREREG-freeze tests behave as on a full clone.
- **UNTESTED HERE:** GitHub Actions cannot be run locally. The workflow is validated only
  as YAML and by confirming the local `make check PY=python` override resolves to
  `python scripts/check.py`. The strict pins (numpy 2.3.5, ViennaRNA 2.7.2, scipy 1.18.1,
  ...) are assumed to have cp311 manylinux wheels; if any lacks a 3.11 Linux wheel, CI
  would need a pin bump.
- Full suite **195**.

## Task 5 — robustness of the scoring (label-free) (DONE)
- `src/aptrunc/robustness.py` re-scores the SAME candidates under varied folding
  conditions vs the 37 C / DNA_Mathews2004 baseline, reusing the pipeline. The DNA
  param-set axis is handled by temporarily swapping `fold._PARAM_SETTERS` + clearing the
  cache around a SERIAL run (no fold.py edits, no cache collisions, no reimplementation).
- Axes: temperature {25,30,37,42}; DNA param sets = every DNA loader ViennaRNA exposes
  (Mathews2004 + Mathews1999; logged as the only two available); salt {0.15,1.0} M
  (md.salt supported). Reports top-5 shortlist overlap vs baseline, knee location +
  shift (nt), has_knee, prominence, headline disagreement. **No setting tuned.**
- docs/ROBUSTNESS.md + docs/robustness.json (real numbers): CAP top5 overlap 0.00-1.00,
  knee shift <=8 nt; BP60 0.20-1.00, knee shift <=2 nt (stable); KAN 0.00-1.00, knee
  jumps 63 nt under Mathews1999. Honest reading: temperature / param-set / salt can move
  the shortlist materially, so a single-condition result is a caveat, not a fixed answer.
- Explore page gained a "Robustness (saved results)" section that READS
  docs/robustness.json (the UI never recomputes it).
- Tests (tests/test_robustness.py = 3 + 1 app): param sets include the baseline;
  `_param_override` changes then restores the recorded param set; `analyze_sequence` on
  the toy restores globals and yields overlaps/headlines in range with temperature +
  param_set axes present; the Explore panel renders the saved table. Full suite **187**.

## Task 4 — interactive UI (DONE)
- app.py extended from 3 to 7 pages (sidebar): **Home** (default), **Run** (kept),
  **Explore**, **Disagreement**, **Screen**, **Evaluation (dry run)** (kept), **PREREG
  status** (kept). Every new page calls the SAME functions as the CLI (pipeline /
  disagree / pair_information / screen); label-free disclaimer + plain-language help on
  each control; spinners on folds; `st.cache_data(_compute)` + the on-disk fold cache.
- Home: one-click preloaded demos (toy/CAP/BP60/KAN) -> shortlist + ensemble/MFE frontier
  + headline disagreement, no typing; "what you are looking at" panel.
- Explore: parent picker + temperature (20-45 C, default 37) + min_length + method
  (ensemble/MFE/both); frontier with knee ("fallback, not a detected knee" kept),
  ranked shortlist, candidate picker -> parent vs candidate base-pair-probability
  heatmaps + per-position disruption side by side. (Robustness-panel hook present for
  Task 5.)
- Disagreement: live Task 1 (headline metric, scatter, top-k table) + the Task 2
  differently-ordered-pairs panel for CAP/BP60 (coordinates only).
- Screen: upload a candidates CSV or use the bundled example -> ranked table + figure.
- Kept Evaluation (dry run, SYNTHETIC banner + lock panel) and PREREG status; no
  real-label evaluation path anywhere in the UI.
- run_demo.sh now opens the browser by default and prints the URL; `--headless` keeps the
  old no-browser behavior. README gained an "Explore it" section with the one command.
- Tests (tests/test_app.py = 11; was 5): each new page loads+runs on the toy; UI==CLI
  identical shortlist AND identical headline disagreement on the toy; a guard that the new
  pages read parents/variants with a usecols allow-list excluding Kd/ratio/status (driven
  incl. BP60). Full suite **183**.
- Test change (HARD LIMIT 3 log): the two original Run-page tests now navigate to the
  "Run" page first because the new default landing is "Home"; assertions unchanged (NOT
  weakened).
- Concern: the KEPT Evaluation dry-run uses `powerstudy_rule.load_real_coords`, which is
  pre-existing and reads the full variants.csv incl. the `status` column (to filter
  verified rows); it uses SYNTHETIC labels, never real Kd. Left unmodified to preserve
  existing behavior/tests; flagged for authors (could switch to a usecols allow-list).
- LAUNCH: `./run_demo.sh` from this folder (add `--headless` to skip opening a browser).

## Task 3 — candidate-parent screening tool (DONE)
- `aptrunc screen --candidates candidates.csv` (columns id, kind, sequence, optional
  measured_variants "start-end;start-end"). New `src/aptrunc/screen.py` reuses Task 1
  (`disagree.analyze`) + Task 2 (`pair_information.variant_scores` /
  `differently_ordered_pairs`); no scoring reimplemented.
- Screening criterion (FIXED, in `RULE_TEXT`): rank by the FRACTION of differently-ordered
  measured-variant pairs when variants are given, else the headline disagreement; both in
  [0,1] so mixed candidates are comparable; ties broken by id. Integer count also reported.
- Output: screen_ranking.csv (all Task-1 metrics + variant counts + screening score/basis
  + rank), screen_ranking.png (`viz.screen_ranking_fig`), screen.json (disclaimer + rule).
- examples/candidates_example.csv = 3 synthetic DNA parents (SYN1/SYN2 with variants, SYN3
  without). Example ranking: SYN2 (0.333, variant-pairs) > SYN3 (0.273, headline fallback)
  > SYN1 (0.000). docs/PARENT_SELECTION.md states the rule, fix-and-record-before-labels,
  and that screening is label-free but does NOT guarantee a parent is informative.
- Tests (tests/test_screen.py = 7): rank order + id tie-break; variant-spec parsing incl.
  errors; missing-column / bad-kind / out-of-range-variant errors; fallback vs variant
  basis; end-to-end run on the example. Full suite **177**.

## Task 2 — pair-information diagnostic (coordinates only) (DONE)
- `src/aptrunc/pair_information.py` reads ONLY coordinate/label-free columns via a
  usecols allow-list (ALLOWED_VARIANT_COLS / ALLOWED_PARENT_COLS); kd_value/kd_sd/
  ratio_vs_parent/censored_no_binding/status are never loaded. Scores each measured
  variant by reusing `fold()` + `score.score_candidate` (no reimplementation);
  length_only reuses `baselines.score_length_only`.
- Per parent (CAP 10, BP60 11): Spearman/Kendall of ensemble, MFE and length_only vs
  fraction deleted; ensemble~MFE rank agreement; and the NUMBER + FRACTION of variant
  pairs the two scores order differently (the only pairs that can move the
  ensemble-minus-MFE concordance).
- Real numbers: CAP **7/45 (0.156)** differently-ordered, ens~MFE Spearman 0.83; BP60
  **9/55 (0.164)**, Spearman 0.88. length_only Spearman vs fraction deleted = 1.00
  (length_only IS fraction deleted).
- docs/PAIR_INFORMATION.md states the bound: pairs both scores order the same way
  cancel in the ensemble-minus-MFE difference, so only the differently-ordered pairs
  matter; d = 0 would pin d_p = 0 for every labeling. Plain verdict = **PARTLY**: ~84%
  of pairs cancel so power is tightly limited, but neither parent is at 0, so small n
  is the remaining cause; the fix is to screen new parents with MANY differently-ordered
  pairs (Task 3).
- Tests (tests/test_pair_information.py = 6): monkeypatch guard that the loaders pass a
  usecols excluding every forbidden column (fails if usecols=None or lists Kd/ratio/
  status); poisoned-CSV guard that forbidden values never reach outputs; variant counts
  10/11; differently-ordered identical->0 / reversed->all; analyze_parent has no outcome
  columns + deterministic; doc writes. Full suite **170**.

## Task 1 — disagreement diagnostic (DONE)
- `aptrunc disagree` (--parent | --parent-csv | --sequence+--kind; --out; --all). New
  `src/aptrunc/disagree.py` (headline score defined ONCE) + `diagnostics.py` (loads the
  new `configs/diagnostics.yaml`). Reuses `pipeline.score_all_candidates` +
  `analyze_method`; no scoring reimplemented. Figure = `viz.disagreement_scatter_fig`.
- Headline (detail #1) = fraction of candidate PAIRS ordered differently by ensemble vs
  MFE disruption; a tie in either score = 0.5 for that pair. Exact over all pairs
  (row-loop, O(n) memory); seeded pair sampling only when #candidates > 20000 (none of
  the five inputs hit this, so all exact).
- Writes per parent: disagreement.json (headline, Spearman+Kendall, top-5/10/20 overlap,
  Pareto-frontier Jaccard, knee-or-"no knee" per method, disclaimer),
  disagreement_candidates.csv, disagreement_scatter.png, manifest.json.
- docs/DISAGREEMENT.md table + plain-language reading (real numbers): CAP 0.210
  (Spearman 0.78), BP60 0.219 (0.72), KAN 0.452 (0.12), toy DNA 0.318, toy RNA 0.303.
  Reading is data-driven: across ALL candidates the two scores are positively correlated
  but not identical; the ~0 power is a COORDINATE-level fact (Task 2), not all-candidate.
- Ran on all five inputs (CAP, BP60, KAN, both toys) via `--all`.
- Tests (tests/test_disagree.py = 8): identical->0, reversed->1, tie=0.5, exact-vs-
  bruteforce with ties, pair-sampling reproducible + close to exact, top-k/Jaccard,
  determinism on toy, CLI writes outputs with no outcome columns. Full suite **164**
  (156 baseline + 8).

## Task 0 — set up in this folder (DONE)
- Created `.venv` (python3.13), `pip install -r requirements.txt` + `pip install -e .`;
  added `.venv/` to .gitignore.
- Fixed old-workspace paths: Makefile `PY` now resolves `.venv/bin/python3` relative
  to the Makefile dir (so `make -C <dir>` works); run_demo.sh `VENV="$HERE/.venv"`.
  The only in-folder old-path references were Makefile + run_demo.sh.
- README quickstart updated to the local `.venv`; stale "Homebrew Python 3.9" note replaced.
- `make prereg-check` PASS (UNFROZEN, as expected). `make verify` determinism PASS +
  full suite **156 passed**. `run_demo.sh` launches Streamlit from this folder
  (prints http://localhost:8501).

# ================== FINAL REPORT: PREREG v2 run (read first) ==================

1. PER-TASK STATUS (all DONE): T1 reconcile config+PREREG; T2 eval rules; T3
   synthetic decision-rule power study; T4 performance; T5 dry-run report; T6 UI;
   T7 self-review. Tests: 156 passed (baseline 129; +27).
2. make verify PASS; make prereg-check PASS (all 17 decision items; UNFROZEN as
   expected). Full suite green.
3. DISCREPANCIES PREREG vs earlier code (fixed): (a) the real v2 draft was in the
   untracked PREREG_DRAFT.md while PREREG.md held my stale item-1 TABLE -> promoted
   v2 to PREREG.md verbatim + the one authorized bootstrap edit, deleted the dup;
   (b) config had shuffle_control OFF (v2 = ON), and lacked 25 C + censored-exclude
   sensitivity keys -> added; (c) the old concordance ranked by Pareto tier, the v2
   rule ranks by the RAW disruption score (lower=better) -> implemented in preregeval;
   (d) old decide_verdict used "exceeds on both at primary"; v2 adds the pooled-CI
   condition + robust/fragile + length_only guard -> implemented; (e) bootstrap was
   pair-level; v2 (authorized edit) is variant-level, pair-level secondary.
4. SYNTHETIC rule check (docs/POWER_STUDY.md): false ensemble_supported under NULL
   ~0.015; under LENGTH-truth ~0.02; detection at the strongest planted ensemble
   effect (noise 0) = 0.000. READING: ensemble and MFE disruption are near-identical
   on CAP/BP60 (r=0.93, 0.99), so at n=2 the rule has almost no power -- it is safe
   (low false positive) but will almost always return no_detectable_difference. That
   is the honest expected real outcome; it uses no real Kd.
5. is_prereg_frozen NOW requires ALL of: (1) git tag prereg-v1 exists; (2) PREREG.md
   date/hash/commit fields filled (no '____'); (3) the sha256 in PREREG.md == sha256
   of config.yaml at the tagged commit; (4) the working-tree config.yaml still equals
   it. Any gap -> False (7 failure-mode tests).
6. CONCERNS FOR AUTHORS: (a) confirm I correctly promoted PREREG_DRAFT.md -> PREREG.md
   and the bootstrap-sentence edit; (b) at n=2 the decision rule is extremely unlikely
   to fire non-null -- consider adding parents or parents where the two scores
   disagree; (c) success_ratio / no-binding sensitivities do not change SYNTHETIC
   planted labels, so T3 robustness varies only min_length/temperature (noted).
7. UI: launch with `./run_demo.sh` (headless Streamlit); pages Run / Evaluation (dry
   run) / PREREG status. Tested headless with AppTest (load, run toy, invalid input,
   eval lock, prereg page, UI==CLI shortlist parity). UNTESTED: real browser
   rendering/interactivity and download-button file contents (only presence/logic
   are asserted).
8. BEFORE FREEZING (authors, not me): fill PREREG.md date/config-sha256/commit, add
   the "rules were fixed" statement, `git tag prereg-v1`; then is_prereg_frozen flips
   true and `preregeval.evaluate_real` / the final report can run on real Kd. I did
   none of these (HARD LIMIT 2). Nothing here is described as validated; real-label
   evaluation has not been run.

# ============ CONTINUATION RUN: PREREG v2 (newest; read me first) ============

**Preflight:** branch kiro-build; baseline 129 tests passing at commit 88a65d5.
data/variants.csv sha256 = 74487bd2addab79fba8305a1eb58c2a84e8d757b33893d4b4cc151dca58a9f4c
data/parents.csv  sha256 = 2957adf565f60fe8d58217d77f0731343672ccfdfba0eb3c90dd117307afc8c6
(re-checked at the end; see Task 7.)

## Decisions (this run)
- **Two PREREG files existed.** The real v2 draft (numbered decisions 1-7 + decision
  rules) was the untracked `PREREG_DRAFT.md`; `PREREG.md` was my stale item-1 table.
  I promoted `PREREG_DRAFT.md` VERBATIM to `PREREG.md` (the source of truth the prompt
  names), applied ONLY the authorized bootstrap-sentence edit (detail #4: resample
  variants, pair-level secondary, pooled = pair-weighted mean diff, discard empty
  resamples, 10000 real / 2000 sim), kept the freeze fields blank, and deleted the
  duplicate `PREREG_DRAFT.md`. No decision value was changed.
- config.yaml set to match v2: shuffle_control ON; added
  evaluation.temperature_sensitivity_C=[25.0], censored_no_binding_sensitivity=[exclude],
  bootstrap_resamples_sim=2000. (success_ratio/min_length/params/parents already matched.)
- enabled_baselines no longer lists shuffle_control (it is a diagnostic, not a ranking
  baseline), so the existing wiring test stays valid with shuffle_control now ON.

## Test changes (HARD LIMIT 4 log)
- Removed the old table-parser tests `test_prereg_matches_config` and
  `test_all_keys_present_count` (both were tied to the item-1 table FORMAT, which v2
  replaced with prose). Replaced by `test_prereg_check_passes_on_v2` and
  `test_prereg_check_covers_all_decisions`, which validate the SAME intent (PREREG
  agrees with config) via the new `prereg_check` parser. Not weakened.

## Concerns for authors
- PREREG.md now equals your v2 draft plus the one authorized bootstrap edit. Please
  confirm the promotion is what you intended and that the bootstrap wording is right.
- Decision rule 6 (ensemble_supported needs d_p>0 on BOTH parents AND pooled 95% CI
  excludes 0) with only n=2 parents and within-parent bootstrap is very unlikely to
  fire; "no detectable difference" is the probable outcome. Implemented as written.

## Task 7 — Self-review (DONE)
- Gate-bypass hunt: the only real-label assemblers are preregeval.evaluate_real,
  final_report.build_final_eval_report(synthetic=False), and
  figures_eval.generate_eval_figures(synthetic=False) -- all three refuse when
  unfrozen (verified live). No CLI subcommand (run/report/figures/validate-data/
  dryrun), Makefile target, env var, or examples/notebook runs real-label eval; the
  UI Evaluation page shows "Real-label evaluation locked" and offers no real path.
- Forbidden words (#8): found + fixed -- config.py docstring ("validated"),
  config.yaml comment ("proves"), HOW_IT_WORKS.md ("prove"), JUDGE_QA.md x3
  ("validated"/"well-validated"). Overclaim scanner (scripts/check.py +
  tests/test_overclaim.py) strengthened to enforce validated/proves/proven/prove;
  scan clean across README/docs/src/app.
- data/variants.csv + data/parents.csv re-hashed: IDENTICAL to preflight (unaltered).
- Determinism: dryrun twice at the same seed -> byte-identical HTML; make verify
  CAP/BP60 CSV hashes unchanged across the whole run.
- make verify PASS, make prereg-check PASS, full suite 156 passed.

## Task 6 — UI (DONE)
- app.py extended to 3 pages (sidebar): Run (inputs incl temperature; shortlist,
  frontier ensemble vs MFE, parent-vs-candidate bpp heatmaps + per-position trace,
  CSV/figure downloads, run config + ViennaRNA version), Evaluation (dry run)
  (SYNTHETIC banner, decision + robustness, pooled CI, sensitivity grid, limitations,
  HTML download; shows "Real-label evaluation locked: PREREG not frozen" and offers
  no real-data path), PREREG status (read-only prereg-check + config sha256).
- UI calls the SAME pipeline/dryrun/prereg_check code as the CLI; uses the on-disk
  fold cache (.fold_cache, gitignored) + a spinner. GLOSSARY-style help per control.
- Tests (tests/test_app.py = 5, AppTest headless): loads + runs toy; invalid input
  shows a friendly error; Evaluation page shows the lock + a decision metric; PREREG
  page renders; and UI and CLI produce IDENTICAL shortlists for the toy.
- README gained a "How to run the UI" section. Full suite 156.

## Task 5 — Dry-run report (DONE)
- src/aptrunc/dryrun.py + `aptrunc dryrun`: SYNTHETIC labels on real CAP/BP60 coords
  (no real Kd), full PREREG v2 layout -- per-parent concordance table (ens/mfe/
  length_only + d_p + succ/fail), pooled diff with variant-level 95% CI + discard
  rate + secondary pair-level CI, decision label, robustness label, length_only
  verdict (#7), the within-parent-noise sentence (#5), excluded-variant list, and
  the PREREG limitations block. "SYNTHETIC DRY RUN, NOT REAL RESULTS" banner on
  every section. Reproducible (seeded). Default scenario yields
  no_detectable_difference (expected).
- Updated docs/HOW_IT_WORKS.md (new "How the evaluation works (PREREG v2)" section)
  and docs/JUDGE_QA.md (evaluation-rule update) only where the rules changed.
- Tests: layout/banner/sections present; reproducible. Full suite 153.

## Task 4 — Performance (DONE)
- fold.py: optional on-disk pickle cache keyed on (sequence, alphabet, param set,
  temperature, salt, ViennaRNA version). pipeline.score_all_candidates gained
  n_workers (multiprocessing, spawn) and cache_dir; refactored to prefold candidate
  subsequences then score -> byte-identical to serial (verify hashes unchanged).
- config: folding.n_workers (default 1), folding.cache_dir (default null).
  DECISION: conservative default = serial/no-cache (reproducible, zero overhead on
  small/toy parents, keeps determinism tests stable); parallel + cache are opt-in via
  config/benchmark. Logged per the ambiguous-case rule.
- Benchmark (KAN, 98 nt, 3569 candidates; 4 workers): serial 19.9s, parallel 6.9s
  (2.91x), warm on-disk cache 2.0s (9.98x); cold cache 22.8s (write overhead).
  docs/PERFORMANCE.md written.
- Tests: parallel == serial byte-identical; disk cache cold==warm==no-cache
  byte-identical. make verify PASS; full suite 151.

## Task 3 — Synthetic validation of the decision rule (DONE)
- src/aptrunc/powerstudy_rule.py: real CAP(10)/BP60(11) coordinates + SYNTHETIC
  labels (exactly 3 failures/parent), 4 truths (null, ensemble, mfe, length) x 5
  noise levels, 2000 sims x 2000 variant-bootstrap resamples per cell. Only the
  measured variants are folded; pairwise matrices precomputed; per-sim bootstrap
  vectorized (einsum). Full run ~1m45s.
- KEY NUMBERS: false ensemble_supported under NULL ~ 0.015; under LENGTH-truth
  ~ 0.02; detection at the strongest ensemble effect (noise 0) = 0.000.
- WHY: r(ensemble, MFE disruption) = 0.93 (CAP), 0.99 (BP60) -- the two scores are
  nearly the same ranking, so the rule almost never separates them at n=2. Safe
  (low false positive) but near-zero power; no_detectable_difference is the
  expected real outcome. Written honestly into docs/POWER_STUDY.md (+ figure).
- No tuning. Test: precompute shapes, reproducible cell, low null false-positive.

## Task 2 — Evaluation rules (DONE)
- src/aptrunc/preregeval.py implements PREREG v2 details #1-#7 exactly, with pure
  (foldless) statistics so they are unit-tested directly: concordance (lower=better,
  ties=0.5, same pairs for all methods); pooled pair-weighted diff; variant-level
  bootstrap (stratified within parent, same resample across methods, discards 0-succ/
  0-fail resamples + reports discard rate) + secondary pair-level bootstrap; decide()
  (#6); robustness_label (robust iff pooled sign holds across all sensitivities);
  length_only_verdict (#7); build_parent_scores (#3 mapping/exclusion by identical
  (start,end)); sensitivity_settings + grid_pooled_diffs runner.
- Real-label path `evaluate_real` is gated by is_prereg_frozen (refuses unfrozen;
  tested). It is the ONLY place real Kd would be read, and only when frozen.
- Secondary metrics (top-1 reciprocal rank, Spearman of disruption vs log10 ratio)
  already exist in evaluate.py and are reported alongside (not decisive).
- Tests (tests/test_preregeval.py = 12): tie handling, empty-pair discard, mapping
  exclusion, all decision labels, robust vs fragile, length_only, sensitivity grid,
  gated refusal. Full suite 148 passed.
- Note: make verify re-run deferred to pipeline-touching tasks (4) + final (7);
  Task 2 is pure stats outside the run/determinism path (suite includes determinism).

## Task 1 — Reconcile config and PREREG (DONE)
- PREREG promoted to v2 (+authorized bootstrap edit); config.yaml reconciled.
- `make prereg-check` (src/aptrunc/prereg_check.py): all 17 decision items PASS,
  freeze = UNFROZEN, prints config.yaml sha256 (never writes it).
- 25 C verified under DNA params: CAP 37 C MFE -9.8 / ens -12.54 vs 25 C -14.9 /
  -16.77, same param set (DNA_Mathews2004). Folds + energies change.
- `is_prereg_frozen` STRENGTHENED to require: (1) git tag prereg-v1 exists; (2)
  date/hash/commit filled in PREREG.md; (3) PREREG sha256 == sha256 of config.yaml at
  the tagged commit; (4) working-tree config.yaml still equals it. Any gap -> False.
  7 gate tests cover each failure mode (injectable git hooks). The real draft stays
  UNFROZEN (no tag).
- make verify PASS; full suite 136 passed.

# ====================== FINAL SUMMARY (read me first) ======================

**What is done:** queue items 1-6, 8, 9, 10, 11, 12, 13, 14, 16, 17 (13 of 17).
Full suite **129 passed**; `make check` PASS; `make verify` determinism PASS.
Branch `kiro-build`, one commit per item, nothing pushed, only `samvar_isef/` touched.

**What is NOT done (honest):**
- Item 7 (performance / multiprocessing): DEFERRED by choice to spend budget on the
  headline results + robustness. Serial CAP run is ~30 s, which is fine.
- Item 15 (examples/ + notebook): NOT reached (ran out of budget).
- The SECOND PASS (repeat review/tests/docs): NOT reached.
- Nothing is broken; no failing tests.

**What YOU must decide / do:**
1. Freeze `PREREG.md` (fill date, config sha256, git commit, freeze statement;
   remove all `____`). Until then the real-label evaluation is gated and refuses to run.
2. Confirm the frozen choices: primary_metric=pairwise_concordance, success_ratio=2.0,
   min_length=15, primary_parents=[CAP, BP60].
3. Provide KAN m2/m4-m8 sequences (figure-only) if you want the supporting analysis.
4. Confirm the BP60 Table-1-vs-Section-3.1 sequence discrepancy with the authors
   (flagged in data notes; not altered by me).

**Exact demo commands** (use the venv python3 / the `aptrunc` command; MPLBACKEND=Agg):
```
/Users/jigur/gitclone_kiro/agentic-workshop/venv/bin/python3 -m pip install -e .
/Users/jigur/gitclone_kiro/agentic-workshop/venv/bin/aptrunc validate-data
/Users/jigur/gitclone_kiro/agentic-workshop/venv/bin/aptrunc run    --parent CAP --out results
/Users/jigur/gitclone_kiro/agentic-workshop/venv/bin/aptrunc report --parent CAP --out results
/Users/jigur/gitclone_kiro/agentic-workshop/venv/bin/aptrunc figures --all --out figures
./run_demo.sh            # Streamlit app (headless)
make verify              # determinism + full test suite
python -m aptrunc.powerstudy          # regenerate docs/POWER_STUDY.md
python -m aptrunc.controls_extra      # regenerate docs/SHUFFLE_CONTROL.md (slow, ~3 min)
```

**3 results worth looking at first:**
1. **Power study** — `docs/POWER_STUDY.md` + `docs/power_study.png`. Null false-win
   rate ~0.50 at n=2/3/5; rises with effect/n. Shows small-n is weak evidence.
2. **Shuffle control** — `docs/SHUFFLE_CONTROL.md` + `docs/shuffle_CAP.png`,
   `docs/shuffle_BP60.png`. HONEST: real knee prominence is NOT unusually high vs
   dinucleotide shuffles (CAP ~33rd pct, BP60 ~8th).
3. **Heatmap figures** — `aptrunc figures --all` -> `figures/CAP_heatmap.png`,
   `figures/BP60_heatmap.png` (5' vs 3' cut disruption landscape; see docs/FIGURES.md).

**Key checks (from the earlier build, still green):** brute-force TVD cross-check,
point-mass identity (incl. internal-deletion path), stem-loop a=4,b=4 << a=7.

# ===========================================================================

## STATUS SUMMARY (queue run; newest at top)

DONE: [items 1-6, 8, 9, 10, 11, 12, 13, 14, 16, 17]
IN PROGRESS: [none; stopping point — budget]
BROKEN: [nothing; full suite 129 passed; make check PASS; verify.py determinism PASS]
NEXT: [item 15 examples/notebook; item 7 performance; then the SECOND PASS]
DECISIONS NEEDED FROM USER: [freeze PREREG.md; confirm metric/threshold/parents;
KAN figure-only sequences; BP60 sequence discrepancy] (see FINAL SUMMARY above)
NEXT: [8 fuzz, 9 power study, 10 shuffle control, 12 data validator, 11 review,
14 docs; then 7 performance, 13 gated report, 15 examples, 16 quality, 17 final]
DECISION (W9): item 7 (performance/multiprocessing) DEFERRED after item 6 to
spend budget on the headline results the user asked for first (power study,
shuffle control) + robustness (fuzz, data validator). A CAP run is ~30 s serial,
which is acceptable; parallelization is a pure optimization. Will return if budget.
DECISIONS NEEDED FROM USER: [freeze PREREG.md blanks (date/sha/commit/freeze
sentence) before any real evaluate run; confirm primary_metric=pairwise_concordance,
success_ratio=2.0, primary_parents=CAP+BP60; provide KAN figure-only variant
sequences if the supporting analysis is wanted]

Start of this run: commit 919b38c, 65 tests passing. Now: 93 passing.

### item 1 — PREREG wiring (DONE)
- Expanded config.yaml to 31 wired keys (folding/candidates/disruption/selection/
  evaluation/baselines/decision_rules). Added keys: candidates.step_nt,
  selection.tie_break, evaluation.{secondary_metrics, primary_parents,
  rank_metric_excluded_parents, uncertain_label_sd_multiplier}, decision_rules.
  primary_threshold. Set primary_metric=pairwise_concordance (item F),
  baselines.length_only=true (item I), success_ratio_sensitivity=[1.5,3.0],
  min_length_sensitivity=[20,25].
- New src/aptrunc/pipeline.py centralizes every config read (generate/score/
  analyze/rank/boundary) so cli.py and evaluate.py share one seam; both refactored
  to use it.
- Implemented: uncertain-label flag (ratio +/- k*SD straddles threshold) +
  propagation; decide_verdict (Section J); pick_primary_threshold_result;
  select_rank_metric_parents; enabled_baselines; success_ratio / min_length
  sensitivity runners. choose_leading gained a binary clear_knee under a threshold.
- DRAFT PREREG.md written (table of all settings + rationale; date/sha/commit/
  freeze sentence left blank per H5).
- Tests: tests/test_config_wiring.py = 28 (1 agreement test PREREG<->config,
  1 key-count, 26 behavioral one-per-key). Count of wired keys: 31.
- Test updates (my own outdated-default assertions, NOT weakened): test_smoke
  primary_metric None->pairwise_concordance and baselines.length_only False->True,
  both changed by design in item 1 (sections F, I).
- Fixed 3 of my own flawed wiring-test INPUTS before commit (degenerate 2-parent
  bootstrap; salt None vs 1.0 which coincide at ViennaRNA default ~1.0 M; tie-break
  data where length_reduction and start agreed). Code was correct; inputs fixed.
- Note (auto-formatter): files are reformatted on write (line wrap, blank lines);
  harmless, all tests pass.

### item 2 — CLI for any aptamer (DONE)
- `aptrunc run` supports --parent, --parent-csv (id,kind,sequence), --sequence
  --kind, plus --min-length / --seed / --out / --quiet. Console entry point
  `aptrunc` added via [project.scripts]; `pip install -e .` exposes it (verified).
- Input validation with clear errors: illegal characters, mixed DNA/RNA (T under
  RNA or U under DNA), length < min_length+1, length > 300 nt, empty.
- Progress indicator to stderr (percentage), suppressed by --quiet.
- Bug fixed (caught by a test): --kind / per-row kind was used for validation but
  not propagated to folding (run_parent used cfg.folding.kind_default). Now each
  input sets cfg.folding.kind_default before run_parent, so RNA inputs fold with
  RNA params (manifest shows RNA_Turner2004).
- Test note (my own test input error, fixed): a mixed-alphabet test used the toy
  stem-loop, which has no T, so it was validly RNA; switched to a T-containing
  sequence. Code was correct.
- Ran the console command on the toy and CAP: both write candidates, frontier,
  shortlist.json and plots. Tests: tests/test_cli.py = 12.

### item 3 — Streamlit app (DONE)
- New src/aptrunc/viz.py returns matplotlib Figures (frontier, per-position,
  (a x b) disruption heatmap shared [0,1] scale, base-pair arc diagram, +
  fig_to_base64). Colorblind-safe, consistent ensemble/MFE colors, 12pt+ labels.
- plots.py refactored to delegate to viz (single figure implementation).
- pipeline.build_shortlist extracted and now shared by cli + report + app.
- src/aptrunc/report.py: self-contained HTML (images embedded base64, no network),
  hedged limitations footer (CONTEXT 8), parameters/versions block. Used by app
  download and (next) the `aptrunc report` CLI.
- app.py: paste sequence, pick DNA/RNA + min_length + method, shortlist table,
  frontier + heatmap + per-position + arc structure, CSV and HTML downloads,
  st.cache_data for folds, a visible predictions-only note. run_demo.sh launches
  headless streamlit.
- streamlit==1.51.0 installed and pinned in requirements.txt.
- Wording: avoided the banned bigram "confirmed binding"; used "does not
  demonstrate binding" in app and report.
- Tests: tests/test_app.py (AppTest headless): loads, runs toy, renders shortlist;
  invalid input shows a friendly st.error (no crash). 2 tests.

### item 4 — HTML report CLI (DONE)
- `aptrunc report --parent ID` (and --parent-csv / --sequence) writes one
  self-contained <out>/<pid>/report.html using report.build_html_report. No
  outcome labels used.
- Tests: report starts with <!doctype html>, embeds base64 images, has no
  http(s) network dependencies, passes the overclaim scan, and contains
  "predicted disruption". 2 tests.

### item 5 — figures (DONE)
- viz.py gained: frontier_pair, heatmap_pair (shared [0,1]), tracks (unpaired +
  entropy, primer shading), bpp_arc (probability-weighted), dotbracket_arcs,
  score_dist, tier_map, knee_summary (cross-parent), kan_uncertainty (shades the
  paper's 42-47 / 70-75 regions).
- figures.py: `generate_parent_figures` + `generate_all`; PNG 300 dpi + SVG +
  caption .md per figure; figures/index.html gallery. CLI `aptrunc figures
  --parent ID` and `--all`.
- Generated all five parents (CAP 7, BP60 7, KAN 8, toy DNA 7, toy RNA 7) + the
  cross-parent knee summary + gallery = 37 PNG + 37 SVG. figures/ is gitignored
  (regenerate with `aptrunc figures --all`); docs/FIGURES.md names the 4-6 best
  poster figures.
- figures_eval.py: rank-vs-ratio, concordance-with-bootstrap, threshold-sensitivity;
  gated behind is_prereg_frozen; tested only on synthetic (and the gate raises
  when unfrozen).
- Tests: tests/test_figures.py = 3 (toy figures exist + clean captions; eval
  synthetic; eval gate).

### item 17 — final check (DONE)
- Ran the README quickstart end-to-end in the venv: `pip install -e .` (exit 0),
  `aptrunc validate-data` (0), `run --parent CAP` (0, 11 files), `report --parent CAP`
  (0, report.html), `figures --parent CAP` (0, 7 PNGs), app test (2 passed).
- Deviation (W9): did NOT create a brand-new throwaway venv (budget + avoid
  destabilizing the working env); the clean-install path is pinned in
  pyproject.toml + requirements.txt. Verified in the existing venv instead.

### item 13 — gated final-eval report template (DONE)
- src/aptrunc/final_report.py: build_final_eval_report produces the Section-J
  verdict, per-parent primary metric, paired ensemble-minus-MFE aggregate with
  bootstrap CI + small-n warning, success-ratio sensitivity table, and the MFE
  bias disclosure. Refuses real labels unless is_prereg_frozen; synthetic=True for
  dev/test. docs/HOW_TO_RUN_FINAL_EVAL.md: exact commands + freeze checklist.
- Tests: synthetic report contains verdict/disclosure/small-n/sensitivity; gate
  raises on synthetic=False while PREREG unfrozen.

### item 16 — code quality (DONE)
- scripts/check.py (= `make check`): standalone overclaim scan across README +
  docs + src + app, then the full test suite; exits 0 only if both pass. Ran it:
  overclaim clean, 127 tests pass, exit 0.
- pyproject.toml dependencies pinned to the frozen versions (match requirements.txt).
- docs/ARCHITECTURE.md with a Mermaid module diagram + per-module notes + the
  gating boundaries. Public functions carry type hints and docstrings.

### item 14 — docs (DONE)
- README expanded: 60-second quickstart (verified: validate-data, run/report/
  figures CAP all exit 0), how-it-works, example figures, limitations (CONTEXT 8),
  hedged related work (8.7). docs/HOW_IT_WORKS.md (non-expert), docs/GLOSSARY.md
  (HS-level, all 12 terms), docs/JUDGE_QA.md (25 hedged Q&A incl. Rivas, MFE bias,
  small n, no-ML, secondary-only, null result, what is/not validated). LICENSE
  (MIT), CITATION.cff (Jain, Polavarapu). Overclaim scan passes on all docs.

### item 11 — adversarial review (DONE)
- docs/REVIEW.md: ranked findings with severity/location/fix status. No clear
  correctness bug found (key checks pass; traps 1/3/10.2 verified in code).
- Closed one real gap: the overclaim scan now covers README + docs/*.md + src +
  app.py (was README + src). Scan clean.
- Noted (not changed, with rationale): zscore-axis caveat, power-study/shuffle
  honesty (already documented), a few operational constants not in config, empty
  leftover aptamer.py, mild characterize_shuffles duplication.

### item 12 — data validator (DONE)
- src/aptrunc/validate_data.py + `aptrunc validate-data`: checks slice match,
  units, status set, DOI present, and ratio_vs_parent == Kd/Kd_parent for every
  verified terminal row; prints a table + the 3 documented caveats; exits 0/1.
  Reads only; data/ untouched. On current data: 137/137 pass, exit 0.
- Tests: real data passes; a corrupted temp COPY (one CAP slice broken) fails.

### item 10 — shuffle control + baselines on real parents, no labels (DONE)
- src/aptrunc/controls_extra.py: shuffle_control_compare (real vs N dinucleotide
  shuffles on a FIXED seeded candidate sample for tractability; same sample for
  real and shuffles), run_baselines (runs only config-enabled baselines),
  shuffle_figure, run_and_save, main.
- Ran 200 shuffles/parent (sample 50) on CAP and BP60. HONEST result: real knee
  prominence is NOT unusually high vs shuffles -- CAP 0.136 vs shuffle mean 0.184
  (33rd pct); BP60 0.0 vs 0.221 (8th pct). docs/SHUFFLE_CONTROL.md + docs/
  shuffle_{CAP,BP60}.png; per-parent JSON with seeds in results/shuffle/ (gitignored).
- Doc states plainly what the control can show (is the real landscape unusual vs
  same-composition sequences) and cannot (nothing about function; sample-based).
- Decision: candidate_sample=50 (not full 2210) so 200 shuffles are tractable;
  real and shuffles use the identical sample, so the comparison is fair. Logged.
- Tests: shuffle compare reproducible + percentile in [0,1]; run_baselines honors
  flags (default only length_only; enabling random adds it).

### item 9 — synthetic power study (DONE)
- src/aptrunc/powerstudy.py: pre-folds a pool of random parents once, then runs
  seeded experiments. Truth is drawn from the ensemble disruption score with a
  tunable strength beta; compares ensemble vs MFE pairwise concordance.
- Results (python -m aptrunc.powerstudy, seed 20261031): null win-rate ~0.50 at
  n=2/3/5 (the FALSE-win rate), medium 0.65/0.68/0.83, strong 0.85/0.89/0.89.
- docs/POWER_STUDY.md (written by the module, real numbers) states plainly what it
  CANNOT tell us: truth is simulated from the ensemble score, so this is power to
  detect a known advantage at small n, not evidence the ensemble is better on real
  aptamers. docs/power_study.png committed.
- Test: reproducible (same seed -> identical results), null reported near chance.

### item 8 — fuzz and edge tests (DONE)
- tests/test_fuzz.py = 10: random sequences run end-to-end; shortest candidate
  (length == min_length); one-end-only cuts; constant-disruption set (no
  divide-by-zero, no crash); tied points all on frontier; frontier < 3 points =
  no knee; lowercase input; ambiguous base N rejected; length extremes (too
  short / too long / 300 allowed); min_length+1 boundary gives exactly 2 candidates.
- No bugs found: the zero-range normalization, tie handling, and tiny-frontier
  paths built in items 1/M4 all hold under fuzzing.

### item 6 — reproducibility (DONE)
- scripts/verify.py: runs CAP and BP60 twice, confirms identical candidate +
  frontier CSV hashes (determinism), then runs the full suite; exits 0 only if
  all match. Ran it: all 8 hashes identical, tests PASS, exit 0.
- Makefile with `test`, `verify`, `check`, `figures` targets (absolute venv py).
- tests/test_determinism.py: toy run twice -> identical candidate/frontier CSVs.
- The label-free `run` pipeline has no RNG, so it is deterministic by construction;
  the only seeded randomness (bootstrap/shuffle/random baseline) is elsewhere.

---
(Older run summary below.)

## STATUS SUMMARY (prior run)

**DONE: M1, M2, M3, M4, M5, M7, M8.** (M6 skipped on purpose — it needs your
decisions.) Branch `kiro-build`, one commit per milestone, nothing pushed.

**THE THREE KEY CHECKS YOU ASKED ABOUT — ALL PASS:**
- Brute-force TVD cross-check: max diff < 1e-10 over 60 random cases. PASS.
- Point-mass identity (MFE one-hot core == independent direct code): diff 0.0
  over 60 cases, and also on the internal-deletion path. PASS.
- Stem-loop: tail trim (a=4,b=4) D_ensemble 0.206 vs stem cut (a=7) 0.412; MFE
  0.000 vs 0.500. Tail far below stem. PASS.

**Full test suite: 65 passed.** (venv python3, `python -m pytest`.)

**What is broken / not done:**
- Nothing is broken. No failing tests.
- M6 (pre-registration + reproducibility freeze) NOT done — it needs your
  decisions (success_ratio, primary metric, min_length, baselines, which parents).
- evaluate.py was NOT run on real CAP/BP60/KAN outcome labels (PREREG not frozen;
  gated by `is_prereg_frozen`). Built + tested on synthetic/toy only, as instructed.

**What I need from you:**
1. Freeze PREREG.md (fill the `____` blanks) so the real benchmark evaluation can
   be run. Until then the evaluator refuses real data by design.
2. Confirm the open decisions (CONTEXT 7.3/7.4/7.7): primary metric, success_ratio,
   whether to enable baselines/shuffle control.
3. Kanamycin m2/m4-m8 sequences are figure-only (excluded); provide them if you
   want the supporting-evidence analysis.
4. One data flag to confirm with the authors (not changed by me): BP60 Table-1
   vs Section-3.1 sequence discrepancy (noted in data/parents.csv).

**Decisions I made autonomously (reasoning in each milestone section):**
- Built under `samvar_isef/`, reused the workspace venv; results/ gitignored.
- positional entropy in bits; pair table parsed with a stack (not RNA.ptable).
- Pareto/knee computed on scaled-L / normalized-D (monotone, frontier unchanged).
- Fixed two of my own test errors BEFORE they ever passed (M1 count literals;
  M7 invalid toy candidate); never weakened a test to get green.

---

---

## M0 — Scaffold (done earlier, reconciled to CONTEXT v2)
- src/ layout, pyproject, nested `config.py` matching supplied `config.yaml`
  (seed 20261031), manifest helper, smoke tests. Supplied v2 bundle (data/,
  scripts/, PREREG.md, CONTEXT.md) copied in verbatim and verified:
  22/22 terminal verified variant sequences equal parent[start-1:end];
  ViennaRNA 2.7.2 smoke passed (DNA MFE differs from RNA; bpp symmetric, row
  sums < 1; salt attr present).
- pytest: 5 passed.

---

## M1 — generate.py (DONE, tests pass)
- `generate_terminal(n, min_length)` enumerates all (a,b), a,b>=0, (a,b)!=(0,0),
  length>=min_length, 1-nt steps; DataFrame [a,b,start,end,length,length_reduction].
- `to_zero_based(start,end)` is the single 1-based->0-based conversion (the one
  off-by-one boundary), with validation; `retained_indices` returns 0-based
  parent indices (contiguous for terminal; generalizes to any sorted array).
- `count_terminal_candidates` closed form verified against enumeration for
  n in {80,98,60,30}, min_length in {15,20,25}.
- Decision: internal-deletion generation (config `include_internal_deletions`,
  off by default, exploratory per 5.2) is NOT yet implemented as a generator.
  The scorer is being built generalized (accepts any retained_idx) so this is a
  generator-only gap; logged here, revisit if budget allows. Does not affect the
  primary terminal pipeline.
- Minor: two hardcoded expected counts in `test_known_counts` were my own
  arithmetic errors (2144->2210, 1080 corrected) fixed BEFORE the test first ran;
  the closed form + enumeration agreement is the real check.
- pytest: 20 passed (5 M0 + 15 M1).

---

## M2 — fold.py (DONE, tests pass)
- `fold(seq, kind, temperature, salt)` -> `FoldResult` with mfe_structure,
  mfe_energy, ensemble_energy, pair_table (0-based partner/-1), bpp (n x n
  symmetric, zero diag), p_unpaired (clipped >= 0), positional_entropy (bits).
- Global-param trap handled: parameter set loaded per call and recorded; DNA vs
  RNA verified to give different MFE for CAP. bpp symmetrized from the 1-indexed
  upper-triangular `fc.bpp()`; row sums <= 1 asserted. `exp_params_rescale`
  called before `pf()`. Cache keyed (kind, seq, temperature, salt).
- Decisions: (a) pair table parsed from dot-bracket with a stack rather than
  RNA.ptable, to avoid indexing-quirk surprises and to be unit-testable.
  (b) positional entropy in bits (log2); it is a diagnostic only, base is
  documented. (c) For RNA, T->U only for folding; reported seq keeps T.
- pytest: 29 passed (9 M2).

### M2 CHECKPOINT (requested): MFE + per-position P(unpaired)
```
### CAP parent  (DNA, n=80, params=DNA_Mathews2004)
MFE = -9.80 kcal/mol   ensemble = -12.54 kcal/mol   mean pos-entropy = 1.44 bits
seq : AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA
mfe : .....(((.((((((....)))))).)))........((((((((.((...)).))..(((........)))))))))..
per-position P(unpaired), 1-based:
  pos    1    2    3    4    5    6    7    8    9   10
  P(u) 0.96 0.76 0.63 0.79 0.81 0.19 0.22 0.17 0.91 0.23
  pos   11   12   13   14   15   16   17   18   19   20
  P(u) 0.24 0.19 0.15 0.12 0.17 0.95 0.92 0.95 0.92 0.13
  pos   21   22   23   24   25   26   27   28   29   30
  P(u) 0.11 0.08 0.16 0.22 0.20 0.97 0.25 0.16 0.14 0.88
  pos   31   32   33   34   35   36   37   38   39   40
  P(u) 0.63 0.61 0.70 0.71 0.78 0.81 0.86 0.28 0.25 0.17
  pos   41   42   43   44   45   46   47   48   49   50
  P(u) 0.21 0.30 0.36 0.55 0.38 0.66 0.26 0.32 0.93 0.84
  pos   51   52   53   54   55   56   57   58   59   60
  P(u) 0.75 0.31 0.22 0.73 0.30 0.33 0.47 0.52 0.41 0.17
  pos   61   62   63   64   65   66   67   68   69   70
  P(u) 0.12 0.63 0.94 0.90 0.88 0.72 0.62 0.68 0.72 0.22
  pos   71   72   73   74   75   76   77   78   79   80
  P(u) 0.19 0.36 0.07 0.04 0.04 0.20 0.32 0.34 0.93 0.96

### BP60 parent  (DNA, n=60, params=DNA_Mathews2004)
MFE = -9.50 kcal/mol   ensemble = -11.58 kcal/mol   mean pos-entropy = 1.07 bits
seq : CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACAGCTGTTATAGACGTCTCCAGC
mfe : .((((((((((..((....))....))))))))))....((((.............))))
per-position P(unpaired), 1-based:
  pos    1    2    3    4    5    6    7    8    9   10
  P(u) 0.88 0.06 0.04 0.04 0.04 0.08 0.26 0.38 0.46 0.49
  pos   11   12   13   14   15   16   17   18   19   20
  P(u) 0.54 0.90 0.74 0.57 0.61 0.76 0.81 0.57 0.56 0.18
  pos   21   22   23   24   25   26   27   28   29   30
  P(u) 0.23 0.93 0.84 0.97 0.47 0.26 0.05 0.04 0.25 0.13
  pos   31   32   33   34   35   36   37   38   39   40
  P(u) 0.02 0.02 0.04 0.12 0.14 0.93 0.93 0.94 0.98 0.15
  pos   41   42   43   44   45   46   47   48   49   50
  P(u) 0.13 0.13 0.11 0.85 0.97 0.93 0.96 0.93 0.76 0.74
  pos   51   52   53   54   55   56   57   58   59   60
  P(u) 0.89 0.88 0.92 0.97 0.79 0.83 0.23 0.19 0.17 0.18

### toy stem-loop (stemloop_A_tails)  (DNA, n=21)
MFE = -4.80 kcal/mol   ensemble = -5.02 kcal/mol   mean pos-entropy = 0.56 bits
seq : AAAAGGGGGAAACCCCCAAAA
mfe : ....(((((...)))))....
per-position P(unpaired), 1-based:
  pos    1    2    3    4    5    6    7    8    9   10
  P(u) 1.00 1.00 1.00 1.00 0.12 0.01 0.00 0.01 0.19 1.00
  pos   11   12   13   14   15   16   17   18   19   20
  P(u) 1.00 1.00 0.14 0.01 0.00 0.01 0.16 1.00 1.00 1.00
  pos   21
  P(u) 1.00
```
Sanity read: toy A-tails are P(unpaired)=1.00 and the stem ~0.00 (as expected
for the M3 stem-loop test). BP60 positions 2-6 are strongly paired, consistent
with the paper's claim that removing the 5' C (BP34) is destabilizing.

---

## M3 — score.py (DONE, all key checks pass)

**KEY CHECKS (author flagged as most important) — ALL PASS:**
- Brute-force TVD cross-check: independent dict-based TVD vs vectorized
  `_tvd_core`, max diff < 1e-10 over 60 random (seq,a,b) cases. PASS.
- Point-mass identity: `score_mfe` (one-hot through the SAME core) equals the
  independent fraction-differs `score_mfe_direct`, diff 0.0 over 60 cases. PASS.
- Stem-loop: toy A-tail trim (a=4,b=4) D_ensemble=0.206 vs stem-cut (a=7)
  D_ensemble=0.412; MFE 0.000 vs 0.500. Tail far below stem. PASS.

Details:
- `_tvd_core(parent_bpp, cand_bpp, retained_idx)` is the single vectorized TVD
  path used by BOTH ensemble (partition-function bpp) and MFE (one-hot of the
  MFE structure). DELETED category = parent mass pairing to removed positions;
  candidate DELETED always 0. Both distributions proper so D in [0,1].
- Generalized `retained_idx` interface from the start (contiguous = terminal;
  any sorted array handles internal deletions / substitutions later).
- Also passing: D(parent vs itself)=0 exactly; 0<=D<=1 and 0<=TVD_i<=1 over
  ~320 candidates; MFE D exactly k/n_retained; explicit index-mapping test.
- Secondary diagnostics implemented but NOT in primary score: boundary
  disruption, mean positional-entropy change.
- pytest: 36 passed.

Gate satisfied: proceeding to M4.

---

## M4 — select.py + plots.py + cli.py (DONE, tests pass; end-to-end run OK)
- Selection math (pure, tested on hand-built sets): axis normalization with
  zero-range handling; Pareto `pareto_mask` (verified vs naive O(n^2); keeps
  duplicates); non-dominated tiers (partition verified); max chord-distance knee
  with prominence always reported; `choose_leading` = knee if present else
  `fallback_compromise` (closest to utopia, explicitly NOT a knee);
  `null_prominence_distribution` implemented (not used to tune).
- CLI: `python -m aptrunc.cli run --parent CAP|BP60` (or --seq/--name). Writes
  per method: candidates.csv, frontier.csv, shortlist_<method>.json (leading
  flagged + prominence + parameters), frontier_<method>.png, per_position_<method>.png,
  and a run manifest.json (versions, config hash, seed, param set).
- End-to-end runs (allowed; no outcome labels):
  - CAP (n=80, 2210 candidates, ~29s): ensemble leading 10-26, KNEE prominence
    0.198, 14 frontier pts. MFE leading 9-25, NO knee (fallback), 4 frontier pts.
  - BP60 (n=60, 1080 candidates): ensemble leading 39-60, KNEE prominence 0.203,
    6 frontier pts. MFE leading 11-25, NO knee (fallback), 3 frontier pts.
  Observation (descriptive only, not a result): ensemble frontiers are richer and
  show a knee where MFE does not, on both parents. NOT evaluated against outcomes.
- Plots use "predicted disruption" wording; fallback is labeled "NOT a detected knee".
- results/ is gitignored (regenerated by the pipeline), so it is not committed.
- pytest: 46 passed.

---

## M5 — evaluate.py (DONE, tests pass; NOT run on real variants)
- Built the evaluator but did NOT run it on real CAP/BP60/KAN outcome labels:
  PREREG.md is not frozen. A guard `is_prereg_frozen()` detects the template
  `____` placeholders and the CLI evaluate path refuses real runs until frozen.
- Loader `load_benchmark` tested against the REAL CSVs for VALIDATION ONLY
  (no outcomes, no ranking): every kept verified terminal variant satisfies
  sequence == parent[start-1:end] (raises loudly otherwise), status filtering
  keeps CAP 10 / BP60 11 / KAN 1 = 22 and excludes the 6 KAN figure-only rows.
- Metric functions tested on SYNTHETIC arrays with known answers: outcome_label
  (ratio = Kd_var/Kd_parent, lower = better; censored NB -> failure), reciprocal
  rank, rank-of-first-success, top-1, pairwise concordance (ties=0.5, nan if no
  pair), balanced accuracy (predict functional if D_norm <= leading D_norm),
  precision/recall, Spearman(D_raw, log ratio), paired aggregate with bootstrap
  CI + small-n warning (n<5).
- `evaluate_parent` plumbing tested on a SYNTHETIC random 30-nt parent with
  made-up ratios: returns both methods, ranks are a permutation of 1..k,
  reciprocal rank in [0,1]. No real sequences or Kd values invented.
- Grouped leave-one-aptamer-out is structural: evaluate_parent sees only one
  parent + config, so it cannot leak across parents.
- pytest: 55 passed.

---

## M7 — baselines.py + controls.py (DONE, extras, OFF by default)
- Baselines (alternative rankings, config flags off): length_only, primer_first
  (uses parents.csv primer boundaries; CAP 20/61), trim_unpaired_termini (prefers
  cuts that remove parent-MFE-unpaired termini), random (seeded). Deterministic
  tie-break (length_reduction desc, start asc) per trap 9.
- Shuffle control (controls.py): mononucleotide shuffle (preserves composition)
  and dinucleotide shuffle (Altschul-Erikson Eulerian walk, preserves
  dinucleotide counts, keeps first base). `characterize_shuffles` reports the D
  distribution / frontier size / knee prominence over shuffles. Shuffled parents
  have no outcomes -> characterizes generic foldability only.
- Test fix (my error, documented): `test_trim_unpaired_termini` originally asked
  for candidate a=7,b=0 on the 21-nt toy, but that length (14) is below
  min_length 15 so the candidate does not exist (empty-row IndexError). Changed
  to a=6,b=0 (length 15, the deepest valid 5' cut, still into the stem). The
  trim-scoring code was not changed; only the invalid test input was corrected.
- pytest: 63 passed.

---

## M8 — adversarial review (findings; fixed only clear issues)
Reviewed against CONTEXT Sections 5, 8, 10. Overall: no correctness bug found in
the core math; the three key checks pass. Findings ranked by severity:

1. [FIXED] Overclaim guard (trap 14) was missing. Added `tests/test_overclaim.py`
   scanning README + src for banned wording. One self-referential hit in
   `__init__.py` (it quoted the banned phrases to state the rule) was rephrased so
   the guard scans cleanly. No banned wording remains in README/src output strings.
2. [FIXED/COVERED] Generalized scorer path (non-contiguous retained_idx, i.e.
   internal deletions) had no direct test. Added one; the point-mass identity
   holds there too, confirming deleted-partner handling is correct off the
   terminal path.
3. [MINOR, noted not changed] `select.normalize_axes` zscore option yields axes
   outside [0,1], so the "both axes in [0,1]" premise for chord geometry holds
   strictly only for the default `minmax`. zscore remains a config alternative;
   knee is still computable but prominence is on a different scale. Default is
   safe.
4. [MINOR, noted] `controls.characterize_shuffles` hardcodes default n_shuffles=20
   and takes method as an argument; the supplied config only has
   `baselines.shuffle_control` as a bool (no n_shuffles/method keys). If the
   authors want these config-driven, add keys to config.yaml. Not a correctness
   issue; the control is off by default.
5. [MINOR, noted] `bootstrap_ci` confidence (0.95) and plot DPI/figure sizes are
   hardcoded cosmetics; left as-is.
6. [BY DESIGN] Real-benchmark evaluation is gated by `is_prereg_frozen`; no CLI
   path runs evaluate on real outcome labels while PREREG has `____` placeholders.
7. [VERIFIED] ViennaRNA global-parameter trap (10.2): params are set per fold
   call and recorded; DNA vs RNA MFE-differ test passes, so no cross-contamination.
8. [VERIFIED] Data integrity: loader raises on any slice mismatch; 22/22 terminal
   verified rows pass. m8 uses ratio 4.63 vs parent (the v2 correction), not 22x.

- pytest: 65 passed.

---
