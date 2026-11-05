# Devlog

> Dated, commit-linked log of the ISEF retrospective-study build. Compiled 2026-11-01 at the
> end of the run; the per-phase entries are RECONSTRUCTED from the phase commits (hashes
> below), not written live per action. Nothing is backdated: all entries carry the actual
> run date. Retrospective, computational-only project; zero experimental results from us.

## 2026-11-01

- **Phase 0 — audit** (`97e60ae`). Read-only inventory (`docs/AUDIT.md`). Found the scoring
  core (TVD disruption, Pareto + max-chord knee, baselines, dinucleotide shuffle, exact
  enumeration) already matches the method spec, and the labeled CAP/BP60/KAN benchmark
  already present. Quarantined the learned/synthetic-label modules (affinity-fold, ml-design,
  bayes, power-projection) behind `APTRUNC_ALLOW_EXPLORATORY=1` (default OFF); deleted
  nothing. Recorded that the prior AlphaFold/confidence-head idea is out of scope.

- **Phase 1 — G4 fix** (`588ba5d`). Replaced the `G{2,}` heuristic (which false-positived on
  CAP) with the canonical four-G3+-tract motif plus a windowed G4Hunter score (Bedrat 2016);
  soft flags, never auto-exclude. Labels now match the spec (thrombin -> possible, CAP ->
  none, synthetic GGG... -> canonical, AChE -> none). Added `fold.assert_dna_params_loaded()`.
  Recorded the kanamycin CD exclusion as separate experimental evidence. Corrected the
  downstream tests/docs that had encoded the old false positive.

- **Phase 2 — toy tests** (`abe3881`). Consolidated invariant suite on made-up fixed-seed toy
  sequences: TVD in [0,1]; identity D=0; MFE per-position 0/1; partner distributions sum to
  1; index preservation; DNA params; straight-line frontier -> no unique knee; L-shaped ->
  knee at the corner; Pareto dominance.

- **Phase 3 — data** (`bb2a71c`). Added the 16 AChE supplement variants (verified exact
  substrings); unblocked AChE. Confirmed CAP against the PUBLISHED Biosensors article (Table
  1 positions; 86.93% -> 0.092 uM for the 30-base 3' truncation; Mfold design) and KAN against
  the published IJMS article (parent 475+/-44 nM BB; m1 = nt 37-80, 44 nt, 96+/-8.7 nM; CD
  excludes G4). Recorded the AChE text(~1000x)-vs-supplement(~395x) discrepancy and the 7
  binding-embedded 5' primer nt. Excluded VEa5 (no verified open text). `docs/DATA_NOTES.md`.

- **Phase 4 — pre-registration** (`1ba159c`, tag `prereg-v1`). Fixed the evaluation rules in
  `docs/PREREGISTRATION.md` + `config/prereg.yaml` BEFORE any real-data evaluation: 25 C /
  buffer salt; min length 15 (+20/30); functional ratio <= 2.0 (+1.5/3.0); primary per-parent
  AUROC + Spearman; length-adjusted partial correlation / residual AUROC vs length-only;
  ensemble-minus-MFE paired diff + parent bootstrap CI + exact sign test; five fixed
  baselines; dinucleotide shuffle null (500). Defaults marked PROPOSED - pending Lalith /
  Dr. Conn. Tagged `prereg-v1`.

- **Phase 5 — run** (`25893ae`). Ran the pre-registered evaluation once (`retro_eval.py`).
  Headline: ensemble AUROC > MFE on all three both-class parents (ACHE +0.10, CAP +0.167,
  BP60 +0.188; mean +0.15); sign-test p = 0.25 (n=3 floor; not significant). Length-adjusted
  mixed (CAP yes, BP60 no). trim-unpaired baseline rivals the ensemble (AChE 0.90). No
  published functional truncation on the frontier/top-3. Shuffle-null percentiles ~50.
  `docs/RESULTS_PHASE5.md` + 5 plots; raw artifacts in `results/retro/` (gitignored) with
  commit hash + package versions in `manifest.json`.

- **Phase 6 — sensitivity** (`d7ab5d5`). Swept the prereg grid (36 cells). Key honesty
  finding: the ensemble>MFE result is FRAGILE to folding temperature — it wins all three
  parents only at 25 C; at 37 C the advantage is mostly gone. Stated the Rivas shuffle-null
  concern and the Mfold MFE-selection bias. `docs/SENSITIVITY.md`.

- **Phase 7 — reproducibility + final report** (this commit, tag `final-v1`). `run_all.sh`
  reproduces everything from a clean clone; versions pinned (`requirements-lock.txt`;
  ViennaRNA 2.7.2, numpy 2.3.5, scipy 1.18.1, pandas 2.3.3, Python 3.13.3); fixed seeds
  recorded in `config/prereg.yaml`. `docs/FINAL_REPORT.md` written. No deviations from the
  pre-registration (`docs/DEVIATIONS.md`).
