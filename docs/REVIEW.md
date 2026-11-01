# Adversarial review (item 11)

Hostile read against CONTEXT.md Sections 5, 8, 10 and Appendix B. Each finding has
severity, location, and fix status. Clear bugs are fixed; judgment calls and
documented limitations are left with a rationale (W6: no scope creep).

## Correctness / off-by-one (CONTEXT 5, 10)
- **[none critical]** The three key checks pass (brute-force TVD cross-check,
  point-mass identity incl. the internal-deletion path, stem-loop a=4,b=4 << a=7).
  Traps verified in code: bpp symmetrized + zero-diagonal and row sums <= 1
  (`fold.py` 118-121); `exp_params_rescale` before `pf()` (`fold.py` 115); the
  single 1-based<->0-based conversion is isolated and tested (`generate.to_zero_based`).
- **[LOW] Global ViennaRNA params** (`fold.py`): parameters are set per call and
  recorded; the fold cache is keyed by `kind`, so DNA/RNA never contaminate each
  other. No bug; interleaving kinds just re-toggles global state (perf only).

## Overclaims (CONTEXT 8 / trap 14)
- **[fixed/closed]** Overclaim scan now covers README, `docs/*.md`, all `src/`
  modules, and `app.py` (previously README + src only). Scan is clean.
- Report and app use "predicted disruption" and "does not demonstrate binding";
  README uses the hedged "no identified method" novelty wording (8.7). Report
  limitations include the MFE-selection-bias disclosure (8.2) and the Rivas point (8.1).

## Hardcoded numbers that could move to config (CONTEXT 4)
- **[LOW, not changed]** `cli.MAX_LEN = 300`, `bootstrap_ci(ci=0.95)`, plot DPI /
  figure sizes, and the shuffle/power-study sample sizes are operational knobs,
  not scientific parameters frozen in PREREG. Left as defaults; easy to lift later.
- All scientific parameters are already in `config.yaml` and wired (item 1).

## Methodological honesty (CONTEXT 8)
- **[documented]** `selection.normalization: zscore` yields axes outside [0,1], so
  the "both axes in [0,1]" premise of the chord-distance knee holds strictly only
  for the default `minmax`. zscore remains an alternative; default is safe.
- **[documented]** Power study simulates truth FROM the ensemble score (power to
  detect a known advantage, not evidence of one); shuffle control uses a candidate
  SAMPLE and has no outcomes. Both docs state this plainly.
- **[by design]** Real-label evaluation is gated on a frozen PREREG
  (`is_prereg_frozen`); figures_eval and the final report refuse real data while
  unfrozen (tested).

## Missing tests (addressed)
- Added fuzz/edge tests (item 8), determinism (item 6), wiring (item 1), app
  (item 3), report (item 4), figures (item 5), power study (item 9), shuffle +
  baselines (item 10), data validator (item 12). viz figure builders are covered
  indirectly via figures/report/app tests.

## Minor notes (not fixed)
- `samvar_isef/aptamer.py` is an empty leftover from the first scaffold; harmless.
  Not deleted (it predates this build; left to the authors).
- `controls.characterize_shuffles` (M7) overlaps with
  `controls_extra.shuffle_control_compare` (item 10); both work, mild duplication.

RESULT: no clear correctness bug found; one gap closed (overclaim scan breadth).
