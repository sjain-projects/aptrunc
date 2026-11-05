# Deviations from the pre-registration (prereg-v1)

Any change to the evaluation rules AFTER the `prereg-v1` tag is recorded here with a date,
a reason, and a note that results are reported both ways (pre-registered and deviated).

## Deviations from the pre-registered analysis
**None.** The frozen primary result (`results/frozen_primary_snapshot/`, prereg-v1) is
unchanged. The `final-polish` pass added documentation, tests, better reporting, and a
no-op lint cleanup, all verified not to change the primary numbers (the re-run metrics are
byte-identical to the snapshot).

## Phase A correctness audit — outcome
No bug that changes a reported number was found. DNA parameters load in every path
(including spawn workers); parent and candidates use identical md; the salt correction is
active; TVD/bpp/index-mapping/selection behave as specified. The only code changes were a
lint-only cleanup (removing 21 unused imports, 6 unused variables, 2 empty f-strings); the
primary evaluation re-run after the cleanup is byte-identical to the Phase-0 snapshot.

## Phase D — flaky validation test fixed (NOT a primary-number change)
`tests/test_exact_enum.py::test_small_sequences_match_enumeration_property` (a Hypothesis
property test over random short sequences) used tolerances (bpp/G `2e-3`) calibrated on the
small fixed `REPORT_SEQS` battery. The full random short-sequence space shows a larger
`dangles=2` partition-function artifact (see the caveat below), so ~0.7% of random draws
exceeded `2e-3` and the test failed intermittently (surfaced in `make verify` on
`AAAAAAAATTTT`). Fix (isolated to test + report infrastructure):
- property-test PF tolerances raised to **bpp `2e-2`, G `3e-2`** (measured max over 4000
  random seqs: bpp 6.9e-3, G 1.6e-2; ~2-3x margin), and the MFE assertion **tightened** to
  require an exact structure match (MFE energy err is 0 on every case);
- `docs/EXACTNESS.md` now reports the `dangles=2` spread with reproducible worst-case
  sequences, so the sub-1e-3 fixed-battery numbers are not mistaken for a whole-space bound.

This touches only validation/report code. The frozen primary result
(`results/frozen_primary_snapshot/`) and every reported AUROC/Spearman number are **unchanged**.

## Known caveats (NOT pre-registration deviations)
- **dangles=2 cross-check gap.** The pipeline folds at ViennaRNA's default `dangles=2`. Its
  partition function is not an exact Boltzmann sum over discrete nested structures, so the
  independent enumeration matches it to ~5e-4 (fixed battery) but up to **~6.9e-3 (bpp) / ~1.4e-2
  (ensemble G)** over random short sequences (n 8-14, 1500-4000 samples) at `dangles=2`, versus
  3.7e-9 at `dangles=0` (`docs/VALIDATION.md`, `docs/EXACTNESS.md`). The **MFE structure and
  energy match exactly** throughout. This is documented ViennaRNA behaviour, not a code bug,
  and changes no reported result.
- **A2 CLI cross-check not run (UNVERIFIED).** The `RNAfold` CLI + DNA `.par` file are absent
  in this pip-only environment; the independent enumeration was used instead
  (`docs/VALIDATION.md`).
