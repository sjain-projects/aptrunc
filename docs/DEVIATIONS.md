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

## Known caveats (NOT pre-registration deviations)
- **dangles=2 cross-check gap.** The pipeline folds at ViennaRNA's default `dangles=2`. Its
  partition function is not an exact Boltzmann sum over discrete nested structures, so the
  independent enumeration matches the binding to ~5e-4 (fixed battery) / up to ~5e-3 (random
  short sequences) at `dangles=2`, versus 3.7e-9 at `dangles=0` (`docs/VALIDATION.md`). This
  is a documented ViennaRNA behaviour, not a code bug, and does not change any reported
  result.
- **A2 CLI cross-check not run (UNVERIFIED).** The `RNAfold` CLI + DNA `.par` file are absent
  in this pip-only environment; the independent enumeration was used instead
  (`docs/VALIDATION.md`).
