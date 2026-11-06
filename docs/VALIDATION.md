# Validation (Phase A)

> Independent correctness checks of the ViennaRNA usage and the core model. Retrospective,
> computational-only. Tests: `tests/test_audit_phaseA.py`, `tests/test_exact_enum.py`.

## A1 — DNA parameters are active in every fold path
`fold._load_params(kind)` runs (and asserts success) before each `RNA.fold_compound`, in the
parent fold, every candidate fold, the baselines, the shuffle null, and the multiprocessing
workers (`pipeline._fold_one`; the pool uses the `spawn` context, so each worker re-imports
and re-loads params). `fold.assert_dna_params_loaded()` asserts `params_load_DNA_Mathews2004`
is present and returns success. Loud check: DNA vs RNA folds of the same sequence give
different ensemble free energy (toy: DNA -5.50 vs RNA -15.76 kcal/mol at 25 C); if DNA params
were not active these would coincide (`test_dna_vs_rna_energies_differ`).

## A2 — Cross-check against the ViennaRNA command-line tool: NOT RUN (UNVERIFIED), with an
independent substitute
The installed ViennaRNA is the **Python binding only** (pip wheel); the `RNAfold` CLI binary
and the `dna_mathews2004.par` parameter file are **not present** in this environment, so the
requested `RNAfold -p -P <dna.par>` cross-check **could not be run here (UNVERIFIED)**.

Substitute cross-check actually performed: the Python binding is cross-checked against an
**independent exhaustive enumerator** (`src/aptrunc/exact_enum.py`) that shares no code with
ViennaRNA's McCaskill/Zuker algorithms. Results (`docs/EXACTNESS.md`):
- At `dangles=0`, the enumerated partition function and base-pair probabilities match the
  binding to **3.7e-9** (machine precision).
- At the pipeline's default `dangles=2`, they match to ~5e-4 on the fixed battery but up to
  ~6.9e-3 (bpp) / ~1.4e-2 (ensemble G) over random short sequences (n 8-14, 1500-4000 samples;
  `docs/EXACTNESS.md`). The **MFE structure and energy match exactly** in every case. This gap
  is a **known ViennaRNA property** — the `dangles=2` partition function is not an exact
  Boltzmann sum over the discrete nested-structure set — and is NOT a bug in this repo's code
  (score.py / fold.py / exact_enum.py are unchanged). It is logged as a caveat in
  `docs/DEVIATIONS.md`, reflected in the property test's tolerances (bpp 2e-2, G 3e-2; MFE
  exact), and shown with reproducible worst cases in `docs/EXACTNESS.md`.

To complete the exact A2 CLI cross-check, a reviewer can install the ViennaRNA CLI and run,
for each sequence, `RNAfold -p -d2 --noLP=0 -T 25 -P dna_mathews2004.par` and compare the MFE
structure, ensemble free energy, and pair probabilities to the binding (tolerance 1e-6).

## A3 — Model-details (md) consistency
All folds go through the single `fold()` seam, so the parent and every candidate use
IDENTICAL md settings. The exact values (ViennaRNA 2.7.2 defaults except where set):
`dangles = 2`, `noLP = 0`, `max_bp_span = -1` (unbounded), `temperature` = the run value
(25 C primary; 37 C sensitivity), `salt` = the run value (buffer-matched monovalent, or the
ViennaRNA default 1.021 M when unset). Checked by `test_md_defaults_are_the_documented_values`
and by construction (one seam).

## A4 — Salt / buffer handling
`fold()` sets `md.salt` when a value is given; empirically the salt correction is ACTIVE
(changing it changes the DNA ensemble free energy) and is not clamped at the buffer-matched
values (0.05, 0.105, 0.125 M give distinct, finite energies, different from the 1.021 M
default). Checked by `test_salt_changes_dna_energy_and_is_not_clamped_at_buffer_values`.

Limitations, stated plainly:
- The correction models **monovalent cations only**. The source assay buffers contain
  **2 mM MgCl2 and 1 mM CaCl2** (divalent), which ViennaRNA does **not** model. Our
  buffer-matched values use only the monovalent (Na+ + K+) content (CAP 0.105 M, BP60
  0.125 M, KAN 0.05 M). Divalent effects on folding are therefore unmodeled — a real
  limitation for these Mg2+/Ca2+-containing buffers.
- The **exact documented valid range** of ViennaRNA 2.7.2's salt correction could not be
  retrieved from the installed bindings (no bundled docs) and is marked **UNVERIFIED**;
  empirically the 0.05-0.125 M values are in the operative (non-clamped) region, at the low
  end of physiological salt. A reviewer should confirm the valid range in the ViennaRNA 2.7.2
  documentation.
- The primary analysis and all sensitivity cells are reported BOTH at buffer-matched salt and
  at the ViennaRNA default salt (`docs/SENSITIVITY.md`), so no conclusion rests on the salt
  model alone.
