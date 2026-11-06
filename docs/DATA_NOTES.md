# Phase 3 — data notes (verified only)

> Retrospective, computational-only project. ALL affinity data are from published papers;
> there are ZERO experimental results from us. Every terminal variant sequence was verified
> programmatically to equal `parent[start-1:end]`, and every fold-change was recomputed as
> `Kd(variant) / Kd(parent)` in the SAME assay (never across studies). The verification is a
> test (`tests/test_data_phase3.py`) and is re-run by `run_all.sh`.

n = **4 independent parents** (AChE, chloramphenicol/CAP, kanamycin/KAN, bisphenol-A/BP60).
This is a small, retrospective benchmark; state that plainly everywhere.

## Verification result
All 38 terminal variants kept by the loader pass: `sequence == parent[start-1:end]`, correct
length, and `ratio_vs_parent == Kd/Kd_parent` (within 1e-2). 6 KAN figure-only variants are
excluded by status (supporting-only). No verification failures.

| parent | assay | parent Kd | terminal variants | functional (ratio<=2) | nonfunctional | censored (no binding) |
|---|---|---|---|---|---|---|
| AChE | ELONA | 174 +/- 27 pM | 16 | 10 | 6 | 3 (ND) |
| CAP | BLI | 0.704 uM | 10 | 7 | 3 | 0 |
| BP60 | ITC | 15.8 +/- 2.0 uM | 11 | 8 | 3 | 1 (BP25 NB) |
| KAN | ITC | 475 +/- 44 nM | 1 | 1 | 0 | 0 |

AChE, CAP and BP60 carry both classes (AUROC-capable). KAN has a single terminal variant
(m1); it contributes Spearman context only, not AUROC (see PREREGISTRATION).

## Parent A — AChE R15C19 (DOI 10.1039/C4RA08243E; ELONA; parent Kd 174 +/- 27 pM)
- 16 terminal variants added from the supplement (`c4ra08243e1.pdf`), each an exact contiguous
  substring. Previously BLOCKED; now `verified`.
- **Discrepancy (recorded, not resolved):** the main text states the 5'-13-nt deletion is
  ~1000x worse; the supplement gives ~395x. We USE the supplement value: variant 14-77 (the
  5'-13-nt deletion) has Kd 68800 pM -> ratio 68800/174 = **395x** (nonfunctional). The text
  ~1000x figure is noted here and not used.
- Not-detected binding (ND): variants 19-77, 18-77, 16-77 -> censored, labeled nonfunctional.
- **Limitation (for FINAL_REPORT):** the 7 nt at the 5' end are primer-derived and are
  required for binding (binding-embedded primer); `primer_5p_end=7` in parents.csv. The
  5'-truncations that lose binding are consistent with removing these required nucleotides.

## Parent B — Chloramphenicol / CAP (DOI 10.3390/bios13060660; BLI; parent Kd 0.704 uM)
- **Confirmed against the PUBLISHED Biosensors (2023) article** (PMC10296281), not only the
  preprint: Table 1 confirms the parent (80 nt) and the truncation positions used here
  (6-80, 1-75, 6-75, 21-80, 1-60, 21-60, 31-80, 1-50, 31-50, 41-80); the paper reports
  "eleven sequences" = 10 variants + the original; the headline result "Kd lowered 86.93% by
  truncating 30 bases from the 3' end" equals 0.704 x (1 - 0.8693) = **0.092 uM**, matching
  variant 1-50 in our data; the BLI buffer matches parents.csv. The 10 per-variant Kd values
  match the preprint and the directive list; no mismatch found.
- **Selection-bias disclosure:** the authors designed the truncations with **Mfold** (stated
  in Methods). A single-MFE-structure design tool favors the MFE baseline; this is disclosed
  and revisited in Phase 6 / FINAL_REPORT.

## Parent C — Kanamycin / KAN s12_13_82 (DOI 10.3390/ijms262211234; ITC; parent Kd 475 +/- 44 nM)
- **Confirmed against the PUBLISHED open-access IJMS (2025) article** (PMC12653048): Table 2
  gives the parent s12_13_82 Kd as 475 +/- 44 nM in the BB buffer (0.68 +/- 0.08 uM in SB2;
  the abstract rounds to 470 +/- 40 nM); Table 3 gives **m1 = nt 37-80, 44 nt, 96 +/- 8.7 nM**
  -- the only PURE terminal truncation.
- m2, m4, m5, m6, m7, m8 add GC base pairs and/or make substitutions (not contiguous
  substrings of the parent); they are kept as **supporting-only** (`variant_type =
  non_terminal_unmapped`, `status = sequence_in_figure_only`) and excluded from the
  terminal-truncation analysis. Their sequences are shown only in figures.
- **G4:** the paper's CD spectroscopy is consistent with a stem-loop and the authors note
  NUPACK cannot predict G4; our sequence heuristic also reports "no G4 motif". These are two
  independent lines of evidence (recorded in parents.csv g4_status).

## Parent D — BP60 bisphenol-A aptamer (DOI 10.3390/bios12110913; ITC; parent Kd 15.8 +/- 2.0 uM)
- 11 terminal variants (BP55..BP25), all contiguous substrings.
- **BP34 contiguity check (directive):** BP34 = positions 2-35 (34 nt) = BP35 (1-35) minus the
  5' C. It IS a contiguous terminal truncation, so it is used; Kd 307 +/- 249 uM (ratio 19.4,
  nonfunctional) carries a very large SD (recorded in notes).
- BP25 (positions 5-29) = no binding in ITC -> censored, nonfunctional.
- Truncations designed with Mfold (disclosed; same MFE-selection-bias caveat as CAP).

## Parent E — VEa5 (VEGF165, SPR): EXCLUDED
- Left out. Per the directive, VEa5 is included ONLY if its sequences can be extracted as text
  from an open source; we did not verify an open full-text source for the VEa5 truncation
  sequences and will not guess them from figures. n = 4 already meets the stated 3-5 parents.

## Exclusions summary
- KAN m2, m4, m5, m6, m7, m8: non-terminal (added/substituted bases) -> supporting-only.
- VEa5: not verified as open text -> excluded.
- No row failed sequence/boundary verification.
