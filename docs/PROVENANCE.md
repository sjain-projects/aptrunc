# Data provenance and tiering (Phase C)

> Retrospective, computational-only; all affinity data are from published papers. Every row
> of `data/variants.csv` and `data/parents.csv` now carries a `source` (DOI + table/section)
> and a `tier`. `terminal_contiguous` was recomputed programmatically and matches the stored
> value for all rows (no mismatch).

## Tiering scheme
- **Tier 1** = the variant's functional/nonfunctional LABEL is confirmed by the published
  main text, OR comes from a peer-reviewed published TABLE.
- **Tier 2** = value/label comes only from a figure or a supplement IMAGE (not independently
  verifiable here), or is a user-supplied value not traceable to the published text.

| parent | terminal variants | Tier 1 | Tier 2 | source |
|---|---|---|---|---|
| AChE | 16 | 12 | 4 | published_text 10.1039/C4RA08243E (labels) + supplement image (values) |
| CAP | 10 | 10 | 0 | published_table 10.3390/bios13060660 (Table 1 seqs + Table 2 Kd) |
| BP60 | 11 | 11 | 0 | published_table 10.3390/bios12110913 |
| KAN | 1 terminal (+6 figure-only) | 1 | 6 | published_table 10.3390/ijms262211234 Table 3 (m1); figure-only = Tier 2 |

## C2 — AChE provenance (the flagged 395x) — RESOLVED, not a STOP
The AChE rows were added (prior session) from values the user supplied and attributed to the
RSC Adv 2014 supplement (DOI 10.1039/C4RA08243E). Provenance IS determinable, so this is not
a STOP; it is tiered:
- **Tier 1 (text-confirmed labels):** 3' removal of 18 nt (1-59) ~81 pM; 3' 27 nt no loss
  (1-50); a further ~3 nt ~30x (1-48); ~35 nt ~80x (1-42); 5' 9/11 nt no loss (10-77, 12-77);
  5' 13 nt large loss (14-77); 5' 15+ nt complete loss (16/18/19-77 = ND); minimal
  11(5')+27(3') = 39 nt construct 14 pM (12-50). These LABELS match the main text.
- **Tier 2 (supplement image, user-supplied, value UNVERIFIED vs primary):** four extra
  both-end neighbour variants (13-50, 13-49, 12-49, 10-50).
- **Recorded conflict:** the main text calls the 5'-13-nt deletion "three orders of
  magnitude" (~1000x); the repo value for 14-77 is ~395x. Both make it nonfunctional, so the
  LABEL is unaffected, but the magnitude conflicts and the exact value is UNVERIFIED.
- **ND vs ND\*:** Table 1 (an image) distinguishes "no detectable binding" (ND) from "Kd
  could not be fit" (ND\*). We treat 16/18/19-77 as no-binding nonfunctional; whether any is
  actually ND\* cannot be verified from the image and is a Tier-2 caveat (if any were ND\*
  they should be excluded, not labeled nonfunctional).
- The companion paper (Molecules 2014;19:4986) reports 157 +/- 42 pM for the same aptamer;
  we use 174 +/- 27 pM (RSC Adv) and record both.

## C3 — verified-only is MATERIALLY WEAKER for AChE (lead the README with this)
Frozen AUROC (ensemble vs MFE), recomputed on subsets of the SAME frozen D values:

| parent | all data (ens / MFE / diff) | Tier-1 (verified) only (ens / MFE / diff) |
|---|---|---|
| AChE | 0.717 / 0.617 / **+0.100** | 0.583 / 0.556 / **+0.028** (nF/nN 6/6) |
| CAP | 0.810 / 0.643 / +0.167 | 0.810 / 0.643 / +0.167 (all Tier 1) |
| BP60 | 0.625 / 0.438 / +0.188 | 0.625 / 0.438 / +0.188 (all Tier 1) |

AChE's ensemble advantage **collapses from +0.100 to +0.028** when restricted to
text-confirmed (Tier 1) variants — the edge was carried by the 4 unverified Tier-2 both-end
variants. CAP and BP60 are unchanged (published tables, all Tier 1). Across-parent mean
ensemble-minus-MFE: all data +0.152 (3/3 positive); Tier-1-only +0.128 (3/3 positive);
excluding BP60: +0.134 (all) / +0.098 (Tier-1). (verified-only == Tier-1-only here, because
AChE's only non-Tier-1 rows are the 4 Tier-2; no row is strictly UNVERIFIED-and-dropped.)

Use `--tier1-only` / `--verified-only` (see README) to reproduce; `stats_addendum.tier_sensitivity()`.

## C4 — terminal_contiguous (computed)
Recomputed as `sequence == parent[start-1:end]`. Counts: AChE 16/16, CAP 10/10, BP60 11/11
terminal; KAN 1 terminal (m1 = nt 37-80) + 6 figure-only non-terminal (substitutions/added
pairs) excluded by the loader. A terminal-only analysis is therefore the primary analysis
already (only KAN's 6 non-terminal rows are excluded).

## C5 — BP60 (bisphenol-A, 10.3390/bios12110913)
G-rich (GGTGTGGTGGG; two GGG tracts); the G4Hunter "possible G4, unconfirmed" flag is KEPT.
A parent-level sensitivity EXCLUDING BP60 is reported (above: mean diff +0.134 all / +0.098
Tier-1 on the remaining AChE+CAP). ITC buffer recorded in parents.csv (25 mM Tris-HCl pH 8.0,
100 mM NaCl, 25 mM KCl, 10 mM MgCl2, 2% DMSO); the **ITC temperature is UNVERIFIED** — not
stated in the main text and the open-access full text (PMC9688307) could not be fetched in
this environment. Buffer-matched monovalent salt used = 0.125 M (Na+ + K+); the 10 mM Mg2+ is
not modeled by ViennaRNA.

## C6 — Kanamycin (10.3390/ijms262211234)
Parent s12_13_82 Kd: **475 +/- 44 nM** (Table 2, BB buffer; used) vs **470 +/- 40 nM**
(abstract, rounded) — both recorded. Labels are normalized WITHIN this paper/assay only
(literature Kd for this aptamer varies ~100x across assays). Original selection buffer: 20 mM
Tris pH 7.6, 100 mM NaCl, 2 mM MgCl2, 5 mM KCl, 1 mM CaCl2; binding temperature ~21 C
(vendor/selection listings). Buffer-matched monovalent salt used = 0.05 M.

## C7 — folding temperature justification (quoted, not rewritten)
`docs/PREREGISTRATION.md` records: "primary temperature **25 C** (PROPOSED)". Rationale
(recorded, not invented): the source assays ran near room temperature (AChE ELONA at room
temperature; kanamycin selection at ~21 C), so 25 C is closer to the source conditions than
37 C. 37 C is reported only as a sensitivity check OUTSIDE the source conditions
(docs/SENSITIVITY.md), where the ensemble advantage mostly disappears. The pre-registration
is NOT modified.
