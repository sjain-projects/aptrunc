# Related work

> Based on the literature reviewed to date. Descriptions are kept careful and hedged; where
> a method's internals were not verified from primary text they are described at a high level
> and flagged. This project is retrospective and computational; it makes no claim of being
> the only or best approach.

## Closest prior art — Cho et al. 2025 (read)
Cho et al., "Sequence optimization of a DNA aptamer inhibiting COVID-19 infection guided by
analysis of secondary structure distribution," Comput. Struct. Biotechnol. J. 2025;31:130-142
(PMC12800427). This is the closest work to ours: it also uses secondary-structure
DISTRIBUTIONS (ensembles) to guide aptamer truncation. How it differs from this project:
- It analyzes the structure ensembles of a POOL of candidate sequences from an initial SELEX
  screen, with kinetic/structural clustering and a nucleotide-structure similarity score, and
  **correlates structural similarity with MEASURED inhibition data** to pick a "functional"
  structural cluster. It therefore **uses target-specific experimental (inhibition) data** to
  calibrate which structures matter.
- It then designs one truncated aptamer (76 -> 67 nt) to maximize similarity to that cluster
  and **validates it experimentally** on a label-free biosensor (reported +71% WT inhibition).
- This project, by contrast, scores terminal truncations of a SINGLE already-confirmed binder
  by predicted disruption (TVD between the parent and candidate pairing-probability
  distributions) **from sequence alone, with no target-specific experimental calibration and
  no wet-lab validation of our own** (retrospective only). Cho et al. is stronger (it has
  experimental validation); it is also a different setting (pool + measured inhibition vs a
  single confirmed binder, sequence-only).

## Other methods (careful, hedged)
- **ValFold** — a tool for aptamer secondary-structure analysis / design support. We do NOT
  characterize its internal structure model here.
- **RaptScore** — a scoring approach for aptamer sequences that, among other results,
  reported a 10-nt truncation; we do not downplay that it achieved a substantial truncation.
- **RaptRanker, APTANI2, APTAMD** — methods that analyze (HT-)SELEX sequencing data to rank
  sequences and/or identify sequence-structure motifs enriched during selection. They operate
  on selection/sequencing data rather than scoring terminal truncations of a single confirmed
  binder from sequence alone; precise internals were not verified from primary text for this
  write-up and are described only at this high level.

## Positioning (approved wording)
Based on the literature reviewed to date, no identified method uses thermodynamic ensemble
structural information to guide truncation of an already-confirmed binder directly from
sequence alone, without requiring target-specific experimental calibration. Cho et al. 2025
is the closest, and it DOES use target-specific experimental (inhibition) data to identify
the functional structure cluster, which is exactly the calibration this project avoids. This
positioning is a statement about scope, not a claim of superiority: methods that use
experimental calibration (like Cho et al.) or molecular dynamics can be more accurate; this
project trades that for a label-free, sequence-only, thermodynamic screen whose honest value
is as an enabling/optimization pre-filter, evaluated only retrospectively here.
