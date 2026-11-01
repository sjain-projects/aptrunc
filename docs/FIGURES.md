# Figures

Regenerate all figures (PNG 300 dpi + SVG + per-figure caption `.md`, plus
`figures/index.html`) with:

```
MPLBACKEND=Agg aptrunc figures --all --out figures
```

Parents: CAP, BP60, KAN (from `data/parents.csv`), plus the toy stem-loop as DNA
and RNA. None of these use outcome labels. Evaluation figures that use Kd ratios
live in `figures_eval.py` and are gated behind a frozen PREREG.

All figures use a colorblind-safe palette with consistent colors (ensemble =
green, MFE = orange), labeled axes, and the parent id + n on the figure.

## Best 4-6 for a poster

1. **ALL_knee_prominence** — cross-parent summary of knee prominence, ensemble vs
   MFE. The single clearest "what differs between the two methods" figure
   (descriptive; no outcome labels).
2. **CAP_heatmap** and **BP60_heatmap** — the (5' cut, 3' cut) predicted-disruption
   landscape with the leading candidate starred. These read instantly on a poster
   and show why most truncations are fine but some are not.
3. **CAP_frontier** and **BP60_frontier** — ensemble vs MFE Pareto frontier with the
   knee (or a clearly labeled fallback) marked and the prominence printed.
4. **KAN_uncertainty** — predicted per-position uncertainty with the paper's
   reported low-confidence regions (positions 42-47 and 70-75) shaded; a figure
   that can be compared directly to the source paper's statement.
5. **BP60_tracks** — per-position unpaired probability and positional entropy; shows
   where the structure is confident vs ambiguous.
6. **BP60_bpp_arc** — base-pair-probability arc diagram of the full ensemble (not
   just the single MFE structure), which is the quantity the ensemble score uses.

## Full set per parent
frontier (ensemble vs MFE), heatmap (ensemble + MFE), per-position tracks,
base-pair-probability arc, MFE structure drawings (parent + top candidates),
score distribution, tier map; KAN also has the uncertainty figure.

All figures show PREDICTED disruption. A predicted structure is a possibility,
not a certainty, and these figures do not demonstrate binding.
