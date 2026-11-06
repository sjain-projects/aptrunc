# Ensemble-vs-MFE disagreement (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

This diagnostic measures how differently the **ensemble** and **MFE** predicted-disruption scores rank a parent's terminal truncations. Direction: lower disruption = predicted better. It uses no outcome labels / Kd values.

**Headline disagreement** = fraction of candidate PAIRS ordered differently by the two scores; an exact tie in either score counts as 0.5 for that pair. 0 = identical ranking, 1 = fully reversed.

| parent | kind | n | #cand | headline | pairs | Spearman | Kendall | top-5 | top-10 | top-20 | Pareto Jaccard | knee (ensemble) | knee (MFE) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CAP | DNA | 80 | 2210 | 0.2101 | 2440945 | 0.777 | 0.582 | 0.40 | 0.20 | 0.45 | 0.059 | knee @10-26 (prom=0.198) | no knee (fallback @9-25, prom=0.000) |
| BP60 | DNA | 60 | 1080 | 0.2187 | 582660 | 0.721 | 0.565 | 0.40 | 0.50 | 0.90 | 0.125 | knee @39-60 (prom=0.203) | no knee (fallback @11-25, prom=0.000) |
| KAN | DNA | 98 | 3569 | 0.4523 | 6367096 | 0.120 | 0.096 | 0.00 | 0.00 | 0.05 | 0.000 | knee @81-98 (prom=0.171) | no knee (fallback @51-66, prom=0.000) |
| TOY_DNA | DNA | 21 | 27 | 0.3177 | 351 | 0.716 | 0.582 | 0.40 | 0.50 | 1.00 | 0.200 | no knee (fallback @4-18, prom=0.000) | no knee (fallback @3-17, prom=0.000) |
| TOY_RNA | RNA | 21 | 27 | 0.3034 | 351 | 0.727 | 0.627 | 0.20 | 0.50 | 0.95 | 0.200 | no knee (fallback @4-18, prom=0.000) | no knee (fallback @3-17, prom=0.000) |

## Plain-language reading

- A headline near **0** means the ensemble and MFE scores rank the truncations almost identically; a value near **1** would mean they rank them in nearly opposite order.
- Over ALL enumerated candidates, **CAP** shows headline disagreement 0.210 (Spearman 0.78) and **BP60** shows 0.219 (Spearman 0.72): the two scores are positively correlated but not identical across the full candidate set.
- The near-zero power of the PREREG decision rule at n = 2 is about the few MEASURED variant (start, end) coordinates, not the full candidate set. At those coordinates the two scores rank far more similarly than they do across all candidates, so the ensemble-minus-MFE concordance has little room to differ whatever the labels are. **Task 2** (`docs/PAIR_INFORMATION.md`) computes that coordinate-level bound directly, using only coordinates.
- **KAN** and the two **toy** sequences are context only (KAN is not a rich terminal series; the toys are debugging sequences).
- This is a statement about the two SCORES, not about biology. It does not show that either score predicts binding.

Regenerate with `aptrunc disagree --all` (writes this file and, with `--out <dir>`, per-parent JSON/CSV/PNG).
