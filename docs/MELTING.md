# Predicted melting midpoint (Tm) of the folded structure (label-free)

> Computer predictions of folding. They do not show that a shortened aptamer binds its target. The predicted melting midpoint is a property of the predicted structure, not a measured melting temperature.

Folding each sequence across a 10-90 C sweep, we track foldedness (the expected fraction of base-paired nucleotides) and read the **predicted melting midpoint** where foldedness crosses halfway between its low- and high-temperature plateaus. This is context on predicted thermal stability; it is NOT a measured Tm and is not used to rank truncations.

![melting curves](melting_curves.png)

| parent | kind | n | parent Tm (predicted) | leading trunc | leading Tm | Tm shift | parent transition amp |
|---|---|---|---|---|---|---|---|
| CAP | DNA | 80 | n/a | 10-26 (len 17) | 43.4 C | n/a | 0.045 |
| BP60 | DNA | 60 | n/a | 39-60 (len 22) | 35.4 C | n/a | 0.033 |
| KAN | DNA | 98 | n/a | 81-98 (len 18) | 34.0 C | n/a | 0.018 |

## Honest reading

- A positive Tm shift means the leading truncation is predicted to be MORE thermally stable than the parent; a negative shift, less. A small transition amplitude means the predicted fold barely melts over the sweep, so the midpoint is ill-defined (reported as n/a).
- This is a prediction about secondary structure, not a measurement and not evidence about binding. CAP and BP60 also carry a G-quadruplex applicability flag (docs/APPLICABILITY.md): the canonical model may not capture their real fold, so their predicted melting midpoints should be read with that caveat.

Regenerate with `aptrunc melting --all`.

