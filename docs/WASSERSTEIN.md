# Wasserstein 'stretch' lens vs the TVD disruption score (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

> EXPLORATORY. NOT part of the PREREG method.

The primary score D uses total variation distance (TVD): any change to a position's pairing distribution counts the same. The 1-Wasserstein (earth-mover) distance instead charges for HOW FAR pairing mass moves along the sequence. Mass is laid on the genomic line (unpaired at the position itself; a deleted partner's mass must move, at a cost equal to the genomic distance), and the per-position 1-Wasserstein is averaged and normalized by (n-1) to lie in [0, 1]. `headline` is the fraction of candidate pairs the TVD and Wasserstein scores order differently (0 = identical ranking).

| parent | kind | #cand | headline (TVD vs Wasserstein) | D_wass range |
|---|---|---|---|---|
| CAP | DNA | 2210 | 0.191 | 0.002-0.205 |
| BP60 | DNA | 1080 | 0.153 | 0.005-0.316 |

## Reading

- A non-zero headline means the Wasserstein 'stretch' lens ranks truncations differently from TVD: it penalizes rearrangements that move pairing partners FAR more than local ones, which TVD cannot see. It is therefore a genuinely distinct exploratory lens, not a re-scaling of D.
- Like the retention estimator (docs/MATH.md Section 9), this is offered for context only; it uses no labels and says nothing about binding.

Regenerate with `aptrunc wasserstein`.

