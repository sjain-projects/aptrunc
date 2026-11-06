# Variance decomposition of the disruption score (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

Each terminal candidate is scored at 25, 30, 37, 42 C, giving a candidate x temperature table of ensemble disruption D. Its total sum of squares splits exactly into candidate, temperature, and interaction parts (balanced two-way ANOVA, one observation per cell). No parameter was tuned.

| parent | kind | #cand x #temp | candidate % | temperature % | interaction % | reconstruction error |
|---|---|---|---|---|---|---|
| CAP | DNA | 2210x4 | 96.0% | 0.2% | 3.8% | 0.0e+00 |
| BP60 | DNA | 1080x4 | 97.4% | 0.5% | 2.1% | 0.0e+00 |
| KAN | DNA | 3569x4 | 96.8% | 0.4% | 2.8% | 0.0e+00 |

## Reading

- **candidate %** is the share of D's variation that comes from real differences between truncations -- the signal the ranking relies on. A high value means the score separates candidates far more than temperature perturbs it.
- **temperature %** is a main effect: it shifts every candidate's D together and does not by itself reorder the ranking.
- **interaction %** is the share where the candidate ORDERING changes with temperature; it is the quantity that erodes the consensus top-5 overlap in docs/CONSENSUS.md. Small interaction = a temperature-robust ranking.
- The reconstruction error (~0) confirms the split is exact. This describes the predicted scores only and says nothing about binding.

Regenerate with `aptrunc variance --all`.

