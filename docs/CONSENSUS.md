# Consensus ranking across folding temperatures (label-free)

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.

The default pipeline ranks truncations at one temperature (37 C). Here the same candidates are re-scored at 25, 30, 37, 42 C and ranked by a **consensus** (mean rank across temperatures). `overlap` is the fraction of the single-condition top-5 shortlist that the consensus keeps; `Spearman` compares the consensus order to the single-condition order over ALL candidates. No temperature was tuned; this only reports stability of the predicted shape-change ranking.

| parent | kind | n | single-cond leading | consensus leading | agree? | overlap | Spearman |
|---|---|---|---|---|---|---|---|
| CAP | DNA | 80 | 10-26 | 10-26 | yes | 0.40 | 0.994 |
| BP60 | DNA | 60 | 39-60 | 39-60 | yes | 1.00 | 0.993 |
| KAN | DNA | 98 | 81-98 | 81-98 | yes | 0.40 | 0.972 |

## Per-temperature leading candidate (stability of the single pick)

- **CAP**: 25C: 9-26; 30C: 10-26; 37C: 10-26; 42C: 6-29
- **BP60**: 25C: 39-60; 30C: 39-60; 37C: 39-60; 42C: 39-60
- **KAN**: 25C: 81-98; 30C: 81-98; 37C: 81-98; 42C: 81-98

## Honest reading

- A high overlap and a leading candidate that AGREES between the consensus and the single condition mean the recommendation is stable to temperature; a low overlap or a disagreeing leader is a caveat on any single-temperature result.
- The consensus is a robustness aid, not a better predictor: it still uses only predicted secondary structure and says nothing about binding.

Regenerate with `python -m aptrunc.consensus` or `aptrunc run --parent <ID> --consensus`.

