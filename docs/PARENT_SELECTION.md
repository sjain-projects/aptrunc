# Selecting new benchmark parents by ensemble-vs-MFE disagreement (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

## The screening rule (fix and record this BEFORE seeing any labels)

Rank candidate parents by ensemble-vs-MFE disagreement. When measured-variant coordinates are provided, the screening score is the fraction of measured variant pairs the two scores order differently; otherwise it is the headline disagreement over all enumerated candidates. Higher is ranked earlier; ties are broken by id. This rule must be fixed and recorded BEFORE anyone looks at labels for a new parent.

Why this rule: at the measured coordinates, only variant pairs the ensemble and MFE scores order DIFFERENTLY can move the ensemble-minus-MFE pairwise concordance (see `docs/PAIR_INFORMATION.md`). A parent whose coordinates produce many differently-ordered pairs gives the study room to separate the two methods; a parent where the two scores agree everywhere cannot, whatever its labels turn out to be.

## How to run

```
aptrunc screen --candidates examples/candidates_example.csv --out results/screen
```

The candidates CSV has columns `id, kind, sequence` and an optional `measured_variants` column of `start-end;start-end` 1-based coordinate pairs. Output: a ranked `screen_ranking.csv` and a `screen_ranking.png`.

## Example ranking (the 3 synthetic parents in examples/candidates_example.csv)

| rank | id | basis | screening score | #variants | differently-ordered | headline |
|---|---|---|---|---|---|---|
| 1 | SYN2 | differently_ordered_pairs | 0.3333 | 3 | 1/3 | 0.1029 |
| 2 | SYN3 | headline_disagreement | 0.2726 | 0 | - | 0.2726 |
| 3 | SYN1 | differently_ordered_pairs | 0.0000 | 4 | 0/6 | 0.0833 |

These parents are synthetic (not real aptamers); the table only shows that the tool runs and produces a ranking.

## Caveats

- **Fix the rule before labels.** Record the screening criterion, the candidate list, and the resulting ranking BEFORE anyone looks at Kd for a new parent. Choosing parents after seeing labels would reintroduce the bias this is meant to avoid.
- **Label-free, not a guarantee.** Screening on disagreement is label-free, but it does NOT guarantee a highly-ranked parent will be informative about function. It only finds coordinates where the two scores could disagree; whether that disagreement tracks binding is the open question a real evaluation would address.
- Disagreement is a property of the two SCORES, not of biology.

Regenerate with `python -c "from aptrunc import screen; screen.generate_report()"`.
