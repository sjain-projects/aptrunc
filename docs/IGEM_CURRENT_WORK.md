# aptrunc — iGEM current work

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.
> Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

`aptrunc` ranks terminal truncations of an aptamer by **predicted shape change** on secondary structure, label-free: it never reads an affinity value or an outcome label. Lower predicted shape change = predicted better. Every number on this page is read from a results file; see `igem_figures/igem_data.json` for the provenance of each figure.

## 1. The length / shape-change trade-off (CAP)

![CAP trade-off](igem_figures/cap_tradeoff.png)

CAP has a clear knee: the leading candidate keeps positions 10-26 (length 17) at knee prominence 0.198. The circled points are the shortlist. Computer predictions of folding. They do not show that a shortened aptamer binds its target.

## 2. Two folding methods, one diagnostic

![ensemble vs MFE](igem_figures/disagreement_scatter.png)

Over all 2210 CAP truncations the ensemble and MFE predicted shape-change scores agree closely (headline disagreement 0.210, Spearman 0.777). Where they DISAGREE is where an experiment is most informative. Computer predictions of folding. They do not show that a shortened aptamer binds its target.

## 3. From a public database to a shortlist

![leads funnel](igem_figures/leads_funnel.png)

Mining the UTexas Aptamer Database yields 1902 rows -> 940 mineable sequences -> 162 truncation leads -> 50 with usable coordinates -> 39 screenable parents. This pipeline is label-blind: it records coordinates and existence flags only, never an affinity value. (UTexas Aptamer Database, CC BY 3.0 US, doi:10.5281/zenodo.8264921.)

## 4. How many parents would a real test need?

![power projection](igem_figures/power_projection.png)

Planting a SYNTHETIC signal on the real CAP/BP60 coordinates (Pearson r between the two scores: CAP 0.931, BP60 0.992) and applying the exact PREREG rule, the projected power grows with the number of parents only when the per-parent signal is clean; noisy signals defeat the rule's unanimity requirement. Synthetic-data results show the method works under stated assumptions. They are not evidence about real aptamers.

## Reproduce

```
aptrunc igem-package
```

Regenerates this page and every figure under `igem_figures/` from the pipeline outputs and the tracked UTexas CSVs.
