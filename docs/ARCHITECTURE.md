# Architecture

All scientific parameters flow from `config.yaml` through `config.py` into a
single pipeline seam (`pipeline.py`) that every entry point shares, so the CLI,
report, figures, and app behave identically and config wiring is testable.

```mermaid
flowchart TD
    cfg[config.yaml] --> C[config.py]
    C --> P[pipeline.py]
    G[generate.py] --> P
    F[fold.py  ViennaRNA] --> P
    S[score.py  TVD] --> P
    SEL[select.py  Pareto/knee] --> P
    P --> CLI[cli.py: run / report / figures / validate-data]
    P --> VIZ[viz.py figures]
    VIZ --> PLOTS[plots.py files]
    VIZ --> REP[report.py HTML]
    VIZ --> FIG[figures.py]
    CLI --> APP[app.py Streamlit]
    P --> EVAL[evaluate.py  gated on frozen PREREG]
    EVAL --> FEVAL[figures_eval.py gated]
    EVAL --> POW[powerstudy.py synthetic]
    P --> CTRL[controls.py / controls_extra.py shuffle + baselines]
    data[data/*.csv] --> VD[validate_data.py]
    M[manifest.py] --> CLI
```

## Modules
- **config.py** — nested dataclasses, validation, config hash.
- **generate.py** — terminal candidate enumeration; the one 1-based<->0-based helper.
- **fold.py** — ViennaRNA wrapper (MFE, partition function, symmetric bpp, entropy,
  cache, DNA/RNA params).
- **score.py** — TVD disruption core (ensemble + MFE via one shared path); generalized
  `retained_idx` interface.
- **select.py** — normalization, Pareto frontier, non-dominated tiers, max-chord knee.
- **pipeline.py** — the shared seam: generate -> score -> analyze -> rank -> shortlist.
- **cli.py** — `aptrunc run|report|figures|validate-data`; input validation.
- **viz.py / plots.py / report.py / figures.py / figures_eval.py** — figures (figs,
  files, HTML, posters, gated eval figs).
- **evaluate.py** — benchmark metrics; real-label runs gated by `is_prereg_frozen`.
- **powerstudy.py / controls.py / controls_extra.py** — synthetic power study;
  shuffle control + baselines (no labels on real parents).
- **validate_data.py / manifest.py** — data integrity; run provenance.

## Label-free diagnostic, screening, and credibility modules
These sit on top of the same `pipeline`/`score`/`select`/`fold` seam and use no outcome
labels. Each `generate_report()` writes the named doc.
- **diagnostics.py** — loads `configs/diagnostics.yaml` (seed, pair-sample threshold/size,
  top-k); kept OUT of the frozen `config.yaml`.
- **disagree.py** — ensemble-vs-MFE disagreement diagnostic + `aptrunc disagree`
  (docs/DISAGREEMENT.md). Headline disagreement defined once here.
- **pair_information.py** — coordinates-only pair bound (docs/PAIR_INFORMATION.md); reads
  only start/end via a usecols allow-list, never Kd/ratio/status.
- **screen.py** — candidate-parent screening + `aptrunc screen` (docs/PARENT_SELECTION.md).
- **robustness.py** — folding-condition robustness grid (docs/ROBUSTNESS.md + .json).
- **exact_enum.py** — independent exhaustive-enumeration validation of ViennaRNA + D
  (docs/EXACTNESS.md); also backs the retention cross-check.
- **complexity.py** — runtime fit, cache/worker speedups, numerical stability
  (docs/COMPLEXITY.md).
- **stats_validation.py** — bootstrap coverage, decision-rule type-I, permutation sanity
  check (docs/STATS_VALIDATION.md); reuses `preregeval`, does not change the rule.
- **ablations.py** — design-choice ablations (docs/ABLATIONS.md).
- **retention.py** — EXPLORATORY core-structure retention estimator (docs/MATH.md S9);
  NOT part of PREREG.

docs/MATH.md gives the formal specification; docs/REPRODUCE.md lists the exact commands.

## Boundaries that matter
- `evaluate.py`, `figures_eval.py`, and the final report refuse real outcome labels
  until `PREREG.md` is frozen.
- `data/` and `scripts/build_data.py` are verified inputs and are never modified.
