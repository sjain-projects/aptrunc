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

## Boundaries that matter
- `evaluate.py`, `figures_eval.py`, and the final report refuse real outcome labels
  until `PREREG.md` is frozen.
- `data/` and `scripts/build_data.py` are verified inputs and are never modified.
