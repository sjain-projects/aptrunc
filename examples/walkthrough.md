# aptrunc walkthrough

> Label-free diagnostic. This does not show that any scoring method predicts function.

All commands run from this folder (`samvar_isef/`) and use the project-local `.venv`.

## Set up (once)
```
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip install -e .
```

## Rank truncations for a parent (no labels)
```
.venv/bin/aptrunc run --parent CAP --out results
```
Writes per-method candidate tables, frontier tables, shortlists, and plots under
`results/CAP/`. Works with `--parent CAP|BP60|KAN`, `--parent-csv file.csv`, or
`--sequence ACGT... --kind DNA`.

## Ensemble-vs-MFE disagreement diagnostic
```
.venv/bin/aptrunc disagree --parent CAP --out results
.venv/bin/aptrunc disagree --all --out results
```
Per parent it writes `disagreement.json`, `disagreement_candidates.csv`, and a scatter
PNG. `--all` runs CAP, BP60, KAN and both toys and (re)writes `docs/DISAGREEMENT.md`.
The headline = fraction of candidate pairs the ensemble and MFE scores order
differently (tie in either = 0.5; 0 = identical ranking, 1 = fully reversed).

## Screen candidate parents (choose BEFORE seeing labels)
```
.venv/bin/aptrunc screen --candidates examples/candidates_example.csv --out results/screen
```
Writes a ranked `screen_ranking.csv` and `screen_ranking.png`. The CSV columns are
`id, kind, sequence` and an optional `measured_variants` of `start-end;start-end`
1-based pairs. See `docs/PARENT_SELECTION.md` for the screening rule and caveats.

## Coordinate-only pair bound, and robustness (both label-free)
```
.venv/bin/python -m aptrunc.pair_information   # writes docs/PAIR_INFORMATION.md
.venv/bin/python -m aptrunc.robustness         # writes docs/ROBUSTNESS.md (+ robustness.json)
```

## Python API (same functions as the CLI)
```
.venv/bin/python examples/quickstart.py
```

## Interactive app
```
./run_demo.sh             # opens your browser at http://localhost:8501
./run_demo.sh --headless  # serve without opening a browser
```
Pages (sidebar): **Home** (one-click demos), **Run**, **Explore**, **Disagreement**,
**Screen**, **Evaluation (dry run)**, **PREREG status**. Every page calls the same
functions as the CLI and uses no binding labels. Real-label evaluation stays locked
while PREREG is unfrozen.
