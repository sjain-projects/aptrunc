# Reproduce every number from scratch

> Label-free diagnostic. This does not show that any scoring method predicts function.

All commands run from this folder with the project-local `.venv`. ViennaRNA 2.7.2 is
pinned and everything is seeded, so outputs are deterministic (last digits of timings and
simulation numbers are machine/seed dependent but stable in magnitude).

## 0. Environment
```
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt   # exact direct pins
.venv/bin/python -m pip install -e .
# full transitive lock (optional, exact environment):
.venv/bin/python -m pip install -r requirements-lock.txt
```
Or with Docker (pinned Python 3.13 + ViennaRNA 2.7.2):
```
docker build -t aptrunc .
docker run --rm aptrunc                 # runs: make check
```

## 1. Gates and regression
```
make verify        # CAP/BP60 twice; checks the 8 CSV hashes vs recorded values
make prereg-check  # PREREG <-> config agreement; reports UNFROZEN
make check         # overclaim scan + full test suite (PY=python inside Docker/CI)
```

## 2. Each doc -> its exact regeneration command
| doc | command |
|---|---|
| docs/DISAGREEMENT.md | `.venv/bin/aptrunc disagree --all --out results` |
| docs/PAIR_INFORMATION.md | `.venv/bin/python -m aptrunc.pair_information` |
| docs/PARENT_SELECTION.md | `.venv/bin/python -c "from aptrunc import screen; screen.generate_report()"` |
| docs/ROBUSTNESS.md (+ robustness.json) | `.venv/bin/python -m aptrunc.robustness` |
| docs/EXACTNESS.md | `.venv/bin/python -c "from aptrunc import exact_enum as e; e.generate_report()"` |
| docs/COMPLEXITY.md | `.venv/bin/python -c "from aptrunc import complexity as c; c.generate_report()"` |
| docs/STATS_VALIDATION.md | `.venv/bin/python -c "from aptrunc import stats_validation as s; s.generate_report()"` |
| docs/ABLATIONS.md | `.venv/bin/python -c "from aptrunc import ablations as a; a.generate_report()"` |

The exactness max-errors, complexity fits, coverage/type-I, and ablation numbers are
printed/written by those commands. The docs/MATH.md Section 9 retention comparison table is
reproduced by:
```
.venv/bin/python - <<'PY'
from aptrunc import retention, pair_information as pi
from aptrunc.config import load_config
from aptrunc.diagnostics import load_diagnostics
diag = load_diagnostics("configs/diagnostics.yaml")
for pid in ("CAP", "BP60", "KAN"):
    seq, _, kind = pi.load_parent_seq(pid, "data")
    cfg = load_config("config.yaml"); cfg.folding.kind_default = kind
    print(pid, retention.compare_disagreement(cfg, seq, diag))
PY
```

## 3. ViennaRNA version guard
`tests/test_exact_enum.py::test_vienna_version_results_guard` fails loudly if a different
ViennaRNA shifts the recorded TOY energies / D values beyond tolerance, so every number
above is tied to ViennaRNA 2.7.2.

## Notes
- `results/`, `figures/`, and `.fold_cache/` are gitignored and regenerated on demand.
- The retention estimator (docs/MATH.md Section 9) is EXPLORATORY and not part of PREREG.
