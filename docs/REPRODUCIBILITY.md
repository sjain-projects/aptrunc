# Reproducibility

> Retrospective, computational-only; zero experimental results from us. Captured at the
> start of the `final-polish` pass and updated through Phase D.

## Environment (pinned)
- Python 3.13.3
- ViennaRNA 2.7.2 (Python bindings; `RNA.__version__`)
- numpy 2.3.5, scipy 1.18.1, pandas 2.3.3, matplotlib (Agg), PyYAML, openpyxl 3.1.5
- Full pinned set: `requirements-lock.txt` (57 packages). Install with
  `python3.13 -m venv .venv && .venv/bin/pip install -r requirements-lock.txt && .venv/bin/pip install -e .`

## Gates (must pass)
- `make verify` — determinism + CAP/BP60 key-hash regression + full test suite.
- `make prereg-check` — pre-registration integrity (status UNFROZEN; config hash printed).
- `python scripts/check.py` — full suite + overclaim scan.
- `./run_all.sh` — end-to-end reproduction from a clean clone.

## Seeds (all fixed)
- Primary evaluation / bootstrap / shuffle null / random baseline: **20261101**
  (`config/prereg.yaml`: `statistics.seed`, `random_seed`, `shuffle_null.seed`).
- Pipeline/config seed: **20261031** (`config.yaml`).
- Folding is deterministic given (sequence, kind, temperature, salt); the in-memory fold
  cache is byte-identical to the uncached path. Multiprocessing candidate folding is
  byte-identical to serial (checked by `tests/test_performance.py`).

## RNG inventory
| use | module | seed source |
|---|---|---|
| per-variant / parent bootstrap of AUROC diff | retro_eval | prereg seed 20261101 |
| dinucleotide shuffle null (500) | retro_eval + controls | prereg seed 20261101 |
| random truncation baseline (1000 draws) | retro_eval + baselines | prereg seed 20261101 |
| sensitivity grid | retro_eval | prereg seed (deterministic folds; no new RNG) |

## Provenance of this pass
- Branch `final-polish` off commit `7a393c3` (tag `final-v1`).
- Frozen primary results snapshot: `results/frozen_primary_snapshot/` (committed Phase 0).
- `prereg-v1` tag is NOT modified; `git diff prereg-v1 -- config/prereg.yaml docs/PREREGISTRATION.md`
  is empty (checked in Phase E).
- Hardware/runtime: single machine, macOS (darwin); full suite ~100 s, `run_all.sh` a few
  minutes (dominated by the 500-shuffle null). Exact host not recorded (not required for
  determinism, which is seed- and version-pinned).
