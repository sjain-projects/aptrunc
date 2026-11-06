#!/usr/bin/env bash
# Reproduce the aptrunc retrospective study from a clean clone.
# Retrospective, computational-only; ZERO experimental results from us.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"
export MPLBACKEND=Agg
PY=.venv/bin/python

if [ ! -x "$PY" ]; then
  echo "== creating venv + installing pinned deps =="
  python3.13 -m venv .venv
  .venv/bin/python -m pip install -U pip
  .venv/bin/python -m pip install -r requirements-lock.txt
  .venv/bin/python -m pip install -e .
fi

echo "== versions (pinned) =="
"$PY" -c "import sys,RNA,numpy,scipy,pandas; print('python', sys.version.split()[0]); \
print('ViennaRNA', RNA.__version__, '| numpy', numpy.__version__, \
'| scipy', scipy.__version__, '| pandas', pandas.__version__)"

echo "== assert DNA parameters load (hard scope limit) =="
"$PY" -c "from aptrunc.fold import assert_dna_params_loaded; \
assert assert_dna_params_loaded(); print('DNA_Mathews2004 OK')"

echo "== Phase 3 data verification (every variant == parent[start-1:end]) =="
"$PY" -m pytest tests/test_data_phase3.py -q

echo "== full test suite + overclaim scan =="
"$PY" scripts/check.py

echo "== determinism + key-hash regression gate =="
make verify

echo "== pre-registration gate =="
make prereg-check

echo "== Phase 5: pre-registered evaluation -> results/retro/ =="
"$PY" -m aptrunc.retro_eval

echo "== Phase 5 plots -> docs/results_phase5/ =="
"$PY" -c "from aptrunc import retro_eval as R; print(R.generate_plots())"

echo "== Phase 6: sensitivity grid -> results/retro/sensitivity.json =="
"$PY" -c "from aptrunc import retro_eval as R; s=R.sensitivity(); \
print('cells', s['n_cells'], '| ensemble-wins-all-3', s['cells_ensemble_wins_all_parents'])"

echo "DONE. Headline + limitations: docs/FINAL_REPORT.md ; results: docs/RESULTS_PHASE5.md"
