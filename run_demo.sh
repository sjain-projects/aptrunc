#!/usr/bin/env bash
# Launch the aptrunc Streamlit demo. Sets up the venv package and starts the app.
# Usage: ./run_demo.sh
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
VENV="/Users/jigur/gitclone_kiro/agentic-workshop/venv"
PY="$VENV/bin/python3"

if [ ! -x "$PY" ]; then
  echo "venv python not found at $PY" >&2
  exit 1
fi

export MPLBACKEND=Agg
"$PY" -m pip install -e "$HERE" -q
echo "Launching Streamlit app at http://localhost:8501 (Ctrl-C to stop)"
exec "$PY" -m streamlit run "$HERE/app.py" --server.headless true
