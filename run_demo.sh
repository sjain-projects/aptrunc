#!/usr/bin/env bash
# Launch the aptrunc Streamlit demo from this folder.
# Usage:
#   ./run_demo.sh             open the app in your default browser
#   ./run_demo.sh --headless  serve without opening a browser (old behavior)
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
VENV="$HERE/.venv"
PY="$VENV/bin/python3"

if [ ! -x "$PY" ]; then
  echo "venv python not found at $PY" >&2
  echo "create it:  python3.13 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt && .venv/bin/python -m pip install -e ." >&2
  exit 1
fi

HEADLESS=false
for arg in "$@"; do
  [ "$arg" = "--headless" ] && HEADLESS=true
done

export MPLBACKEND=Agg
"$PY" -m pip install -e "$HERE" -q

URL="http://localhost:8501"
if [ "$HEADLESS" = "true" ]; then
  echo "Launching aptrunc (headless) at $URL  (Ctrl-C to stop)"
else
  echo "Launching aptrunc at $URL  (opening your browser; Ctrl-C to stop)"
fi
# server.headless=false makes Streamlit open the browser automatically.
exec "$PY" -m streamlit run "$HERE/app.py" --server.headless "$HEADLESS"
