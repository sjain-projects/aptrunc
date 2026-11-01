# aptrunc convenience targets. Always uses the workspace venv python3.
PY := /Users/jigur/gitclone_kiro/agentic-workshop/venv/bin/python3
export MPLBACKEND := Agg

.PHONY: test verify check figures prereg-check

test:
	$(PY) -m pytest -q

verify:
	$(PY) scripts/verify.py

prereg-check:
	$(PY) -m aptrunc.prereg_check

check:
	$(PY) scripts/check.py

figures:
	$(PY) -m aptrunc.cli figures --all --out figures
