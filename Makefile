# aptrunc convenience targets. Uses the project-local .venv in this folder
# (resolved relative to this Makefile, so `make -C <dir>` works too).
MAKEFILE_DIR := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
PY := $(MAKEFILE_DIR).venv/bin/python3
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
