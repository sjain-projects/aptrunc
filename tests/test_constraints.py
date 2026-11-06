"""Phase C2 tests: candidate-space constraints for `aptrunc run`."""
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from aptrunc import constraints as C

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"


def _cand():
    # start/end 1-based inclusive kept positions; length = end-start+1
    return pd.DataFrame({
        "a": [0, 1, 2, 5, 0],
        "b": [0, 1, 2, 0, 5],
        "start": [1, 2, 3, 6, 1],
        "end": [20, 19, 18, 20, 15],
        "length": [20, 18, 16, 15, 15],
        "length_reduction": [0.0, 0.1, 0.2, 0.25, 0.25],
    })


def test_parse_keep():
    assert C.parse_keep("46-50") == (46, 50)
    with pytest.raises(SystemExit):
        C.parse_keep("50-46")
    with pytest.raises(SystemExit):
        C.parse_keep("abc")


def test_is_active():
    assert not C.is_active(None)
    assert not C.is_active({})
    assert not C.is_active({"keep": None, "max_length": None, "trim_primers": False})
    assert C.is_active({"keep": (1, 5)})
    assert C.is_active({"max_length": 18})
    assert C.is_active({"trim_primers": True})


def test_keep_filters_to_retaining_candidates():
    out = C.apply(_cand(), {"keep": (3, 18)})
    # must have start <= 3 and end >= 18
    assert ((out["start"] <= 3) & (out["end"] >= 18)).all()
    assert len(out) == 3   # rows 0,1,2


def test_max_length_filters():
    out = C.apply(_cand(), {"max_length": 16})
    assert (out["length"] <= 16).all()
    assert set(out["length"]) <= {15, 16}


def test_trim_primers_requires_primers_and_filters():
    # with primers 2..? : retained region strictly inside (2, 19) -> start>=3, end<=18
    out = C.apply(_cand(), {"trim_primers": True, "primer5": 2, "primer3": 19})
    assert ((out["start"] >= 3) & (out["end"] <= 18)).all()
    # missing primers -> clear error
    with pytest.raises(SystemExit):
        C.apply(_cand(), {"trim_primers": True, "primer5": None, "primer3": None})


def test_no_constraint_returns_input_unchanged():
    cand = _cand()
    assert C.apply(cand, None) is cand
    assert C.apply(cand, {}) is cand


def test_empty_result_raises():
    with pytest.raises(SystemExit):
        C.apply(_cand(), {"keep": (1, 20), "max_length": 5})  # can't keep 1-20 in <=5


def test_cli_run_constraint_opt_in(tmp_path):
    base = [sys.executable, "-m", "aptrunc.cli", "run", "--sequence", TOY,
            "--kind", "DNA", "--name", "TOY", "--quiet", "--out", str(tmp_path)]
    import json
    r0 = subprocess.run(base, cwd=str(ROOT), capture_output=True, text=True)
    assert r0.returncode == 0, r0.stderr
    assert "constraints" not in json.loads(r0.stdout)      # default: unchanged
    r1 = subprocess.run(base + ["--max-length", "18"], cwd=str(ROOT),
                        capture_output=True, text=True)
    assert r1.returncode == 0, r1.stderr
    d1 = json.loads(r1.stdout)
    assert d1.get("constraints") == "max_length 18"
    assert d1["n_candidates"] < json.loads(r0.stdout)["n_candidates"]
