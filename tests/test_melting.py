"""Phase C4 tests: predicted melting midpoint (Tm).

The interpolation logic is tested on synthetic curves; the fold path is exercised on a
short toy; the committed docs/MELTING.md is checked for the disclaimer and no overclaim.
Nothing here reads an affinity value.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

from aptrunc import melting
from aptrunc.config import load_config
from aptrunc.fold import fold

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
DOC = ROOT / "docs" / "MELTING.md"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def _curve(temps, thetas):
    return [{"temperature_C": float(t), "foldedness": float(f)}
            for t, f in zip(temps, thetas)]


def test_predicted_tm_interpolates_midpoint():
    temps = list(range(10, 100, 10))                 # 10..90
    thetas = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1]  # linear melt, mid=0.5 at 50 C
    tm = melting.predicted_tm(_curve(temps, thetas))
    assert tm["clear_transition"] is True
    assert abs(tm["predicted_tm_C"] - 50.0) < 1e-6
    assert tm["transition_amplitude"] == 0.8


def test_predicted_tm_flat_curve_is_na():
    temps = list(range(10, 100, 10))
    thetas = [0.50, 0.50, 0.49, 0.50, 0.50, 0.49, 0.50, 0.50, 0.49]  # amp < 0.05
    tm = melting.predicted_tm(_curve(temps, thetas))
    assert tm["predicted_tm_C"] is None
    assert tm["clear_transition"] is False


def test_foldedness_and_curve_in_range():
    pf = fold(TOY, "DNA", 37.0, None)
    f = melting.foldedness(pf)
    assert 0.0 <= f <= 1.0
    curve = melting.melting_curve(TOY, "DNA", temps=(20.0, 37.0, 60.0))
    assert [c["temperature_C"] for c in curve] == [20.0, 37.0, 60.0]  # ascending
    assert all(0.0 <= c["foldedness"] <= 1.0 for c in curve)


def test_analyze_keys():
    res = melting.analyze(TOY, "DNA", temps=(20.0, 37.0, 55.0, 70.0))
    assert set(res) >= {"curve", "predicted_tm_C", "transition_amplitude",
                        "clear_transition", "n", "kind"}
    assert res["n"] == len(TOY)


def test_cli_melting_sequence():
    r = subprocess.run(
        [sys.executable, "-m", "aptrunc.cli", "melting", "--sequence", TOY,
         "--kind", "DNA"],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    out = json.loads(r.stdout)
    assert "predicted_tm_C" in out and "curve" in out


def test_committed_doc_ok():
    text = DOC.read_text()
    assert "not a measured melting temperature" in text
    for pid in ("CAP", "BP60", "KAN"):
        assert pid in text
    assert BANNED.search(text) is None
