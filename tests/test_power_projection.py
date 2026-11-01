"""Phase A5 tests: the committed power-projection doc + settings loader.

The projection core (determinism, bounds, k>=2 guard) is covered in test_igem.py; here we
check the committed docs/UT_POWER_PROJECTION.md and its JSON are consistent, carry the
synthetic disclaimer and no overclaim, and that the diagnostics settings load.
"""
import json
import re
from pathlib import Path

from aptrunc import power_projection as pp

ROOT = Path(__file__).resolve().parents[1]
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
DOC = ROOT / "docs" / "UT_POWER_PROJECTION.md"
JSON = ROOT / "docs" / "ut_power_projection.json"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def test_load_settings_reads_block():
    s = pp.load_settings(DIAG)
    assert s["scenario"] in pp.psr.SCENARIOS
    assert all(k >= 2 for k in s["ks"])
    assert s["n_sims"] >= 1 and s["n_boot"] >= 1
    assert all(isinstance(n, float) and n >= 0 for n in s["noises"])


def test_write_doc_from_small_result(tmp_path):
    result = {
        "scenario": "ensemble_truth", "templates": ["CAP", "BP60"],
        "n_fail_per_parent": 3, "n_sims": 10, "n_boot": 10, "seed": 1,
        "ks": [2, 4], "noises": [0.0, 1.0],
        "correlations": {"CAP": 0.931, "BP60": 0.992},
        "power": {"noise_0": {"2": 0.0, "4": 0.5}, "noise_1": {"2": 0.1, "4": 0.2}},
        "disclaimer": pp.DISCLAIMER,
    }
    doc = tmp_path / "proj.md"
    pp.write_doc(result, doc)
    text = doc.read_text()
    assert "not evidence about real aptamers" in text
    assert "| 2 |" in text and "| 4 |" in text   # table rows
    assert "0.931" in text and "0.992" in text    # correlations


def test_committed_doc_and_json_consistent():
    text = DOC.read_text()
    data = json.loads(JSON.read_text())
    assert "not evidence about real aptamers" in text
    assert BANNED.search(text) is None
    # a representative cell from the JSON appears in the doc table
    k8 = data["power"]["noise_0"]["8"]
    assert f"{k8:.3f}" in text
    # grid is fully bounded in [0, 1]
    allvals = [v for row in data["power"].values() for v in row.values()]
    assert all(0.0 <= v <= 1.0 for v in allvals)
    assert data["correlations"]["CAP"] == 0.931
