"""Phase C5 tests: `aptrunc plan` (wet-lab plan + frozen predictions).

build_plan is exercised on a short toy; the committed CAP/BP60 examples and the generic
protocol are checked for content, the frozen prediction record, and no overclaim. Nothing
here reads an affinity value.
"""
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

from aptrunc import plan
from aptrunc.config import config_hash, load_config
from aptrunc.generate import retained_indices

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
PROTOCOL = ROOT / "docs" / "WETLAB_PROTOCOL.md"
CAP_PRED = ROOT / "docs" / "plans" / "CAP" / "predictions.json"
BP60_PRED = ROOT / "docs" / "plans" / "BP60" / "predictions.json"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def _cfg():
    c = load_config(CONFIG)
    c.folding.kind_default = "DNA"
    return c


def test_build_plan_writes_label_free_artifacts(tmp_path):
    plan.build_plan(TOY, "toy", "TOY", "DNA", _cfg(), CONFIG, DIAG, tmp_path)
    for fn in ("plan.csv", "plan.md", "predictions.json"):
        assert (tmp_path / fn).exists()
    rows = list(csv.DictReader(open(tmp_path / "plan.csv")))
    assert rows and "sequence" in rows[0]
    assert all(set(r["sequence"]) <= set("ACGT") for r in rows)  # DNA subsequences
    pred = json.loads((tmp_path / "predictions.json").read_text())
    assert pred["predicted_ranking"] and "config_sha256" in pred and "seed" in pred
    assert "do not show that a shortened aptamer binds" in pred["disclaimer"]
    blob = json.dumps(pred).lower()
    assert "kd" not in blob and "affinity" not in blob


def test_plan_sequences_match_coordinates(tmp_path):
    plan.build_plan(TOY, "toy", "TOY", "DNA", _cfg(), CONFIG, DIAG, tmp_path)
    for r in csv.DictReader(open(tmp_path / "plan.csv")):
        expect = "".join(TOY[j] for j in retained_indices(int(r["start"]), int(r["end"])))
        assert r["sequence"] == expect


def test_predictions_json_is_deterministic(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    plan.build_plan(TOY, "toy", "TOY", "DNA", _cfg(), CONFIG, DIAG, a)
    plan.build_plan(TOY, "toy", "TOY", "DNA", _cfg(), CONFIG, DIAG, b)
    assert (a / "predictions.json").read_text() == (b / "predictions.json").read_text()


def test_committed_cap_bp60_examples():
    cap = json.loads(CAP_PRED.read_text())
    assert cap["parent_id"] == "CAP"
    assert cap["parent_applicability"] == "OK"           # G4 false positive corrected (Phase 1)
    assert cap["leading"]["start"] == 10 and cap["leading"]["end"] == 26
    assert cap["config_sha256"] == config_hash(CONFIG)   # provenance matches live config
    bp = json.loads(BP60_PRED.read_text())
    assert bp["parent_id"] == "BP60" and bp["predicted_ranking"]


def test_protocol_doc_is_honest_and_clean():
    text = PROTOCOL.read_text()
    assert "do not show that a shortened aptamer binds" in text
    assert "full-length parent" in text and "scrambled" in text   # controls
    assert "PREREG.md" in text
    assert BANNED.search(text) is None


def test_cli_plan_sequence(tmp_path):
    r = subprocess.run(
        [sys.executable, "-m", "aptrunc.cli", "plan", "--sequence", TOY,
         "--kind", "DNA", "--name", "TOY", "--out", str(tmp_path)],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "TOY" / "predictions.json").exists()
