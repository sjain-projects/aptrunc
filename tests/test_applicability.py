"""Phase C1 tests: the applicability check (`aptrunc check`).

Cheap, fold-free checks cover the G-quadruplex / length / complexity rules on the
benchmark parents and fixed examples; the entropy and disagreement rules are exercised
with an injected fold result so no enumeration is needed. The committed
docs/APPLICABILITY.md is checked for the disclaimer, the key verdicts, and no overclaim.
Nothing here reads an affinity value.
"""
import csv
import re
import types
from pathlib import Path

import numpy as np

from aptrunc import applicability as ap

ROOT = Path(__file__).resolve().parents[1]
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
DOC = ROOT / "docs" / "APPLICABILITY.md"
CONTROL = "ACGTCAGTCTGACTTGCAATCGGATCCAGTTACGATCGAT"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def _parent_seq(pid):
    for r in csv.DictReader(open(ROOT / "data" / "parents.csv")):
        if r["parent_id"] == pid:
            return r["sequence"].strip().upper(), r["kind"]
    raise KeyError(pid)


def test_g4_three_way_status():
    # thrombin two-tetrad G4 -> possible; varied control -> none (see test_g4.py for full set)
    assert ap.g4_status("GGTTGGTGTGGTTGG")["status"] == "possible G4, unconfirmed"
    assert ap.g4_status(CONTROL)["status"] == "no G4 motif"


def test_cheap_checks_benchmarks_and_examples():
    thr = ap.load_thresholds(DIAG)
    # CAP: the OLD G{2,} heuristic false-positived; corrected -> no G4 motif, no G4 flag
    cap, capk = _parent_seq("CAP")
    cres = ap.check(cap, capk, thr)
    assert cres["metrics"]["g4_status"] == "no G4 motif"
    assert not any(r["rule"].startswith("g4") for r in cres["rules_fired"])
    # BP60: genuinely G-rich 5' end -> possible G4 (soft CAUTION), not canonical
    bp, bpk = _parent_seq("BP60")
    bres = ap.check(bp, bpk, thr)
    assert bres["metrics"]["g4_status"] == "possible G4, unconfirmed"
    assert bres["metrics"]["canonical_g4"] is False
    # KAN has no G4 motif
    kseq, kkind = _parent_seq("KAN")
    assert ap.check(kseq, kkind, thr)["metrics"]["g4_status"] == "no G4 motif"
    # thrombin consensus: possible G4 + short + low complexity -> soft CAUTION (never excluded)
    thr_res = ap.check("GGTTGGTGTGGTTGG", "DNA", thr)
    assert thr_res["overall"] == "CAUTION"
    fired = {r["rule"] for r in thr_res["rules_fired"]}
    assert {"g4_possible", "short_length", "low_complexity"} <= fired
    # varied control in range -> OK
    assert ap.check(CONTROL, "DNA", thr)["overall"] == "OK"


def test_entropy_and_disagreement_rules_with_injected_fold():
    thr = ap.load_thresholds(DIAG)
    fake_pf = types.SimpleNamespace(positional_entropy=np.full(len(CONTROL), 2.0))
    res = ap.check(CONTROL, "DNA", thr, pf=fake_pf, headline=0.5)
    fired = {r["rule"] for r in res["rules_fired"]}
    assert "high_entropy" in fired and "high_disagreement" in fired
    assert res["overall"] == "CAUTION"      # no G4 -> caution, not unreliable


def test_thresholds_loaded_from_diagnostics():
    thr = ap.load_thresholds(DIAG)
    assert thr["min_length"] == 25 and thr["max_length"] == 150
    assert thr["low_complexity_distinct_3mers"] == 6
    # unknown keys are ignored; defaults fill any gaps
    assert set(ap.DEFAULTS) <= set(thr)


def test_committed_doc_has_disclaimer_verdicts_and_no_overclaim():
    text = DOC.read_text()
    assert "do not show that a shortened aptamer binds" in text
    assert "CAUTION" in text
    # the corrected G4 story: CAP is no longer flagged (the old heuristic was a false positive)
    assert "G4Hunter" in text
    assert "no G4 motif" in text
    assert BANNED.search(text) is None


def test_verdict_is_label_free():
    thr = ap.load_thresholds(DIAG)
    res = ap.check(CONTROL, "DNA", thr)
    blob = str(res).lower()
    assert "kd" not in blob and "affinity" not in blob
