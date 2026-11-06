"""Phase 3 - programmatic verification of the retrospective benchmark data.

Every terminal variant sequence must equal parent[start-1:end]; every fold-change must equal
Kd(variant)/Kd(parent); censored (no-binding) rows carry no Kd. All data are published and
retrospective; there are zero experimental results from us.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load():
    parents = {r["parent_id"]: r for r in
               csv.DictReader(open(ROOT / "data" / "parents.csv"))}
    variants = list(csv.DictReader(open(ROOT / "data" / "variants.csv")))
    return parents, variants


def test_every_terminal_variant_is_exact_substring():
    parents, variants = _load()
    checked = 0
    for v in variants:
        if v["terminal_contiguous"] == "True":
            pseq = parents[v["parent_id"]]["sequence"].strip().upper()
            s, e = int(v["start"]), int(v["end"])
            assert v["sequence"].strip().upper() == pseq[s - 1:e], v["variant_id"]
            assert int(v["length"]) == e - s + 1
            checked += 1
    assert checked == 38          # AChE 16 + CAP 10 + BP60 11 + KAN 1


def test_fold_change_recomputed():
    parents, variants = _load()
    for v in variants:
        if v["ratio_vs_parent"] and v["kd_value"]:
            pkd = float(parents[v["parent_id"]]["kd_value"])
            assert abs(float(v["kd_value"]) / pkd - float(v["ratio_vs_parent"])) < 1e-2


def test_censored_rows_have_no_kd():
    _, variants = _load()
    cens = [v for v in variants if v["censored_no_binding"] == "True"]
    assert len(cens) >= 4          # AChE 3 ND + BP60 BP25 NB
    for v in cens:
        assert v["kd_value"] == "" and v["ratio_vs_parent"] == ""


def test_ache_added_and_kan_figure_only_supporting():
    _, variants = _load()
    ache = [v for v in variants if v["parent_id"] == "ACHE"]
    assert len(ache) == 16 and all(v["terminal_contiguous"] == "True" for v in ache)
    kan_support = [v for v in variants if v["parent_id"] == "KAN"
                   and v["variant_type"] == "non_terminal_unmapped"]
    assert len(kan_support) == 6
    assert all(v["terminal_contiguous"] == "False" for v in kan_support)


def test_both_classes_present_for_auroc_parents():
    parents, variants = _load()
    for pid in ("ACHE", "CAP", "BP60"):
        term = [v for v in variants
                if v["parent_id"] == pid and v["terminal_contiguous"] == "True"]
        labels = set()
        for v in term:
            if v["censored_no_binding"] == "True":
                labels.add(0)
            else:
                labels.add(1 if float(v["ratio_vs_parent"]) <= 2.0 else 0)
        assert labels == {0, 1}, pid       # both functional and nonfunctional present


def test_bp34_is_contiguous():
    parents, variants = _load()
    bp34 = next(v for v in variants if v["variant_id"] == "BP34")
    pseq = parents["BP60"]["sequence"].strip().upper()
    assert bp34["terminal_contiguous"] == "True"
    assert bp34["sequence"].strip().upper() == pseq[int(bp34["start"]) - 1:int(bp34["end"])]
