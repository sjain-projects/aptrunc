"""Task 2 tests: pair-information diagnostic (coordinates only, NO labels).

The headline requirement is the guard test(s) that FAIL if the loaders ever touch
the Kd / ratio / status columns of variants.csv (or the parent kd_value).
"""
from pathlib import Path

import pandas as pd
import pytest

from aptrunc import pair_information as pi
from aptrunc.config import load_config

ROOT = Path(__file__).resolve().parents[1]
CFG = str(ROOT / "config.yaml")
DATA = str(ROOT / "data")


def test_loaders_only_request_allowed_columns(monkeypatch):
    """Guard: both loaders must pass an explicit usecols that excludes every
    forbidden outcome column. Fails if a loader reads all columns (usecols=None)
    or lists any Kd/ratio/status column."""
    real = pd.read_csv
    seen = []

    def spy(*args, **kwargs):
        seen.append(kwargs.get("usecols"))
        return real(*args, **kwargs)

    monkeypatch.setattr(pd, "read_csv", spy)
    pi.load_variant_coords("CAP", DATA)
    pi.load_parent_seq("CAP", DATA)

    assert seen, "read_csv was never called"
    for usecols in seen:
        assert usecols is not None, "a loader read ALL columns (usecols=None)"
        cols = set(usecols)
        for bad in pi.FORBIDDEN_COLS:
            assert bad not in cols, f"loader requested forbidden column {bad!r}"


def test_forbidden_values_never_ingested(tmp_path):
    """Build data with the forbidden columns poisoned, and assert the poison
    never reaches any returned value (so those columns were not read)."""
    (tmp_path / "parents.csv").write_text(
        "parent_id,name,kind,length,sequence,kd_value,kd_sd,kd_unit,status,notes\n"
        "ZZ,Demo,DNA,20,ACGTACGTACGTACGTACGT,POISON,POISON,uM,POISON,n\n"
    )
    (tmp_path / "variants.csv").write_text(
        "parent_id,variant_id,start,end,length,sequence,variant_type,kd_value,"
        "kd_sd,kd_unit,ratio_vs_parent,censored_no_binding,peer_reviewed,"
        "source_doi,status,notes\n"
        "ZZ,V1,1,18,18,ACGTACGTACGTACGTAC,terminal,POISON,POISON,uM,POISON,"
        "POISON,True,doi,POISON,n\n"
        "ZZ,V2,3,20,18,GTACGTACGTACGTACGT,terminal,POISON,POISON,uM,POISON,"
        "POISON,True,doi,POISON,n\n"
    )
    coords = pi.load_variant_coords("ZZ", str(tmp_path))
    assert list(coords.columns) == ["variant_id", "start", "end"]
    assert not (coords.astype(str) == "POISON").any().any()

    seq, name, kind = pi.load_parent_seq("ZZ", str(tmp_path))
    assert "POISON" not in (seq + name + kind)


def test_variant_counts():
    assert len(pi.load_variant_coords("CAP", DATA)) == 10
    assert len(pi.load_variant_coords("BP60", DATA)) == 11


def test_differently_ordered_identical_and_reversed():
    same = pd.DataFrame(
        {"variant_id": ["a", "b", "c"], "D_ensemble": [0.1, 0.2, 0.3],
         "D_mfe": [0.1, 0.2, 0.3]}
    )
    assert pi.differently_ordered_pairs(same)["n_differently_ordered"] == 0

    rev = pd.DataFrame(
        {"variant_id": ["a", "b", "c"], "D_ensemble": [0.1, 0.2, 0.3],
         "D_mfe": [0.3, 0.2, 0.1]}
    )
    out = pi.differently_ordered_pairs(rev)
    assert out["n_pairs"] == 3
    assert out["n_differently_ordered"] == 3
    assert out["strict_opposite"] == 3 and out["one_side_tie"] == 0


def test_analyze_parent_has_no_outcome_columns_and_is_deterministic():
    cfg = load_config(CFG)
    r1 = pi.analyze_parent("CAP", cfg, DATA)
    r2 = pi.analyze_parent("CAP", cfg, DATA)
    cols = set(r1["scores"].columns)
    for bad in pi.FORBIDDEN_COLS:
        assert bad not in cols
    assert r1["n_variants"] == 10
    assert r1["pairs"] == r2["pairs"]
    assert r1["correlations"] == r2["correlations"]
    # length_only is a pure function of fraction deleted -> perfect Spearman
    assert r1["correlations"]["length_only"]["spearman"] == 1.0


def test_generate_report_writes_doc(tmp_path):
    out = tmp_path / "PAIR_INFORMATION.md"
    path = pi.generate_report(CFG, DATA, str(out))
    text = Path(path).read_text()
    assert "Label-free diagnostic" in text
    assert "differently-ordered" in text
    assert "CAP" in text and "BP60" in text
