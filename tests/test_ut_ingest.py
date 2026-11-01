"""Phase A1 tests: UTexas ingestion is label-blind and gated.

Workbook-dependent checks skip if the raw workbook is absent (e.g. CI); the tracked
clean CSV is used everywhere else so these run without the raw file.
"""
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from aptrunc import ut_ingest

ROOT = Path(__file__).resolve().parents[1]
CLEAN = ROOT / "data" / "ut" / "ut_aptamers_clean.csv"
WORKBOOK = ROOT / ut_ingest.WORKBOOK_PATH
AFFINITY_COLS = {"kd_nM", "affinity_text", "Kd (nM)", "Affinity", "kd", "affinity"}


def test_parse_sequence():
    assert ut_ingest.parse_sequence("5'GGGU")[0] == "GGGU"
    assert ut_ingest.parse_sequence("5'-ACGT-3'")[0] == "ACGT"
    assert ut_ingest.parse_sequence("  acgu ")[0] == "ACGU"
    s, mod, empty = ut_ingest.parse_sequence("ACGUXACGU")
    assert mod is True and empty is False
    s, mod, empty = ut_ingest.parse_sequence(None)
    assert empty is True
    s, mod, empty = ut_ingest.parse_sequence("None")
    assert empty is True


def test_censoring_flag():
    assert ut_ingest.censoring_flag("Kd~600µM") == "~"
    assert ut_ingest.censoring_flag("Kd<100µM") == "<"
    assert ut_ingest.censoring_flag("Kd>1 mM") == ">"
    assert ut_ingest.censoring_flag("Kd: 4.8 nM") == ""
    assert ut_ingest.censoring_flag("Kd≈5nM") == "~"
    assert ut_ingest.censoring_flag(None) == ""


def test_nucleic_kind():
    assert ut_ingest.nucleic_kind("ssDNA") == "DNA"
    assert ut_ingest.nucleic_kind("ssRNA") == "RNA"
    assert ut_ingest.nucleic_kind("2'-fluoro-RNA") == "RNA"
    assert ut_ingest.nucleic_kind("5-uracil-modified-DNA") == "DNA"


def test_md5_guard_rejects_wrong_file(tmp_path):
    bad = tmp_path / "not_the_workbook.xlsx"
    bad.write_bytes(b"definitely not the workbook")
    with pytest.raises(ValueError):
        ut_ingest.verify_md5(str(bad))
    # file_md5 is a plain hash
    assert len(ut_ingest.file_md5(str(bad))) == 32


def test_sealed_loader_refuses_when_unfrozen():
    with pytest.raises(RuntimeError):
        ut_ingest.load_sealed_affinities(
            prereg_path=str(ROOT / "PREREG.md"), config_path=str(ROOT / "config.yaml")
        )


def test_clean_csv_has_no_affinity_values():
    if not CLEAN.exists():
        pytest.skip("clean CSV not generated")
    df = pd.read_csv(CLEAN, dtype=str, keep_default_na=False)
    assert not (set(df.columns) & AFFINITY_COLS), "affinity column leaked into clean CSV"
    assert set(df["censoring"].unique()) <= {"", "<", ">", "~"}
    assert set(df["has_numeric_kd"].unique()) <= {"True", "False"}


def test_clean_csv_regression_counts():
    if not CLEAN.exists():
        pytest.skip("clean CSV not generated")
    df = pd.read_csv(CLEAN, dtype=str, keep_default_na=False)
    assert len(df) == 1902
    assert (df["is_mineable"] == "True").sum() == 940
    assert (df["has_numeric_kd"] == "True").sum() == 1112


def test_data_private_is_untracked():
    # HARD LIMIT 2: AptaDB (all rights reserved) must never be tracked
    out = subprocess.run(
        ["git", "ls-files", "data/private/"], cwd=str(ROOT),
        capture_output=True, text=True,
    )
    assert out.stdout.strip() == "", f"data/private is tracked: {out.stdout!r}"


def test_ingest_end_to_end_if_workbook_present(tmp_path):
    if not WORKBOOK.exists():
        pytest.skip("raw workbook absent")
    summary = ut_ingest.ingest(
        str(WORKBOOK),
        clean_path=str(tmp_path / "clean.csv"),
        sealed_path=str(tmp_path / "sealed.csv"),
        report_path=str(tmp_path / "report.md"),
    )
    assert summary["total_rows"] == 1902
    assert summary["md5_ok"] is True
    clean = pd.read_csv(tmp_path / "clean.csv", dtype=str, keep_default_na=False)
    assert not (set(clean.columns) & AFFINITY_COLS)
