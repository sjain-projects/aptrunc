"""Phase A4 tests: the staging worksheet for proposing new parents (label-blind)."""
import re
import subprocess
import sys
from pathlib import Path

from aptrunc import ut_worksheet as uw

ROOT = Path(__file__).resolve().parents[1]
CLEAN = ROOT / "data" / "ut" / "ut_aptamers_clean.csv"
LEADS = ROOT / "data" / "ut" / "ut_leads.csv"
PARENTS = ROOT / "data" / "parents.csv"
EXAMPLE = ROOT / "data" / "staging" / "example_filled_worksheet.csv"
DOC = ROOT / "docs" / "ADDING_PARENTS.md"
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)

HEADER = "parent_id,name,kind,parent_sequence,source_doi,variant_id,start,end,notes\n"


def _write(tmp, text):
    p = tmp / "ws.csv"
    p.write_text(HEADER + text)
    return p


def test_write_worksheet_is_label_blind(tmp_path):
    out = tmp_path / "ws.csv"
    summary = uw.write_worksheet(str(out), str(CLEAN), str(LEADS), top=3)
    assert summary["seeded_rows"] > 0
    header = out.read_text().splitlines()[0].lower()
    assert not any(tok in header for tok in uw.AFFINITY_TOKENS)
    assert "parent_sequence" in header and "start" in header and "end" in header


def test_blank_template_fails_check(tmp_path):
    out = tmp_path / "ws.csv"
    uw.write_worksheet(str(out), str(CLEAN), str(LEADS), top=2)
    rep = uw.check_worksheet(str(out), str(PARENTS))
    assert rep["ok"] is False
    assert any("empty parent_id" in e for e in rep["errors"])


def test_committed_filled_example_passes():
    rep = uw.check_worksheet(str(EXAMPLE), str(PARENTS))
    assert rep["ok"] is True, rep["errors"]
    assert rep["n_rows"] == 3


def test_check_rejects_affinity_column(tmp_path):
    p = tmp_path / "ws.csv"
    p.write_text(
        "parent_id,name,kind,parent_sequence,source_doi,variant_id,start,end,notes,Kd_nM\n"
        "P1,p,DNA,ACGTACGTACGTACGTACGT,doi,P1_v1,1,20,,12.5\n"
    )
    rep = uw.check_worksheet(str(p), str(PARENTS))
    assert rep["ok"] is False
    assert any("forbidden affinity column" in e for e in rep["errors"])


def test_check_flags_bad_rows(tmp_path):
    p = _write(
        tmp_path,
        "P1,p,XNA,ACGTACGTACGTACGTACGT,doi,P1_v1,1,20,\n"        # bad kind
        "P2,p,DNA,ACGUACGUACGUACGUACGU,doi,P2_v1,1,20,\n"        # U in DNA (mixed)
        "P3,p,DNA,ACGTACGTACGTACGTACGT,doi,P3_v1,5,99,\n"        # end > len
        "P4,p,DNA,ACGTACGTACGTACGTACGT,doi,P4_v1,1,10,\n"        # len < min_length 15
    )
    rep = uw.check_worksheet(str(p), str(PARENTS))
    assert rep["ok"] is False
    joined = " | ".join(rep["errors"])
    assert "kind must be DNA or RNA" in joined
    assert "illegal DNA chars" in joined
    assert "start <= end <= len" in joined
    assert "min_length" in joined


def test_check_flags_duplicate_of_frozen_parent(tmp_path):
    p = _write(tmp_path, "CAP,dup,DNA,ACGTACGTACGTACGTACGT,doi,CAP_v1,1,20,\n")
    rep = uw.check_worksheet(str(p), str(PARENTS))
    assert rep["ok"] is False
    assert any("already in" in e for e in rep["errors"])


def test_cli_check_exit_codes(tmp_path):
    good = subprocess.run(
        [sys.executable, "-m", "aptrunc.cli", "ut-check-worksheet",
         "--worksheet", str(EXAMPLE)],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    assert good.returncode == 0, good.stderr
    bad = _write(tmp_path, "P1,p,DNA,ACGTACGTACGTACGTACGT,doi,P1_v1,1,5,\n")  # too short
    r = subprocess.run(
        [sys.executable, "-m", "aptrunc.cli", "ut-check-worksheet",
         "--worksheet", str(bad)],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    assert r.returncode == 1


def test_committed_doc_and_example_clean():
    assert BANNED.search(DOC.read_text()) is None
    assert "do not show that a shortened aptamer binds" in DOC.read_text()
    header = EXAMPLE.read_text().splitlines()[0].lower()
    assert not any(tok in header for tok in uw.AFFINITY_TOKENS)
