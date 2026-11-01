"""Phase C6 tests: batch pipeline over a FASTA."""
import json
import subprocess
import sys
from pathlib import Path

from aptrunc import batch
from aptrunc.config import load_config

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
FASTA = str(ROOT / "examples" / "batch_example.fasta")


def test_parse_fasta_multiline(tmp_path):
    p = tmp_path / "x.fasta"
    p.write_text(">a\nACGT\nACGT\n>b desc here\nGGGG\n")
    recs = batch.parse_fasta(str(p))
    assert recs == [("a", "ACGTACGT"), ("b", "GGGG")]  # id is first token of header


def test_infer_kind():
    assert batch.infer_kind("ACGU") == "RNA"
    assert batch.infer_kind("ACGT") == "DNA"
    assert batch.infer_kind("ACGACG", default="DNA") == "DNA"


def test_run_batch_on_example(tmp_path):
    cfg = load_config(CONFIG)
    summary = batch.run_batch(FASTA, cfg, CONFIG, outdir=str(tmp_path))
    assert summary["n_scored"] == 3 and summary["n_errors"] == 0
    assert (tmp_path / "batch_summary.csv").exists()
    assert (tmp_path / "batch_summary.json").exists()
    kinds = {r["kind"] for r in summary["results"]}
    assert kinds == {"DNA", "RNA"}
    for r in summary["results"]:
        assert {"leading_start", "leading_end", "knee_prominence",
                "applicability"} <= set(r)
    # label-free output
    blob = json.dumps(summary).lower()
    assert "kd" not in blob and "affinity" not in blob


def test_run_batch_records_errors(tmp_path):
    p = tmp_path / "bad.fasta"
    p.write_text(">good\nAAAAGGGGGAAACCCCCAAAATTTTT\n"
                 ">illegal\nACGTXACGTACGTACGTACGT\n"
                 ">tooshort\nACGT\n")
    cfg = load_config(CONFIG)
    summary = batch.run_batch(str(p), cfg, CONFIG, outdir=str(tmp_path / "o"))
    assert summary["n_scored"] == 1
    ids = {e["id"] for e in summary["errors"]}
    assert ids == {"illegal", "tooshort"}


def test_cli_batch(tmp_path):
    r = subprocess.run(
        [sys.executable, "-m", "aptrunc.cli", "batch", "--fasta", FASTA,
         "--out", str(tmp_path), "--quiet"],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    out = json.loads(r.stdout)
    assert out["n_scored"] == 3
