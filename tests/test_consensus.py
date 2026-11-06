"""Phase C3 tests: consensus ranking across folding temperatures.

Function-level tests use a short toy sequence so folding across four temperatures stays
cheap; the CLI test confirms `--consensus` is opt-in (default `run` output is unchanged).
Nothing here reads an affinity value.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

from aptrunc import consensus
from aptrunc.config import load_config

ROOT = Path(__file__).resolve().parents[1]
CONFIG = str(ROOT / "config.yaml")
DOC = ROOT / "docs" / "CONSENSUS.md"
TOY = "AAAAGGGGGAAACCCCCAAAATTTTT"  # 26 nt DNA, cheap to fold at 4 temperatures
BANNED = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary",
                    re.IGNORECASE)


def _cfg():
    c = load_config(CONFIG)
    c.folding.kind_default = "DNA"
    return c


def test_consensus_structure_and_bounds():
    summary, df = consensus.consensus(_cfg(), TOY, "DNA")
    assert summary["single_condition_C"] == 37.0
    assert 37.0 in summary["temperatures_C"]
    assert 0.0 <= summary["shortlist_overlap_fraction"] <= 1.0
    assert -1.0 <= summary["spearman_consensus_vs_single"] <= 1.0
    assert 1 <= len(summary["consensus_shortlist"]) <= summary["shortlist_size"]
    for e in summary["consensus_shortlist"]:
        assert 0 <= e["in_top_conditions"] <= len(summary["temperatures_C"])
    # consensus_rank is a permutation 1..N; per-temperature D_norm columns present
    assert sorted(df["consensus_rank"]) == list(range(1, len(df) + 1))
    assert sum(c.startswith("D_norm_") for c in df.columns) == len(
        summary["temperatures_C"]
    )


def test_consensus_deterministic():
    a, _ = consensus.consensus(_cfg(), TOY, "DNA")
    b, _ = consensus.consensus(_cfg(), TOY, "DNA")
    assert a == b


def test_run_consensus_writes_label_free_files(tmp_path):
    cfg = _cfg()
    s = consensus.run_consensus(TOY, "toy", "TOY", cfg, tmp_path)
    assert (tmp_path / "consensus.json").exists()
    assert (tmp_path / "consensus_candidates.csv").exists()
    blob = json.dumps(s).lower()
    assert "kd" not in blob and "affinity" not in blob
    # the caller's cfg folding temperature is restored to the config default
    assert cfg.folding.temperature_C == 37.0


def test_cli_consensus_is_opt_in(tmp_path):
    base = [sys.executable, "-m", "aptrunc.cli", "run", "--sequence", TOY,
            "--kind", "DNA", "--name", "TOY", "--quiet", "--out", str(tmp_path)]
    r1 = subprocess.run(base, cwd=str(ROOT), capture_output=True, text=True)
    assert r1.returncode == 0, r1.stderr
    assert not (tmp_path / "TOY" / "consensus.json").exists()
    r2 = subprocess.run(base + ["--consensus"], cwd=str(ROOT),
                        capture_output=True, text=True)
    assert r2.returncode == 0, r2.stderr
    assert (tmp_path / "TOY" / "consensus.json").exists()


def test_committed_doc_ok():
    text = DOC.read_text()
    assert "do not show that a shortened aptamer binds" in text
    for pid in ("CAP", "BP60", "KAN"):
        assert pid in text
    assert BANNED.search(text) is None
