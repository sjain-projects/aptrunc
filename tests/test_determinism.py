"""Item 6: the label-free run is deterministic (bit-identical CSVs across runs).
Fast check on the toy; the full CAP/BP60 check is scripts/verify.py."""
import hashlib
from pathlib import Path

from aptrunc.config import load_config
from aptrunc.cli import run_parent

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAA"


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def test_run_is_deterministic(tmp_path):
    cfg = load_config(ROOT / "config.yaml")
    run_parent(TOY, "toy", "A", cfg, str(ROOT / "config.yaml"), tmp_path / "a")
    run_parent(TOY, "toy", "B", cfg, str(ROOT / "config.yaml"), tmp_path / "b")
    for m in ("ensemble", "mfe"):
        for fn in (f"{m}_candidates.csv", f"{m}_frontier.csv"):
            assert _sha(tmp_path / "a" / fn) == _sha(tmp_path / "b" / fn), fn
