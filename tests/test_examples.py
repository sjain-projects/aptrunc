"""Task 7: the shipped examples run end-to-end and the walkthrough is complete."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_quickstart_runs_end_to_end():
    r = subprocess.run(
        [sys.executable, str(ROOT / "examples" / "quickstart.py")],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert r.returncode == 0, r.stderr
    out = r.stdout
    assert "headline disagreement" in out
    assert "screen rank 1" in out
    assert "shows no binding" in out


def test_walkthrough_lists_the_core_commands():
    text = (ROOT / "examples" / "walkthrough.md").read_text()
    for cmd in ("aptrunc run", "aptrunc disagree", "aptrunc screen", "run_demo.sh",
                "quickstart.py"):
        assert cmd in text
    # label-free disclaimer present
    assert "does not show that any scoring method predicts function" in text
