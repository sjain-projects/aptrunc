"""Item 12: data validator passes on the real data and fails on a corrupted copy.
The real data/ is never modified (H2); the corruption is applied to a temp copy."""
import shutil
from pathlib import Path

from aptrunc import validate_data

ROOT = Path(__file__).resolve().parents[1]


def test_validate_real_data_passes():
    ok, rows, caveats = validate_data.validate(ROOT / "data")
    assert ok, [r for r in rows if not r[1]]
    assert len(caveats) == 3


def test_corrupted_copy_fails(tmp_path):
    dst = tmp_path / "data"
    shutil.copytree(ROOT / "data", dst)
    # corrupt one CAP variant sequence so its slice no longer matches the parent
    v = (dst / "variants.csv").read_text().replace(
        "CAP,CAP_seq2,6,80,75,CACAGAGG", "CAP,CAP_seq2,6,80,75,TACAGAGG", 1)
    (dst / "variants.csv").write_text(v)
    ok, rows, _ = validate_data.validate(dst)
    assert not ok
    assert any("CAP_seq2 slice" in c and not passed for c, passed, _d in rows)
