"""Item 5: figures. Generated on the toy (fast); checks files exist, are
non-empty, captions have no banned words. figures_eval is gated + synthetic."""
import re
from pathlib import Path

import pytest

from aptrunc.config import load_config
from aptrunc import figures, figures_eval

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAA"
BANNED = re.compile(
    r"preserve[sd]?\s+structure|structure\s+preserved|confirmed\s+binding|"
    r"binding\s+confirmed|revolutionary|\bdiscovery\b|novel\s+framework|"
    r"outperform|no\s+existing\s+method", re.IGNORECASE)


def test_parent_figures_exist_and_captions_clean(tmp_path):
    cfg = load_config(ROOT / "config.yaml")
    res = figures.generate_parent_figures(TOY, "toy", "TOY_DNA", "DNA", cfg, tmp_path)
    assert len(res["stems"]) >= 6
    for stem in res["stems"]:
        for ext in ("png", "svg", "md"):
            p = tmp_path / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 0, f"missing/empty {p.name}"
        caption = (tmp_path / f"{stem}.md").read_text()
        assert not BANNED.search(caption), f"banned word in {stem}.md"


def test_figures_eval_synthetic(tmp_path):
    data = {
        "ranks": [1, 2, 3, 4], "ratios": [0.2, 1.0, 2.5, 5.0], "labels": [1, 1, 0, 0],
        "conc_names": ["CAP", "BP60"], "conc_values": [0.8, 0.7],
        "conc_cis": [(0.6, 0.95), (0.5, 0.9)],
        "thresholds": [1.5, 2.0, 3.0], "ens_by_thr": [0.7, 0.8, 0.75],
        "mfe_by_thr": [0.6, 0.65, 0.7],
    }
    written = figures_eval.generate_eval_figures(tmp_path, data, synthetic=True)
    assert len(written) == 3
    for fn in written:
        assert (tmp_path / fn).stat().st_size > 0


def test_figures_eval_gated_when_unfrozen(tmp_path):
    data = {"ranks": [1], "ratios": [1.0], "labels": [1], "conc_names": ["X"],
            "conc_values": [0.5], "conc_cis": [(0.3, 0.7)], "thresholds": [2.0],
            "ens_by_thr": [0.5], "mfe_by_thr": [0.5]}
    with pytest.raises(RuntimeError, match="gated"):
        figures_eval.generate_eval_figures(tmp_path, data, synthetic=False,
                                           prereg_path=str(ROOT / "PREREG.md"))
