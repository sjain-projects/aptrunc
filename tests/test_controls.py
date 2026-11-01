"""M7 tests for the shuffled-sequence control (CONTEXT 5.7). Synthetic/toy only."""
from collections import Counter

import numpy as np

from aptrunc import controls
from aptrunc.config import load_config
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_mononucleotide_preserves_composition():
    rng = np.random.default_rng(1)
    seq = "AACCGGTTACGTACGTAAGG"
    sh = controls.mononucleotide_shuffle(seq, rng)
    assert len(sh) == len(seq)
    assert Counter(sh) == Counter(seq)


def test_dinucleotide_preserves_dinucleotide_counts():
    rng = np.random.default_rng(2)
    seq = "AAGGCCTTAGCTAGCTAGGCATAT"
    for _ in range(10):
        sh = controls.dinucleotide_shuffle(seq, rng)
        assert len(sh) == len(seq)
        assert controls._dinuc_counts(sh) == controls._dinuc_counts(seq)
        assert sh[0] == seq[0]   # Altschul-Erikson keeps the first base


def test_characterize_shuffles_runs_on_toy():
    cfg = load_config(ROOT / "config.yaml")
    toy = "AAAAGGGGGAAACCCCCAAAA"
    out = controls.characterize_shuffles(toy, cfg, n_shuffles=2, method="mononucleotide", seed=3)
    assert out["n_shuffles"] == 2
    assert len(out["knee_prominence_values"]) == 2
    assert np.isfinite(out["D_mean"])
    assert 0.0 <= out["knee_prominence_mean"]
