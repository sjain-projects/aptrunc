"""Task 4: parallel folding and the on-disk cache are byte-identical to serial."""

from pathlib import Path

import numpy as np

from aptrunc.config import load_config
from aptrunc import pipeline
from aptrunc.fold import clear_cache

ROOT = Path(__file__).resolve().parents[1]
SEQ = "ACGTACGTACGTACGTACGTACGTACGTACGTACG"  # 35 nt -> ~230 candidates


def test_parallel_equals_serial():
    cfg = load_config(ROOT / "config.yaml")
    _, c1 = pipeline.score_all_candidates(cfg, SEQ, n_workers=1)
    _, c2 = pipeline.score_all_candidates(cfg, SEQ, n_workers=2)
    assert np.array_equal(c1["D_ensemble"].to_numpy(), c2["D_ensemble"].to_numpy())
    assert np.array_equal(c1["D_mfe"].to_numpy(), c2["D_mfe"].to_numpy())


def test_disk_cache_byte_identical(tmp_path):
    cfg = load_config(ROOT / "config.yaml")
    cache = str(tmp_path / "fc")
    clear_cache()  # cold memory -> disk is written
    _, cold = pipeline.score_all_candidates(cfg, SEQ, cache_dir=cache)  # writes disk
    assert any((tmp_path / "fc").glob("*.pkl"))
    clear_cache()  # drop memory cache
    _, warm = pipeline.score_all_candidates(cfg, SEQ, cache_dir=cache)  # reads disk
    assert np.array_equal(cold["D_ensemble"].to_numpy(), warm["D_ensemble"].to_numpy())
    assert np.array_equal(cold["D_mfe"].to_numpy(), warm["D_mfe"].to_numpy())
    # and cache path matches no-cache path
    clear_cache()
    _, plain = pipeline.score_all_candidates(cfg, SEQ)
    assert np.array_equal(cold["D_ensemble"].to_numpy(), plain["D_ensemble"].to_numpy())
