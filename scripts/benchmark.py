#!/usr/bin/env python3
"""Task 4 benchmark: fold all terminal deletions of a ~100-nt parent (KAN, 98 nt)
serial vs parallel, cold vs warm on-disk cache. Writes docs/PERFORMANCE.md.
Run: MPLBACKEND=Agg <venv>/bin/python3 scripts/benchmark.py
"""
import csv
import os
import tempfile
import time
from pathlib import Path

from aptrunc.config import load_config
from aptrunc import pipeline
from aptrunc.fold import clear_cache

ROOT = Path(__file__).resolve().parents[1]


def _kan_seq():
    for r in csv.DictReader(open(ROOT / "data" / "parents.csv")):
        if r["parent_id"] == "KAN":
            return r["sequence"].strip().upper()
    raise KeyError("KAN")


def _timed(seq, cfg, **kw):
    clear_cache()  # clear in-memory cache so each timing is comparable
    t = time.time()
    _, cand = pipeline.score_all_candidates(cfg, seq, **kw)
    return time.time() - t, len(cand)


def main():
    cfg = load_config(ROOT / "config.yaml")
    seq = _kan_seq()
    cpu = os.cpu_count() or 1
    workers = min(4, cpu)

    serial, n = _timed(seq, cfg, n_workers=1)
    par, _ = _timed(seq, cfg, n_workers=workers)
    with tempfile.TemporaryDirectory() as d:
        cold, _ = _timed(seq, cfg, n_workers=1, cache_dir=d)   # computes + writes disk
        warm, _ = _timed(seq, cfg, n_workers=1, cache_dir=d)   # memory cleared -> reads disk

    speedup = serial / par if par else float("nan")
    warm_speedup = serial / warm if warm else float("nan")
    doc = f"""# Performance

Parent: KAN (98 nt), all {n} terminal-deletion candidates (min_length 15).
Machine: {cpu} CPUs; parallel run used {workers} workers. Times are wall-clock
seconds for `pipeline.score_all_candidates` (fold + score every candidate).

| configuration | time (s) | speedup vs serial |
|---|---|---|
| serial (n_workers=1) | {serial:.1f} | 1.00x |
| parallel (n_workers={workers}) | {par:.1f} | {speedup:.2f}x |
| cold on-disk cache (serial, writes) | {cold:.1f} | {serial / cold:.2f}x |
| warm on-disk cache (serial, reads) | {warm:.1f} | {warm_speedup:.2f}x |

Notes:
- Parallel folding is byte-identical to serial (tested in tests/test_performance.py);
  the only difference is wall-clock time.
- The on-disk cache is keyed on (sequence, alphabet, parameter set, temperature,
  salt, ViennaRNA version), so a warm cache skips recomputation on reruns and across
  processes. The cold run pays compute + write; the warm run only reads.
- Default config is n_workers=1 (serial) for reproducibility and zero overhead on
  small parents; raise it for large batches.
"""
    (ROOT / "docs").mkdir(exist_ok=True)
    (ROOT / "docs" / "PERFORMANCE.md").write_text(doc)
    print(doc)


if __name__ == "__main__":
    main()
