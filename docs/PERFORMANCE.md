# Performance

Parent: KAN (98 nt), all 3569 terminal-deletion candidates (min_length 15).
Machine: 12 CPUs; parallel run used 4 workers. Times are wall-clock
seconds for `pipeline.score_all_candidates` (fold + score every candidate).

| configuration | time (s) | speedup vs serial |
|---|---|---|
| serial (n_workers=1) | 19.9 | 1.00x |
| parallel (n_workers=4) | 6.9 | 2.91x |
| cold on-disk cache (serial, writes) | 22.8 | 0.88x |
| warm on-disk cache (serial, reads) | 2.0 | 9.98x |

Notes:
- Parallel folding is byte-identical to serial (tested in tests/test_performance.py);
  the only difference is wall-clock time.
- The on-disk cache is keyed on (sequence, alphabet, parameter set, temperature,
  salt, ViennaRNA version), so a warm cache skips recomputation on reruns and across
  processes. The cold run pays compute + write; the warm run only reads.
- Default config is n_workers=1 (serial) for reproducibility and zero overhead on
  small parents; raise it for large batches.
