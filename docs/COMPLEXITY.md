# Numerical and computational analysis

> Label-free diagnostic. This does not show that any scoring method predicts function.

All timings are wall-clock on one machine for the label-free scoring pipeline `pipeline.score_all_candidates` (fold every terminal candidate by both methods). Serial, in-memory cache cleared before each run unless stated.

## Runtime vs sequence length

| n | candidates | seconds |
|---|---|---|
| 20 | 20 | 0.073 |
| 30 | 135 | 0.488 |
| 40 | 350 | 1.267 |
| 50 | 665 | 2.454 |
| 60 | 1080 | 4.278 |
| 70 | 1595 | 6.810 |
| 80 | 2210 | 9.509 |

Power-law fits (log-log least squares): time ~ n^**3.44** and time ~ candidates^**1.03**. This is consistent with Theta(n^2) candidates, each folded in O(len^3) (the analysis in docs/MATH.md, P6); the measured length exponent sits between the candidate-count growth (n^2) and the naive n^5 bound because most candidates are short substrings.

## Fold cache and multiprocessing

At n=80: serial 9.84s; 4 workers 3.41s (2.89x); on-disk cache cold 11.13s, warm 0.74s (15.14x). Parallel and cached results are byte-identical to serial (tests/test_performance.py).

## Numerical stability

- Long sequence (n=300): partition function stays finite via `exp_params_rescale`; bpp row-sum max = 0.990146 (<= 1 + 1e-6), ensemble free energy -44.78 kcal/mol, no NaN/Inf. OK = True.
- float32 vs float64 D on a 60-nt candidate differ by 1.42e-09 (D is computed in float64; float32 would be adequate but is not used).
- Normalization ties: an all-equal D set maps to all-zero D_norm with no divide-by-zero (`select.normalize_axes`). OK = True.

## Hotspots (cProfile, cumulative, n=70)

```
396780 function calls (396753 primitive calls) in 6.758 seconds

   Ordered by: cumulative time
   List reduced from 291 to 10 due to restriction <10>

   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.003    0.003    6.758    6.758 /Users/jigur/Desktop/samvar_isef/src/aptrunc/pipeline.py:42(score_all_candidates)
     1596    0.046    0.000    6.596    0.004 /Users/jigur/Desktop/samvar_isef/src/aptrunc/fold.py:104(fold)
     1595    0.005    0.000    6.592    0.004 /Users/jigur/Desktop/samvar_isef/src/aptrunc/pipeline.py:36(_fold_one)
     1596    0.001    0.000    5.201    0.003 /Users/jigur/Desktop/samvar_isef/src/aptrunc/fold.py:74(_load_params)
     1596    0.001    0.000    5.199    0.003 /Users/jigur/Desktop/samvar_isef/.venv/lib/python3.13/site-packages/RNA/RNA.py:3030(params_load_DNA_Mathews2004)
     1596    5.199    0.003    5.199    0.003 {built-in method RNA._RNA.params_load_DNA_Mathews2004}
     1596    0.000    0.000    0.688    0.000 /Users/jigur/Desktop/samvar_isef/.venv/lib/python3.13/site-packages/RNA/RNA.py:14696(pf)
     1596    0.688    0.000    0.688    0.000 {built-in method RNA._RNA.fold_compound_pf}
     1596    0.001    0.000    0.434    0.000 /Users/jigur/Desktop/samvar_isef/.venv/lib/python3.13/site-packages/RNA/RNA.py:14438(mfe)
     1596    0.433    0.000    0.433    0.000 {built-in method RNA._RNA.fold_compound_mfe}
```

The dominant cost is ViennaRNA folding (MFE + partition function, C code). On the Python side, `_positional_entropy` was an O(n^2) per-position loop called on every fold; Task 3 vectorized it (byte-identical pipeline outputs: the `make verify` CSV hashes are unchanged), removing that overhead.

Regenerate with `python -c "from aptrunc import complexity; complexity.generate_report()"`.
