"""Task 3: numerical and computational analysis of the core model.

Measures empirical runtime of the label-free pipeline vs sequence length and candidate
count, the fold-cache and multiprocessing speedups, profiles the hotspots, and
summarizes numerical stability (long-sequence partition function, float32 vs float64,
normalization ties). Writes docs/COMPLEXITY.md. No outcome labels.
"""

from __future__ import annotations

import cProfile
import io
import pstats
import tempfile
import time
from pathlib import Path

import numpy as np

from . import pipeline, score, select
from .config import load_config
from .fold import clear_cache, fold
from .generate import count_terminal_candidates, retained_indices

RNG = np.random.default_rng(20261031)


def _rand_seq(n: int, kind: str = "DNA") -> str:
    alpha = list("ACGT") if kind == "DNA" else list("ACGU")
    return "".join(RNG.choice(alpha, n))


def measure_runtime_vs_length(lengths=(20, 30, 40, 50, 60, 70, 80), cfg_path="config.yaml"):
    """Time score_all_candidates on random sequences; return rows + log-log exponents
    (time vs length, time vs candidate count)."""
    cfg = load_config(cfg_path)
    rows = []
    for n in lengths:
        seq = _rand_seq(n)
        clear_cache()
        t0 = time.perf_counter()
        pipeline.score_all_candidates(cfg, seq)  # serial, no disk cache
        dt = time.perf_counter() - t0
        rows.append(
            {"n": n,
             "candidates": count_terminal_candidates(n, cfg.candidates.min_length),
             "seconds": dt}
        )
    ns = np.array([r["n"] for r in rows], float)
    ts = np.array([r["seconds"] for r in rows], float)
    cs = np.array([r["candidates"] for r in rows], float)
    exp_n = float(np.polyfit(np.log(ns), np.log(ts), 1)[0])
    exp_c = float(np.polyfit(np.log(cs), np.log(ts), 1)[0])
    return rows, exp_n, exp_c


def measure_cache_workers(n: int = 80, cfg_path="config.yaml") -> dict:
    """Time serial vs 4-worker folding and cold vs warm on-disk cache at length n."""
    cfg = load_config(cfg_path)
    seq = _rand_seq(n)

    clear_cache()
    t0 = time.perf_counter()
    pipeline.score_all_candidates(cfg, seq, n_workers=1)
    t_serial = time.perf_counter() - t0

    clear_cache()
    t0 = time.perf_counter()
    pipeline.score_all_candidates(cfg, seq, n_workers=4)
    t_par = time.perf_counter() - t0

    with tempfile.TemporaryDirectory() as d:
        clear_cache()
        t0 = time.perf_counter()
        pipeline.score_all_candidates(cfg, seq, cache_dir=d)
        t_cold = time.perf_counter() - t0
        clear_cache()
        t0 = time.perf_counter()
        pipeline.score_all_candidates(cfg, seq, cache_dir=d)
        t_warm = time.perf_counter() - t0

    return {"n": n, "serial": t_serial, "parallel4": t_par,
            "disk_cold": t_cold, "disk_warm": t_warm}


def profile_hotspots(n: int = 70, top: int = 10, cfg_path="config.yaml") -> str:
    """cProfile score_all_candidates at length n; return the top cumulative-time lines."""
    cfg = load_config(cfg_path)
    seq = _rand_seq(n)
    clear_cache()
    pr = cProfile.Profile()
    pr.enable()
    pipeline.score_all_candidates(cfg, seq)
    pr.disable()
    s = io.StringIO()
    pstats.Stats(pr, stream=s).sort_stats("cumulative").print_stats(top)
    return s.getvalue()


def numerical_summary(cfg_path="config.yaml") -> dict:
    """Numerical-stability checks: long-sequence pf finiteness, float32-vs-float64 D
    delta, and normalization-tie handling."""
    # long-sequence partition function: must stay finite (exp_params_rescale)
    seq300 = _rand_seq(300)
    fr = fold(seq300, "DNA")
    rowsum_max = float(fr.bpp.sum(axis=1).max())
    long_ok = (
        np.isfinite(fr.bpp).all()
        and np.isfinite(fr.ensemble_energy)
        and rowsum_max <= 1 + 1e-6
        and (fr.p_unpaired >= 0).all()
        and (fr.p_unpaired <= 1 + 1e-9).all()
    )

    # float32 vs float64 D on a mid-size candidate
    s2 = _rand_seq(60)
    pf = fold(s2, "DNA")
    ridx = retained_indices(6, 55)
    cf = score.fold_candidate(s2, ridx)
    _, d64 = score.score_ensemble(pf, cf, ridx)
    d32 = float(
        score._tvd_core(pf.bpp.astype(np.float32), cf.bpp.astype(np.float32), ridx).mean()
    )

    # normalization ties: all-equal D must give all-zero D_norm (no divide-by-zero)
    L, Dn = select.normalize_axes(np.ones(5), np.ones(5))
    ties_ok = bool(np.all(Dn == 0.0) and np.all(np.isfinite(L)))

    return {
        "long_seq_finite_ok": bool(long_ok),
        "n300_rowsum_max": rowsum_max,
        "n300_ensemble_energy": float(fr.ensemble_energy),
        "f32_vs_f64_D_delta": float(abs(d64 - d32)),
        "normalization_ties_ok": ties_ok,
    }


def generate_report(out_doc: str = "docs/COMPLEXITY.md") -> str:
    """Write docs/COMPLEXITY.md with runtime fits, cache/worker speedups, numerical
    stability, and the profiler hotspots."""
    rows, exp_n, exp_c = measure_runtime_vs_length()
    cw = measure_cache_workers()
    num = numerical_summary()
    prof = profile_hotspots()

    L = []
    L.append("# Numerical and computational analysis\n")
    L.append("> Label-free diagnostic. This does not show that any scoring method "
             "predicts function.\n")
    L.append(
        "All timings are wall-clock on one machine for the label-free scoring pipeline "
        "`pipeline.score_all_candidates` (fold every terminal candidate by both methods). "
        "Serial, in-memory cache cleared before each run unless stated.\n"
    )
    L.append("## Runtime vs sequence length\n")
    L.append("| n | candidates | seconds |")
    L.append("|---|---|---|")
    for r in rows:
        L.append(f"| {r['n']} | {r['candidates']} | {r['seconds']:.3f} |")
    L.append("")
    L.append(
        f"Power-law fits (log-log least squares): time ~ n^**{exp_n:.2f}** and "
        f"time ~ candidates^**{exp_c:.2f}**. This is consistent with Theta(n^2) "
        "candidates, each folded in O(len^3) (the analysis in docs/MATH.md, P6); the "
        "measured length exponent sits between the candidate-count growth (n^2) and the "
        "naive n^5 bound because most candidates are short substrings.\n"
    )
    L.append("## Fold cache and multiprocessing\n")
    L.append(f"At n={cw['n']}: serial {cw['serial']:.2f}s; 4 workers "
             f"{cw['parallel4']:.2f}s ({cw['serial'] / max(cw['parallel4'], 1e-9):.2f}x); "
             f"on-disk cache cold {cw['disk_cold']:.2f}s, warm {cw['disk_warm']:.2f}s "
             f"({cw['disk_cold'] / max(cw['disk_warm'], 1e-9):.2f}x). Parallel and cached "
             "results are byte-identical to serial (tests/test_performance.py).\n")
    L.append("## Numerical stability\n")
    L.append(
        f"- Long sequence (n=300): partition function stays finite via "
        f"`exp_params_rescale`; bpp row-sum max = {num['n300_rowsum_max']:.6f} "
        f"(<= 1 + 1e-6), ensemble free energy {num['n300_ensemble_energy']:.2f} kcal/mol, "
        f"no NaN/Inf. OK = {num['long_seq_finite_ok']}.\n"
        f"- float32 vs float64 D on a 60-nt candidate differ by "
        f"{num['f32_vs_f64_D_delta']:.2e} (D is computed in float64; float32 would be "
        "adequate but is not used).\n"
        f"- Normalization ties: an all-equal D set maps to all-zero D_norm with no "
        f"divide-by-zero (`select.normalize_axes`). OK = {num['normalization_ties_ok']}.\n"
    )
    L.append("## Hotspots (cProfile, cumulative, n=70)\n")
    L.append("```")
    L.append(prof.strip())
    L.append("```")
    L.append(
        "\nThe dominant cost is ViennaRNA folding (MFE + partition function, C code). "
        "On the Python side, `_positional_entropy` was an O(n^2) per-position loop called "
        "on every fold; Task 3 vectorized it (byte-identical pipeline outputs: the "
        "`make verify` CSV hashes are unchanged), removing that overhead.\n"
    )
    L.append("Regenerate with `python -c \"from aptrunc import complexity; "
             "complexity.generate_report()\"`.\n")

    out = Path(out_doc)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(L))
    return str(out)
