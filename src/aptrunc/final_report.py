"""Item 13: the full real-evaluation report generator, GATED on a frozen PREREG.

Produces the headline verdict (CONTEXT Section J), per-parent metrics, the paired
ensemble-minus-MFE aggregate with a bootstrap CI and small-n warning, a
success-ratio sensitivity table, and the MFE-selection-bias disclosure. Refuses to
run on real outcome labels until PREREG.md is frozen; tested only on synthetic data.
"""

from __future__ import annotations

import copy
import html

import numpy as np

from .evaluate import (
    evaluate_parent,
    aggregate_paired,
    decide_verdict,
    is_prereg_frozen,
    MFE_BIAS_DISCLOSURE,
    small_n_warning,
)


def _finite_mean(vals):
    vals = [v for v in vals if np.isfinite(v)]
    return float(np.mean(vals)) if vals else float("nan")


def _sensitivity(parents, cfg):
    """Per-threshold mean ensemble/MFE primary metric over parents."""
    metric = cfg.evaluation.primary_metric
    thresholds = [cfg.evaluation.success_ratio] + list(
        cfg.evaluation.success_ratio_sensitivity
    )
    out = []
    for thr in thresholds:
        c = copy.deepcopy(cfg)
        c.evaluation.success_ratio = thr
        per = [
            evaluate_parent(
                p["seq"], p["variants"], c, name=p["name"], parent_id=p["pid"]
            )
            for p in parents
        ]
        ens = _finite_mean([r["methods"]["ensemble"][metric] for r in per])
        mfe = _finite_mean([r["methods"]["mfe"][metric] for r in per])
        out.append((thr, ens, mfe, decide_verdict(per, metric)))
    return out


def build_final_eval_report(
    parents, cfg, synthetic: bool = False, prereg_path="PREREG.md"
) -> str:
    if not synthetic and not is_prereg_frozen(prereg_path):
        raise RuntimeError(
            "final evaluation is gated: PREREG.md is not frozen (CONTEXT 7.8, H4). "
            "Freeze it first, or pass synthetic=True for development/testing only."
        )

    metric = cfg.evaluation.primary_metric
    per = [
        evaluate_parent(
            p["seq"], p["variants"], cfg, name=p["name"], parent_id=p["pid"]
        )
        for p in parents
    ]
    verdict = decide_verdict(per, metric)
    agg = aggregate_paired(per, metric, cfg)
    warn = small_n_warning(agg["n_parents"], cfg.evaluation.small_n_warning_below)

    rows = []
    for r in per:
        e = r["methods"]["ensemble"][metric]
        m = r["methods"]["mfe"][metric]
        rows.append(
            f"<tr><td>{html.escape(r['parent_id'])}</td>"
            f"<td>{e:.3f}</td><td>{m:.3f}</td></tr>"
        )
    sens = _sensitivity(parents, cfg)
    sens_rows = "".join(
        f"<tr><td>{thr}</td><td>{ens:.3f}</td><td>{mfe:.3f}</td>"
        f"<td>{html.escape(v)}</td></tr>"
        for thr, ens, mfe, v in sens
    )

    banner = ("" if synthetic else "") + (
        "<div class='note'><b>SYNTHETIC / TEST DATA.</b> Not a real result.</div>"
        if synthetic
        else ""
    )

    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"/>
<title>aptrunc final evaluation</title><style>
 body{{font-family:system-ui,Arial;max-width:900px;margin:1.5rem auto;padding:0 1rem}}
 table{{border-collapse:collapse;margin:.5rem 0}} th,td{{border:1px solid #ccc;padding:.3rem .6rem;text-align:center}}
 .note{{background:#fff8e1;border-left:4px solid #f0ad4e;padding:.6rem .9rem;margin:1rem 0}}
 .warn{{background:#fdecea;border-left:4px solid #d9534f;padding:.6rem .9rem}}
</style></head><body>
<h1>aptrunc — final evaluation (primary metric: {html.escape(metric)})</h1>
{banner}
<h2>Verdict (Section J): {html.escape(verdict)}</h2>
<div class="note">{html.escape(MFE_BIAS_DISCLOSURE)}</div>
{f'<div class="warn">{html.escape(warn)}</div>' if warn else ''}
<h2>Per-parent {html.escape(metric)}</h2>
<table><tr><th>parent</th><th>ensemble</th><th>MFE</th></tr>{''.join(rows)}</table>
<h2>Paired aggregate (ensemble - MFE)</h2>
<p>n parents = {agg['n_parents']}; mean paired difference = {agg['mean_paired_diff']:.3f};
bootstrap CI = [{agg['bootstrap_ci'][0]:.3f}, {agg['bootstrap_ci'][1]:.3f}]
(resamples = {cfg.evaluation.bootstrap_resamples}, seed = {cfg.seed}).</p>
<h2>Success-ratio sensitivity</h2>
<table><tr><th>threshold</th><th>ensemble mean</th><th>MFE mean</th><th>verdict</th></tr>
{sens_rows}</table>
<p style="color:#555;font-size:.9rem">Predicted disruption only; does not demonstrate
binding. A null result (ensemble ~ MFE) is a valid outcome.</p>
</body></html>"""
