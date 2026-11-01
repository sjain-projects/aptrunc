"""Item 5: evaluation figures that USE outcome labels (Kd ratios). Gated behind
is_prereg_frozen for real data; tested ONLY on synthetic data. These must never
be generated from real labels while PREREG.md is unfrozen (CONTEXT 7.8, H4).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from . import viz  # noqa: E402
from .evaluate import is_prereg_frozen  # noqa: E402


def predicted_rank_vs_ratio_fig(ranks, ratios, labels, success_ratio=2.0,
                                title="predicted rank vs Kd ratio"):
    fig, ax = plt.subplots(figsize=(6, 4))
    colors = [viz.ENSEMBLE_COLOR if y == 1 else viz.MFE_COLOR for y in labels]
    ax.scatter(ranks, ratios, c=colors, s=36, edgecolors="black", linewidths=0.4)
    ax.axhline(success_ratio, ls="--", c="gray", label=f"success threshold {success_ratio}")
    ax.set_yscale("log")
    ax.set_xlabel("predicted rank (1 = best)", fontsize=12)
    ax.set_ylabel("Kd ratio (variant / parent)", fontsize=12)
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=8)
    fig.tight_layout()
    return fig


def concordance_bars_fig(names, values, cis):
    x = np.arange(len(names))
    lo = [v - c[0] for v, c in zip(values, cis)]
    hi = [c[1] - v for v, c in zip(values, cis)]
    fig, ax = plt.subplots(figsize=(1.3 * len(names) + 2, 4))
    ax.bar(x, values, color=viz.ENSEMBLE_COLOR, yerr=[lo, hi], capsize=4)
    ax.axhline(0.5, ls="--", c="gray", label="chance (0.5)")
    ax.set_xticks(x)
    ax.set_xticklabels(names)
    ax.set_ylabel("pairwise concordance", fontsize=12)
    ax.set_ylim(0, 1)
    ax.set_title("Concordance with bootstrap intervals", fontsize=11)
    ax.legend(fontsize=8)
    fig.tight_layout()
    return fig


def threshold_sensitivity_fig(thresholds, ensemble_vals, mfe_vals):
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(thresholds, ensemble_vals, "o-", color=viz.ENSEMBLE_COLOR, label="ensemble")
    ax.plot(thresholds, mfe_vals, "s-", color=viz.MFE_COLOR, label="MFE")
    ax.set_xlabel("success ratio threshold", fontsize=12)
    ax.set_ylabel("pairwise concordance", fontsize=12)
    ax.set_title("Threshold sensitivity", fontsize=11)
    ax.legend(fontsize=9)
    fig.tight_layout()
    return fig


def generate_eval_figures(outdir, data: dict, synthetic: bool = False,
                          prereg_path="PREREG.md") -> list:
    """Write evaluation figures. If `synthetic` is False, refuses unless PREREG is
    frozen. `data` supplies arrays (ranks, ratios, labels, concordance names/values/
    cis, thresholds + per-threshold concordances)."""
    if not synthetic and not is_prereg_frozen(prereg_path):
        raise RuntimeError(
            "real evaluation figures are gated: PREREG.md is not frozen (H4/7.8). "
            "Pass synthetic=True for development/testing only.")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    f1 = predicted_rank_vs_ratio_fig(data["ranks"], data["ratios"], data["labels"],
                                     data.get("success_ratio", 2.0))
    f1.savefig(outdir / "eval_rank_vs_ratio.png", dpi=300, bbox_inches="tight")
    plt.close(f1)
    written.append("eval_rank_vs_ratio.png")
    f2 = concordance_bars_fig(data["conc_names"], data["conc_values"], data["conc_cis"])
    f2.savefig(outdir / "eval_concordance.png", dpi=300, bbox_inches="tight")
    plt.close(f2)
    written.append("eval_concordance.png")
    f3 = threshold_sensitivity_fig(data["thresholds"], data["ens_by_thr"], data["mfe_by_thr"])
    f3.savefig(outdir / "eval_threshold_sensitivity.png", dpi=300, bbox_inches="tight")
    plt.close(f3)
    written.append("eval_threshold_sensitivity.png")
    return written
