"""Task 1: label-free ensemble-vs-MFE disagreement diagnostic.

It measures how differently the ENSEMBLE and the MFE disruption scores rank a
parent's terminal truncations. It uses NO outcome labels / Kd values.

The headline number is defined ONCE here and must not be redefined elsewhere:

    Headline disagreement = the fraction of candidate PAIRS ordered differently by
    the ensemble vs the MFE disruption score. An exact tie in EITHER score for a
    pair counts as 0.5 for that pair. 0 = identical ranking, 1 = fully reversed.

Direction: lower disruption = predicted better (CONTEXT Section 5). All scoring
reuses the existing code paths in ``pipeline`` / ``score`` / ``select``; nothing
is reimplemented here. Per-position/candidate scores come from
``pipeline.score_all_candidates``; frontier/knee come from
``pipeline.analyze_method``.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from . import pipeline, viz  # noqa: E402
from .config import config_hash, load_config  # noqa: E402
from .diagnostics import DEFAULT_SEED, DiagnosticsCfg, load_diagnostics  # noqa: E402
from .manifest import build_manifest, write_manifest  # noqa: E402

DISCLAIMER = (
    "Label-free diagnostic. This does not show that any scoring method predicts "
    "function."
)


# --------------------------------------------------------------------------- #
# The headline disagreement score (THE definition; do not redefine elsewhere)
# --------------------------------------------------------------------------- #
def _pair_disagreement_exact(x: np.ndarray, y: np.ndarray) -> float:
    """Exact headline over ALL unordered pairs. Row-by-row so memory stays O(n).

    For each pair (i, j): a tie in either score -> 0.5; a strict but opposite
    order -> 1.0; the same strict order -> 0.0.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = x.size
    total = n * (n - 1) // 2
    if total == 0:
        return 0.0
    acc = 0.0
    for i in range(n - 1):
        sx = np.sign(x[i] - x[i + 1 :])
        sy = np.sign(y[i] - y[i + 1 :])
        tie = (sx == 0) | (sy == 0)
        discordant = (~tie) & (sx != sy)
        acc += float(discordant.sum()) + 0.5 * float(tie.sum())
    return acc / total


def _pair_disagreement_sampled(
    x: np.ndarray, y: np.ndarray, seed: int, sample_size: int
) -> tuple[float, int]:
    """Estimate the headline from a seeded random sample of candidate pairs.
    Returns (estimate, n_pairs_used). Disagreement is symmetric in (i, j), so
    sampling ordered index pairs and dropping i == j is unbiased."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = x.size
    if n < 2:
        return 0.0, 0
    rng = np.random.default_rng(seed)
    i = rng.integers(0, n, size=sample_size)
    j = rng.integers(0, n, size=sample_size)
    keep = i != j
    i, j = i[keep], j[keep]
    sx = np.sign(x[i] - x[j])
    sy = np.sign(y[i] - y[j])
    tie = (sx == 0) | (sy == 0)
    discordant = (~tie) & (sx != sy)
    val = discordant.astype(float)
    val[tie] = 0.5
    return float(val.mean()), int(i.size)


def headline_disagreement(
    d_ensemble,
    d_mfe,
    *,
    seed: int = DEFAULT_SEED,
    threshold: int = 20000,
    sample_size: int = 2_000_000,
) -> dict:
    """The headline disagreement score (see module docstring).

    Exact over all pairs when #candidates <= ``threshold``; otherwise estimated
    from a seeded sample of ``sample_size`` pairs, with the sample size reported.
    """
    d_ensemble = np.asarray(d_ensemble, dtype=float)
    d_mfe = np.asarray(d_mfe, dtype=float)
    n = d_ensemble.size
    total = n * (n - 1) // 2
    if n > threshold:
        score, used = _pair_disagreement_sampled(d_ensemble, d_mfe, seed, sample_size)
        sampled = True
    else:
        score = _pair_disagreement_exact(d_ensemble, d_mfe)
        used = total
        sampled = False
    return {
        "score": round(float(score), 6),
        "n_candidates": int(n),
        "n_pairs_total": int(total),
        "sampled": bool(sampled),
        "n_pairs_used": int(used),
        "seed": int(seed),
    }


# --------------------------------------------------------------------------- #
# Context metrics (everything else)
# --------------------------------------------------------------------------- #
def rank_correlation(d_ensemble, d_mfe) -> dict:
    """Spearman and Kendall between the two disruption scores. Undefined (None)
    if either score is constant across candidates."""
    x = np.asarray(d_ensemble, dtype=float)
    y = np.asarray(d_mfe, dtype=float)
    if x.size < 2 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return {"spearman": None, "kendall": None, "note": "a score is constant"}
    sp = float(stats.spearmanr(x, y).statistic)
    kt = float(stats.kendalltau(x, y).statistic)
    return {"spearman": round(sp, 4), "kendall": round(kt, 4), "note": ""}


def _rank_order(cand, col: str) -> np.ndarray:
    """Candidate indices sorted by disruption ascending (lower = predicted
    better), with a deterministic (a, b) tie-break so top-k is reproducible."""
    return np.lexsort(
        (cand["b"].to_numpy(), cand["a"].to_numpy(), cand[col].to_numpy(float))
    )


def topk_overlap(cand, ks) -> dict:
    """Overlap of the top-k (lowest-disruption) sets of the two scores."""
    oe = _rank_order(cand, "D_ensemble")
    om = _rank_order(cand, "D_mfe")
    n = len(cand)
    out = {}
    for k in ks:
        kk = int(min(k, n))
        se = set(oe[:kk].tolist())
        sm = set(om[:kk].tolist())
        inter = len(se & sm)
        out[str(int(k))] = {
            "k_effective": kk,
            "overlap_count": int(inter),
            "overlap_fraction": round(inter / kk, 4) if kk else 0.0,
        }
    return out


def pareto_jaccard(mask_ensemble, mask_mfe) -> dict:
    """Jaccard overlap of the two Pareto frontiers (membership by candidate)."""
    me = np.asarray(mask_ensemble, dtype=bool)
    mm = np.asarray(mask_mfe, dtype=bool)
    inter = int((me & mm).sum())
    union = int((me | mm).sum())
    return {
        "jaccard": round(inter / union, 4) if union else 0.0,
        "intersection": inter,
        "union": union,
        "n_frontier_ensemble": int(me.sum()),
        "n_frontier_mfe": int(mm.sum()),
    }


def _knee_report(cand, analysis) -> dict:
    """Knee (or 'no knee' + labeled fallback) for one method, from analyze_method."""
    lead = analysis["lead"]
    gi = analysis["leading_global"]
    r = cand.iloc[gi]
    loc = {
        "start": int(r["start"]),
        "end": int(r["end"]),
        "length": int(r["length"]),
        "length_reduction": round(float(r["length_reduction"]), 4),
    }
    return {
        "has_knee": bool(lead["has_knee"]),
        "leading_kind": lead["leading_kind"],  # "knee" or "fallback_compromise"
        "prominence": round(float(lead["prominence"]), 4),
        "reason": lead["reason"],
        "location": loc,
    }


def compute_metrics(cfg, cand, ens, mfe, diag: DiagnosticsCfg) -> dict:
    """All Task-1 metrics for one parent, given the scored candidate table and
    the two per-method analyses from ``pipeline.analyze_method``."""
    d_e = cand["D_ensemble"].to_numpy(float)
    d_m = cand["D_mfe"].to_numpy(float)
    return {
        "disclaimer": DISCLAIMER,
        "headline_disagreement": headline_disagreement(
            d_e,
            d_m,
            seed=diag.seed,
            threshold=diag.pair_sample_threshold,
            sample_size=diag.pair_sample_size,
        ),
        "rank_correlation": rank_correlation(d_e, d_m),
        "topk_overlap": topk_overlap(cand, diag.top_k),
        "pareto_frontier_jaccard": pareto_jaccard(ens["mask"], mfe["mask"]),
        "knee": {
            "ensemble": _knee_report(cand, ens),
            "mfe": _knee_report(cand, mfe),
        },
    }


def analyze(cfg, seq: str, diag: DiagnosticsCfg, progress: bool = False):
    """Fold+score (reusing the pipeline) then compute all Task-1 metrics.
    Returns (parent_fold, cand_df, ensemble_analysis, mfe_analysis, metrics)."""
    pf, cand = pipeline.score_all_candidates(cfg, seq, progress=progress)
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    mfe = pipeline.analyze_method(cfg, cand, "D_mfe")
    metrics = compute_metrics(cfg, cand, ens, mfe, diag)
    return pf, cand, ens, mfe, metrics


# --------------------------------------------------------------------------- #
# CLI entry: run one parent, write JSON + CSV + one figure
# --------------------------------------------------------------------------- #
def run_disagree(
    seq, name, parent_id, cfg, cfg_path, outdir, diag: DiagnosticsCfg = None, progress=False
) -> dict:
    """Run the diagnostic for one parent and write disagreement.json,
    disagreement_candidates.csv, disagreement_scatter.png and manifest.json."""
    diag = diag or load_diagnostics()
    pf, cand, ens, mfe, metrics = analyze(cfg, seq, diag, progress=progress)

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = cand.copy()
    df["rank_ensemble"] = ens["ranks"]
    df["rank_mfe"] = mfe["ranks"]
    df["on_frontier_ensemble"] = ens["mask"]
    df["on_frontier_mfe"] = mfe["mask"]
    df.to_csv(outdir / "disagreement_candidates.csv", index=False)

    fig = viz.disagreement_scatter_fig(
        df["D_ensemble"].to_numpy(),
        df["D_mfe"].to_numpy(),
        df["length_reduction"].to_numpy(),
        name,
        n=len(seq),
        headline=metrics["headline_disagreement"]["score"],
    )
    fig.savefig(outdir / "disagreement_scatter.png", dpi=120)
    plt.close(fig)

    summary = {
        "parent_id": parent_id,
        "name": name,
        "kind": cfg.folding.kind_default,
        "n": len(seq),
        "temperature_C": cfg.folding.temperature_C,
        "min_length": cfg.candidates.min_length,
        **metrics,
    }
    with open(outdir / "disagreement.json", "w") as f:
        json.dump(summary, f, indent=2)

    man = build_manifest(config_hash(cfg_path), cfg.seed, param_set=pf.param_set)
    man["disagree"] = {
        "parent_id": parent_id,
        "name": name,
        "kind": cfg.folding.kind_default,
        "n": len(seq),
        "headline_disagreement": metrics["headline_disagreement"],
    }
    write_manifest(outdir / "manifest.json", man)
    return summary


# --------------------------------------------------------------------------- #
# docs/DISAGREEMENT.md over the five benchmark inputs
# --------------------------------------------------------------------------- #
def _knee_cell(k: dict) -> str:
    loc = k["location"]
    where = f"{loc['start']}-{loc['end']}"
    if k["has_knee"]:
        return f"knee @{where} (prom={k['prominence']:.3f})"
    return f"no knee (fallback @{where}, prom={k['prominence']:.3f})"


def generate_report(
    cfg_path: str = "config.yaml",
    data_dir: str = "data",
    diagnostics_path: str = "configs/diagnostics.yaml",
    out_doc: str = "docs/DISAGREEMENT.md",
    out_root: str = None,
) -> str:
    """Run the diagnostic on CAP, BP60, KAN and both toys, and write the doc.
    If ``out_root`` is given, per-parent JSON/CSV/PNG are also written there."""
    from . import figures  # local import to avoid a heavy import at module load

    diag = load_diagnostics(diagnostics_path)
    specs = figures.default_specs(data_dir)
    rows = []
    for s in specs:
        cfg = load_config(cfg_path)
        cfg.folding.kind_default = s["kind"]
        pf, cand, ens, mfe, metrics = analyze(cfg, s["seq"], diag)
        rows.append({"spec": s, "n": len(s["seq"]), "ncand": len(cand), "m": metrics})
        if out_root:
            run_disagree(
                s["seq"], s["name"], s["pid"], cfg, cfg_path,
                Path(out_root) / s["pid"], diag,
            )

    lines = []
    lines.append("# Ensemble-vs-MFE disagreement (label-free)\n")
    lines.append(f"> {DISCLAIMER}\n")
    lines.append(
        "This diagnostic measures how differently the **ensemble** and **MFE** "
        "predicted-disruption scores rank a parent's terminal truncations. "
        "Direction: lower disruption = predicted better. It uses no outcome "
        "labels / Kd values.\n"
    )
    lines.append(
        "**Headline disagreement** = fraction of candidate PAIRS ordered "
        "differently by the two scores; an exact tie in either score counts as "
        "0.5 for that pair. 0 = identical ranking, 1 = fully reversed.\n"
    )
    lines.append(
        "| parent | kind | n | #cand | headline | pairs | Spearman | Kendall | "
        "top-5 | top-10 | top-20 | Pareto Jaccard | knee (ensemble) | knee (MFE) |"
    )
    lines.append(
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
    )
    for r in rows:
        s = r["spec"]
        m = r["m"]
        h = m["headline_disagreement"]
        rc = m["rank_correlation"]
        tk = m["topk_overlap"]
        pj = m["pareto_frontier_jaccard"]
        pairs = f"{h['n_pairs_used']}" + (" (sampled)" if h["sampled"] else "")
        sp = "n/a" if rc["spearman"] is None else f"{rc['spearman']:.3f}"
        kt = "n/a" if rc["kendall"] is None else f"{rc['kendall']:.3f}"
        lines.append(
            f"| {s['pid']} | {s['kind']} | {r['n']} | {r['ncand']} | "
            f"{h['score']:.4f} | {pairs} | {sp} | {kt} | "
            f"{tk['5']['overlap_fraction']:.2f} | {tk['10']['overlap_fraction']:.2f} | "
            f"{tk['20']['overlap_fraction']:.2f} | {pj['jaccard']:.3f} | "
            f"{_knee_cell(m['knee']['ensemble'])} | {_knee_cell(m['knee']['mfe'])} |"
        )
    lines.append("")
    lines.append("## Plain-language reading\n")

    by = {r["spec"]["pid"]: r for r in rows}

    def _fmt(pid):
        m = by[pid]["m"]
        h = m["headline_disagreement"]["score"]
        sp = m["rank_correlation"]["spearman"]
        sp_s = "n/a" if sp is None else f"{sp:.2f}"
        return h, sp_s

    reading = [
        "- A headline near **0** means the ensemble and MFE scores rank the "
        "truncations almost identically; a value near **1** would mean they rank "
        "them in nearly opposite order.",
    ]
    if "CAP" in by and "BP60" in by:
        cap_h, cap_sp = _fmt("CAP")
        bp_h, bp_sp = _fmt("BP60")
        reading.append(
            f"- Over ALL enumerated candidates, **CAP** shows headline "
            f"disagreement {cap_h:.3f} (Spearman {cap_sp}) and **BP60** shows "
            f"{bp_h:.3f} (Spearman {bp_sp}): the two scores are positively "
            "correlated but not identical across the full candidate set."
        )
    reading.append(
        "- The near-zero power of the PREREG decision rule at n = 2 is about the "
        "few MEASURED variant (start, end) coordinates, not the full candidate "
        "set. At those coordinates the two scores rank far more similarly than "
        "they do across all candidates, so the ensemble-minus-MFE concordance has "
        "little room to differ whatever the labels are. **Task 2** "
        "(`docs/PAIR_INFORMATION.md`) computes that coordinate-level bound "
        "directly, using only coordinates."
    )
    reading.append(
        "- **KAN** and the two **toy** sequences are context only (KAN is not a "
        "rich terminal series; the toys are debugging sequences)."
    )
    reading.append(
        "- This is a statement about the two SCORES, not about biology. It does "
        "not show that either score predicts binding."
    )
    lines.append("\n".join(reading) + "\n")
    lines.append(
        "Regenerate with `aptrunc disagree --all` (writes this file and, with "
        "`--out <dir>`, per-parent JSON/CSV/PNG).\n"
    )

    out = Path(out_doc)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines))
    return str(out)


def main(argv=None):
    """`python -m aptrunc.disagree` regenerates docs/DISAGREEMENT.md."""
    path = generate_report()
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
