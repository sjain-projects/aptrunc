"""Phase B0: `aptrunc igem-package` — a shareable iGEM "current work" package.

Writes docs/IGEM_CURRENT_WORK.md and docs/igem_figures/ with FOUR captioned figures:

  1. cap_tradeoff        — CAP length-reduction vs predicted shape change, Pareto
                           frontier + the shortlist, leading knee annotated.
  2. disagreement_scatter — ensemble vs MFE predicted shape change over all CAP
                           truncations (label-free disagreement diagnostic).
  3. leads_funnel        — UTexas rows -> mineable -> leads -> coordinate-bearing ->
                           screenable parents.
  4. power_projection    — projected power of the PREREG rule vs number of parents
                           (SYNTHETIC labels; not evidence about real aptamers).

Every annotated number is read from a source file on disk and recorded, with its
provenance, in docs/igem_figures/igem_data.json. The accompanying test re-opens each
source and asserts the number matches; the funnel counts are additionally re-derived
from the tracked UTexas CSVs. Nothing here reads an affinity value or an outcome label.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from . import disagree, pipeline, power_projection, viz  # noqa: E402

FOLDING_DISCLAIMER = (
    "Computer predictions of folding. They do not show that a shortened aptamer "
    "binds its target."
)
SYNTHETIC_DISCLAIMER = (
    "Synthetic-data results show the method works under stated assumptions. They are "
    "not evidence about real aptamers."
)
DEFAULT_OUTDIR = "docs/igem_figures"
DEFAULT_DOC = "docs/IGEM_CURRENT_WORK.md"
CLEAN_PATH = "data/ut/ut_aptamers_clean.csv"
LEADS_PATH = "data/ut/ut_leads.csv"


# --------------------------------------------------------------------------- #
# Pure count helpers (unit-testable without folding)
# --------------------------------------------------------------------------- #
def funnel_counts(clean: pd.DataFrame, leads: pd.DataFrame) -> dict:
    """The leads funnel, derived purely from the two tracked UTexas CSVs."""
    coords = leads[leads["start"].astype(str) != ""]
    a = leads[(leads["route"].isin(["A", "AB"])) & (leads["start"].astype(str) != "")]
    return {
        "ut_rows": int(len(clean)),
        "mineable": int((clean["is_mineable"] == "True").sum()),
        "leads": int(len(leads)),
        "with_coordinates": int(len(coords)),
        "screenable_parents": int(a["parent_row_id_substr"].nunique()),
    }


# --------------------------------------------------------------------------- #
# Figure builders
# --------------------------------------------------------------------------- #
def _cap_tradeoff_fig(ens, shortlist, leading_loc):
    """CAP trade-off: all candidates (gray), Pareto frontier, shortlist points, and the
    leading knee (star, annotated with its coordinates)."""
    import numpy as np

    L = np.asarray(ens["L_scaled"])
    D = np.asarray(ens["D_norm"])
    mask = np.asarray(ens["mask"], dtype=bool)
    lg = ens["leading_global"]
    fig, ax = plt.subplots(figsize=(6.4, 5))
    ax.scatter(L[~mask], D[~mask], s=8, c="lightgray", label="candidates", zorder=1)
    ax.scatter(L[mask], D[mask], s=22, c=viz.FRONTIER_COLOR,
               label="Pareto frontier", zorder=2)
    # shortlist points (first 5 by the pipeline's own order)
    sx = [s["length_reduction"] for s in shortlist]
    sy = [s["D_norm"] for s in shortlist]
    ax.scatter(sx, sy, s=70, facecolors="none", edgecolors="black",
               linewidths=1.3, label="shortlist", zorder=3)
    ax.scatter([L[lg]], [D[lg]], s=190, marker="*", c=viz.LEADING_COLOR,
               label="leading (knee)", zorder=4)
    ax.annotate(
        f"{leading_loc['start']}-{leading_loc['end']} (len {leading_loc['length']})",
        (L[lg], D[lg]), textcoords="offset points", xytext=(8, 8), fontsize=9,
    )
    ax.scatter([1.0], [0.0], marker="+", s=80, c="black", label="utopia (1, 0)")
    ax.set_xlabel("length reduction (scaled to [0,1])", fontsize=12)
    ax.set_ylabel("predicted shape change (normalized)", fontsize=12)
    ax.set_title("CAP — length vs predicted shape change\n"
                 "lower = predicted better; shortlist circled", fontsize=11)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    return fig


def _leads_funnel_fig(counts: dict):
    """Horizontal funnel of the UTexas lead pipeline."""
    import numpy as np

    stages = [
        ("UTexas rows", counts["ut_rows"]),
        ("mineable sequences", counts["mineable"]),
        ("candidate leads", counts["leads"]),
        ("with coordinates", counts["with_coordinates"]),
        ("screenable parents", counts["screenable_parents"]),
    ]
    labels = [s[0] for s in stages]
    values = [s[1] for s in stages]
    y = np.arange(len(stages))[::-1]
    fig, ax = plt.subplots(figsize=(7, 3.6))
    ax.barh(y, values, color=viz.FRONTIER_COLOR, alpha=0.85)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    for yi, v in zip(y, values):
        ax.text(v, yi, f" {v}", va="center", fontsize=10)
    ax.set_xlabel("count", fontsize=12)
    ax.set_xlim(0, max(values) * 1.12)
    ax.set_title("UTexas truncation-lead pipeline (label-blind)", fontsize=11)
    fig.tight_layout()
    return fig


def _save(fig, outdir: Path, stem: str, caption: str):
    fig.savefig(outdir / f"{stem}.png", dpi=200, bbox_inches="tight")
    fig.savefig(outdir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)
    (outdir / f"{stem}.md").write_text(caption + "\n")


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #
def build(cfg, cfg_path, data_dir="data", outdir=DEFAULT_OUTDIR, doc=DEFAULT_DOC,
          diagnostics_path="configs/diagnostics.yaml",
          clean_path=CLEAN_PATH, leads_path=LEADS_PATH, progress=False) -> dict:
    """Generate the iGEM package. Returns the igem_data provenance dict."""
    from .diagnostics import load_diagnostics

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    diag = load_diagnostics(diagnostics_path)

    # ---- CAP: one fold/score pass feeds both the trade-off and the scatter ----
    cap = _load_parent_row("CAP", data_dir)
    cfg.folding.kind_default = cap["kind"]
    pf, cand, ens, mfe, metrics = disagree.analyze(
        cfg, cap["sequence"], diag, progress=progress
    )
    shortlist = pipeline.build_shortlist(cfg, cand, "D_ensemble", ens)[:5]
    lr = cand.iloc[ens["leading_global"]]
    leading_loc = {"start": int(lr["start"]), "end": int(lr["end"]),
                   "length": int(lr["length"])}
    lead_dnorm = round(float(ens["D_norm"][ens["leading_global"]]), 6)

    cap_shortlist = {
        "parent_id": "CAP",
        "method": "ensemble",
        "leading_candidate": {**leading_loc, "D_norm": lead_dnorm},
        "knee_prominence": round(float(ens["lead"]["prominence"]), 6),
        "shortlist": [
            {"start": int(s["start"]), "end": int(s["end"]), "length": int(s["length"]),
             "length_reduction": round(float(s["length_reduction"]), 6),
             "D_norm": round(float(s["D_norm"]), 6)}
            for s in shortlist
        ],
    }
    (outdir / "cap_shortlist.json").write_text(json.dumps(cap_shortlist, indent=2) + "\n")

    cap_disagreement = {
        "parent_id": "CAP",
        "n_candidates": int(metrics["headline_disagreement"]["n_candidates"]),
        "headline_disagreement": metrics["headline_disagreement"],
        "rank_correlation": metrics["rank_correlation"],
        "topk_overlap": metrics["topk_overlap"],
    }
    (outdir / "cap_disagreement.json").write_text(
        json.dumps(cap_disagreement, indent=2) + "\n"
    )

    _save(
        _cap_tradeoff_fig(ens, cap_shortlist["shortlist"], leading_loc),
        outdir, "cap_tradeoff",
        f"CAP predicted shape change vs length reduction. Leading candidate "
        f"{leading_loc['start']}-{leading_loc['end']} (length {leading_loc['length']}), "
        f"knee prominence {cap_shortlist['knee_prominence']:.3f}. {FOLDING_DISCLAIMER}",
    )

    _save(
        viz.disagreement_scatter_fig(
            cand["D_ensemble"].to_numpy(), cand["D_mfe"].to_numpy(),
            cand["length_reduction"].to_numpy(), "CAP", n=len(cap["sequence"]),
            headline=metrics["headline_disagreement"]["score"],
        ),
        outdir, "disagreement_scatter",
        f"Ensemble vs MFE predicted shape change over all "
        f"{cap_disagreement['n_candidates']} CAP truncations; headline disagreement "
        f"{metrics['headline_disagreement']['score']:.3f}, Spearman "
        f"{metrics['rank_correlation']['spearman']:.3f}. {FOLDING_DISCLAIMER}",
    )

    # ---- leads funnel (from the tracked UTexas CSVs) ----
    clean = pd.read_csv(clean_path, dtype=str, keep_default_na=False)
    leads = pd.read_csv(leads_path, dtype=str, keep_default_na=False)
    funnel = funnel_counts(clean, leads)
    _save(
        _leads_funnel_fig(funnel), outdir, "leads_funnel",
        f"UTexas lead pipeline: {funnel['ut_rows']} rows -> {funnel['mineable']} "
        f"mineable -> {funnel['leads']} leads -> {funnel['with_coordinates']} with "
        f"coordinates -> {funnel['screenable_parents']} screenable parents. Label-blind "
        "(coordinates and existence flags only; no affinity value).",
    )

    # ---- power projection (synthetic) ----
    pps = power_projection.load_settings(diagnostics_path)
    proj = power_projection.project(
        cfg, data_dir, ks=pps["ks"], noises=pps["noises"], scenario=pps["scenario"],
        n_sims=pps["n_sims"], n_boot=pps["n_boot"], seed=pps["seed"],
    )
    power_projection.write_json(proj, outdir / "power_projection.json")
    power_projection.figure(proj, outdir / "power_projection.png")
    (outdir / "power_projection.md").write_text(
        "Projected power of the PREREG rule vs number of parents (synthetic labels on "
        f"CAP/BP60-like parents; {proj['n_sims']} sims/cell). {SYNTHETIC_DISCLAIMER}\n"
    )

    # ---- provenance: every annotated number -> its source file + key ----
    igem_data = {
        "seed": int(pps["seed"]),
        "figures": {
            "cap_tradeoff": {
                "png": "cap_tradeoff.png",
                "source": "cap_shortlist.json",
                "numbers": {
                    "leading_start": leading_loc["start"],
                    "leading_end": leading_loc["end"],
                    "leading_length": leading_loc["length"],
                    "leading_D_norm": lead_dnorm,
                    "knee_prominence": cap_shortlist["knee_prominence"],
                    "shortlist_size": len(cap_shortlist["shortlist"]),
                },
            },
            "disagreement_scatter": {
                "png": "disagreement_scatter.png",
                "source": "cap_disagreement.json",
                "numbers": {
                    "headline": metrics["headline_disagreement"]["score"],
                    "spearman": metrics["rank_correlation"]["spearman"],
                    "n_candidates": cap_disagreement["n_candidates"],
                    "top5_overlap": metrics["topk_overlap"]["5"]["overlap_fraction"],
                },
            },
            "leads_funnel": {
                "png": "leads_funnel.png",
                "source": "data/ut/ut_leads.csv + data/ut/ut_aptamers_clean.csv",
                "numbers": funnel,
            },
            "power_projection": {
                "png": "power_projection.png",
                "source": "power_projection.json",
                "numbers": {
                    "corr_CAP": proj["correlations"]["CAP"],
                    "corr_BP60": proj["correlations"]["BP60"],
                    "n_sims": proj["n_sims"],
                    "max_power": max(
                        v for row in proj["power"].values() for v in row.values()
                    ),
                },
            },
        },
    }
    (outdir / "igem_data.json").write_text(json.dumps(igem_data, indent=2) + "\n")

    _write_markdown(doc, outdir, igem_data, funnel, cap_shortlist, cap_disagreement,
                    proj)
    return igem_data


def _load_parent_row(parent_id, data_dir):
    import csv

    for r in csv.DictReader(open(Path(data_dir) / "parents.csv")):
        if r["parent_id"].upper() == parent_id.upper():
            return {"sequence": r["sequence"].strip().upper(),
                    "kind": r.get("kind", "DNA").strip().upper(),
                    "name": r["name"]}
    raise SystemExit(f"parent {parent_id!r} not found")


def _rel(outdir: Path, doc: str) -> str:
    """Path of the figures dir relative to the doc's directory (for markdown links)."""
    import os

    return os.path.relpath(outdir, Path(doc).parent)


def _write_markdown(doc, outdir: Path, igem_data, funnel, cap_shortlist,
                    cap_disagreement, proj):
    rel = _rel(outdir, doc)
    lc = cap_shortlist["leading_candidate"]
    hd = cap_disagreement["headline_disagreement"]["score"]
    sp = cap_disagreement["rank_correlation"]["spearman"]
    lines = [
        "# aptrunc — iGEM current work\n",
        f"> {FOLDING_DISCLAIMER}",
        f"> {SYNTHETIC_DISCLAIMER}\n",
        "`aptrunc` ranks terminal truncations of an aptamer by **predicted shape "
        "change** on secondary structure, label-free: it never reads an affinity value "
        "or an outcome label. Lower predicted shape change = predicted better. Every "
        "number on this page is read from a results file; see "
        f"`{rel}/igem_data.json` for the provenance of each figure.\n",
        "## 1. The length / shape-change trade-off (CAP)\n",
        f"![CAP trade-off]({rel}/cap_tradeoff.png)\n",
        f"CAP has a clear knee: the leading candidate keeps positions "
        f"{lc['start']}-{lc['end']} (length {lc['length']}) at knee prominence "
        f"{cap_shortlist['knee_prominence']:.3f}. The circled points are the shortlist. "
        f"{FOLDING_DISCLAIMER}\n",
        "## 2. Two folding methods, one diagnostic\n",
        f"![ensemble vs MFE]({rel}/disagreement_scatter.png)\n",
        f"Over all {cap_disagreement['n_candidates']} CAP truncations the ensemble and "
        f"MFE predicted shape-change scores agree closely (headline disagreement "
        f"{hd:.3f}, Spearman {sp:.3f}). Where they DISAGREE is where an experiment is "
        f"most informative. {FOLDING_DISCLAIMER}\n",
        "## 3. From a public database to a shortlist\n",
        f"![leads funnel]({rel}/leads_funnel.png)\n",
        f"Mining the UTexas Aptamer Database yields {funnel['ut_rows']} rows -> "
        f"{funnel['mineable']} mineable sequences -> {funnel['leads']} truncation leads "
        f"-> {funnel['with_coordinates']} with usable coordinates -> "
        f"{funnel['screenable_parents']} screenable parents. This pipeline is "
        "label-blind: it records coordinates and existence flags only, never an "
        "affinity value. (UTexas Aptamer Database, CC BY 3.0 US, "
        "doi:10.5281/zenodo.8264921.)\n",
        "## 4. How many parents would a real test need?\n",
        f"![power projection]({rel}/power_projection.png)\n",
        "Planting a SYNTHETIC signal on the real CAP/BP60 coordinates (Pearson r "
        f"between the two scores: CAP {proj['correlations']['CAP']:.3f}, BP60 "
        f"{proj['correlations']['BP60']:.3f}) and applying the exact PREREG rule, the "
        "projected power grows with the number of parents only when the per-parent "
        "signal is clean; noisy signals defeat the rule's unanimity requirement. "
        f"{SYNTHETIC_DISCLAIMER}\n",
        "## Reproduce\n",
        "```\naptrunc igem-package\n```\n",
        "Regenerates this page and every figure under "
        f"`{rel}/` from the pipeline outputs and the tracked UTexas CSVs.\n",
    ]
    Path(doc).parent.mkdir(parents=True, exist_ok=True)
    Path(doc).write_text("\n".join(lines))
    return str(doc)
