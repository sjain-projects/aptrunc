"""Item 5: poster/figure generation (no outcome labels).

Produces, per parent, a core figure set as PNG (300 dpi) + SVG + a caption .md,
plus a cross-parent knee-prominence summary, a KAN uncertainty figure, a gallery
figures/index.html, and docs/FIGURES.md. Colors/labels come from viz.py.
"""
from __future__ import annotations

import csv
import html
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import pipeline, viz, score  # noqa: E402
from .fold import fold  # noqa: E402
from .generate import retained_indices  # noqa: E402

TOY = "AAAAGGGGGAAACCCCCAAAA"


def _save(fig, outdir: Path, stem: str, caption: str) -> str:
    fig.savefig(outdir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(outdir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)
    (outdir / f"{stem}.md").write_text(caption + "\n")
    return stem


def generate_parent_figures(seq, name, pid, kind, cfg, outdir: Path,
                            primer5=None, primer3=None) -> list:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cfg.folding.kind_default = kind
    pf, cand = pipeline.score_all_candidates(cfg, seq)
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    mfe = pipeline.analyze_method(cfg, cand, "D_mfe")
    n = len(seq)
    tag = f"parent {pid} (n={n}, {kind}); predicted disruption, no outcome labels."
    stems = []

    le = cand.iloc[ens["leading_global"]]
    lm = cand.iloc[mfe["leading_global"]]
    stems.append(_save(viz.frontier_pair_fig(ens, mfe, name, n), outdir,
                       f"{pid}_frontier", f"Frontier, ensemble vs MFE. {tag}"))
    stems.append(_save(viz.heatmap_pair_fig(cand, n, (int(le["a"]), int(le["b"])),
                                            (int(lm["a"]), int(lm["b"])), name),
                       outdir, f"{pid}_heatmap",
                       f"(5' cut, 3' cut) predicted disruption heatmap, leading marked. {tag}"))
    stems.append(_save(viz.tracks_fig(pf, primer5, primer3, name), outdir,
                       f"{pid}_tracks",
                       f"Per-position unpaired probability and entropy. {tag}"))
    stems.append(_save(viz.bpp_arc_fig(pf.bpp, seq, f"{name} base-pair probabilities"),
                       outdir, f"{pid}_bpp_arc",
                       f"Base-pair-probability arc diagram. {tag}"))
    stems.append(_save(viz.score_dist_fig(cand, name), outdir, f"{pid}_score_dist",
                       f"Distribution of predicted disruption over candidates. {tag}"))
    stems.append(_save(viz.tier_map_fig(ens["L_scaled"], ens["D_norm"], ens["tier"],
                                        name, "ensemble"), outdir, f"{pid}_tier_map",
                       f"Non-dominated tier map (ensemble). {tag}"))

    # dot-bracket drawings: parent + top shortlist candidates (ensemble)
    short = pipeline.build_shortlist(cfg, cand, "D_ensemble", ens)[:3]
    folds = [pf]
    labels = [f"parent {pid}"]
    for rrow in short:
        ridx = retained_indices(rrow["start"], rrow["end"])
        folds.append(score.fold_candidate(seq, ridx, kind, cfg.folding.temperature_C,
                                          cfg.folding.salt_molar))
        labels.append(f"{rrow['start']}-{rrow['end']}")
    stems.append(_save(viz.dotbracket_arcs_fig(folds, labels, name), outdir,
                       f"{pid}_structures",
                       f"MFE structures (parent + top candidates). {tag}"))

    if pid == "KAN":
        stems.append(_save(viz.kan_uncertainty_fig(pf, name), outdir,
                           f"{pid}_uncertainty",
                           "KAN predicted uncertainty; shaded = the paper's regions of "
                           "base-pairing probability < 50% (positions 42-47, 70-75). "
                           f"parent KAN (n={n}); predicted, no outcome labels."))

    return {"stems": stems,
            "knee": {"parent": pid, "ensemble": ens["lead"]["prominence"],
                     "mfe": mfe["lead"]["prominence"]}}


def _load_parents(data_dir):
    return {r["parent_id"]: r for r in csv.DictReader(open(Path(data_dir) / "parents.csv"))}


def default_specs(data_dir="data"):
    """The five parents in the queue: CAP, BP60, KAN (data), toy DNA, toy RNA."""
    p = _load_parents(data_dir)
    specs = []
    for pid in ("CAP", "BP60", "KAN"):
        r = p[pid]
        specs.append(dict(seq=r["sequence"].strip().upper(), name=r["name"], pid=pid,
                          kind=r["kind"],
                          primer5=(int(r["primer_5p_end"]) if r.get("primer_5p_end") else None),
                          primer3=(int(r["primer_3p_start"]) if r.get("primer_3p_start") else None)))
    specs.append(dict(seq=TOY, name="toy stem-loop (DNA)", pid="TOY_DNA", kind="DNA",
                      primer5=None, primer3=None))
    specs.append(dict(seq=TOY, name="toy stem-loop (RNA)", pid="TOY_RNA", kind="RNA",
                      primer5=None, primer3=None))
    return specs


def generate_all(cfg, outdir, specs=None, data_dir="data"):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    specs = specs or default_specs(data_dir)
    all_stems = []
    knees = []
    for s in specs:
        res = generate_parent_figures(s["seq"], s["name"], s["pid"], s["kind"], cfg,
                                      outdir, s["primer5"], s["primer3"])
        all_stems += res["stems"]
        knees.append(res["knee"])
    _save(viz.knee_summary_fig(knees), outdir, "ALL_knee_prominence",
          "Knee prominence across parents, ensemble vs MFE (no outcome labels).")
    all_stems.append("ALL_knee_prominence")
    _write_gallery(outdir, all_stems)
    return all_stems


def _write_gallery(outdir: Path, stems):
    cards = []
    for stem in stems:
        cap = ""
        md = outdir / f"{stem}.md"
        if md.exists():
            cap = md.read_text().strip()
        cards.append(f"<figure><img src='{html.escape(stem)}.png' width='520'/>"
                     f"<figcaption>{html.escape(cap)}</figcaption></figure>")
    (outdir / "index.html").write_text(
        "<!doctype html><html><head><meta charset='utf-8'><title>aptrunc figures</title>"
        "<style>body{font-family:system-ui,Arial;max-width:1200px;margin:1rem auto}"
        "figure{display:inline-block;vertical-align:top;margin:1rem;max-width:540px}"
        "figcaption{font-size:.85rem;color:#444}</style></head><body>"
        "<h1>aptrunc figures (predictions, no outcome labels)</h1>"
        + "".join(cards) + "</body></html>")
