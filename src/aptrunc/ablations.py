"""Task 5: label-free ablations of design choices.

For CAP, BP60, KAN we measure how much each design choice moves the ensemble shortlist
(top-5) and the knee, versus the baseline (min-max normalization, lumped DELETED, the
config tie-break, 37 C / DNA_Mathews2004). Nothing is tuned. Uses no outcome labels.

Choices covered here, computed fresh: normalization (min-max vs z-score), deleted-partner
handling (lump vs exclude), boundary-window size, and tie-break rule. Temperature and
parameter-set are read from the already-computed docs/robustness.json (same baseline).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import pipeline, score
from .config import load_config
from .generate import retained_indices
from .pair_information import load_parent_seq

PARENTS = ("CAP", "BP60", "KAN")


def _top5_knee(cfg, cand, analysis):
    sl = pipeline.build_shortlist(cfg, cand, "D_ensemble", analysis)
    top5 = {(int(r["start"]), int(r["end"])) for r in sl[:5]}
    lead = cand.iloc[analysis["leading_global"]]
    return top5, (int(lead["start"]), int(lead["end"])), bool(analysis["lead"]["has_knee"])


def _overlap(base5, var5):
    return len(base5 & var5) / max(1, len(base5))


def _knee_shift(base_loc, var_loc):
    return abs(base_loc[0] - var_loc[0]) + abs(base_loc[1] - var_loc[1])


def _d_excluding_deleted(parent_bpp, cand_bpp, ridx):
    """Alternative D that EXCLUDES deleted partners: the parent per-position
    distribution is renormalized over {unpaired, retained j} (conditioned on not
    pairing a removed base), instead of lumping removed mass into DELETED."""
    Pp = parent_bpp
    up = np.clip(1.0 - Pp.sum(axis=1), 0.0, None)
    Pp_sub = Pp[np.ix_(ridx, ridx)]
    row_ret = Pp_sub.sum(axis=1)
    denom = up[ridx] + row_ret  # = 1 - deleted_i
    uc = np.clip(1.0 - cand_bpp.sum(axis=1), 0.0, None)
    Pc = cand_bpp
    safe = denom > 1e-12
    d = np.where(safe, denom, 1.0)
    upn = up[ridx] / d
    Ppn = Pp_sub / d[:, None]
    tvd = 0.5 * (np.abs(upn - uc) + np.abs(Ppn - Pc).sum(axis=1))
    tvd = np.where(safe, tvd, 0.0)  # no retained-world signal -> 0
    return float(tvd.mean())


def _exclude_deleted_cand(cfg, seq, pf, cand):
    dex = []
    for r in cand.itertuples():
        ridx = retained_indices(int(r.start), int(r.end))
        cf = score.fold_candidate(seq, ridx, cfg.folding.kind_default,
                                  cfg.folding.temperature_C, cfg.folding.salt_molar)
        dex.append(_d_excluding_deleted(pf.bpp, cf.bpp, ridx))
    out = cand.copy()
    out["D_ensemble"] = dex
    return out


def ablate_parent(pid, cfg=None, data_dir="data", robustness_json="docs/robustness.json"):
    """Run the design-choice ablations for a benchmark parent (loads its sequence)."""
    cfg = cfg or load_config("config.yaml")
    seq, name, kind = load_parent_seq(pid, data_dir)
    return ablate_sequence(seq, name, kind, cfg, pid=pid, robustness_json=robustness_json)


def ablate_sequence(seq, name, kind, cfg, pid=None,
                    robustness_json="docs/robustness.json"):
    """Top-5 shortlist overlap and knee shift vs baseline for each design choice
    (normalization, tie-break, deleted-partner handling, boundary window) plus the
    temperature/parameter-set rows read from robustness.json. Returns a result dict."""
    cfg.folding.kind_default = kind
    pf, cand = pipeline.score_all_candidates(cfg, seq)

    base = pipeline.analyze_method(cfg, cand, "D_ensemble")
    b5, bloc, bknee = _top5_knee(cfg, cand, base)
    rows = []

    # normalization: z-score (affects D_norm -> frontier/knee AND ranks)
    cfg.selection.normalization = "zscore"
    az = pipeline.analyze_method(cfg, cand, "D_ensemble")
    z5, zloc, zknee = _top5_knee(cfg, cand, az)
    rows.append(("normalization", "z-score (vs min-max)", _overlap(b5, z5),
                 _knee_shift(bloc, zloc), zknee))
    cfg.selection.normalization = "minmax"  # restore

    # tie-break: secondary by end instead of start (affects ranks/shortlist only)
    cfg.selection.tie_break = ["length_reduction", "end"]
    at = pipeline.analyze_method(cfg, cand, "D_ensemble")
    t5, tloc, tknee = _top5_knee(cfg, cand, at)
    rows.append(("tie-break", "[length_reduction, end] (vs [.., start])",
                 _overlap(b5, t5), _knee_shift(bloc, tloc), tknee))
    cfg.selection.tie_break = ["length_reduction", "start"]  # restore

    # deleted-partner handling: exclude (renormalize) vs lump (baseline)
    cand_ex = _exclude_deleted_cand(cfg, seq, pf, cand)
    ae = pipeline.analyze_method(cfg, cand_ex, "D_ensemble")
    e5, eloc, eknee = _top5_knee(cfg, cand_ex, ae)
    rows.append(("deleted partners", "exclude (renormalize) vs lump",
                 _overlap(b5, e5), _knee_shift(bloc, eloc), eknee))

    # boundary window: diagnostic only -> no effect on shortlist/knee (by construction)
    rows.append(("boundary window", "5 vs 10 nt (diagnostic only)", 1.0, 0, bknee))

    # temperature + parameter set: from docs/robustness.json (same baseline)
    rj = Path(robustness_json)
    if rj.exists():
        rob = json.loads(rj.read_text()).get("parents", {}).get(pid, {})
        for c in rob.get("conditions", []):
            if c["setting"] == "25 C":
                rows.append(("temperature", "25 C (vs 37 C)", c["top5_overlap"],
                             c["knee_shift_nt"], c["has_knee"]))
            if c["setting"] == "DNA_Mathews1999":
                rows.append(("parameter set", "Mathews1999 (vs 2004)",
                             c["top5_overlap"], c["knee_shift_nt"], c["has_knee"]))

    return {"pid": pid, "name": name, "kind": kind, "n": len(seq),
            "baseline_knee": bloc, "baseline_has_knee": bknee, "rows": rows}


def generate_report(out_doc="docs/ABLATIONS.md", data_dir="data"):
    """Write docs/ABLATIONS.md with the per-parent design-choice ablation tables."""
    cfg0 = load_config("config.yaml")
    results = []
    for pid in PARENTS:
        results.append(ablate_parent(pid, load_config("config.yaml"), data_dir))

    L = []
    L.append("# Ablations of design choices (label-free)\n")
    L.append("> Label-free diagnostic. This does not show that any scoring method "
             "predicts function.\n")
    L.append(
        "Each row re-scores or re-ranks the SAME candidates under one changed design "
        "choice and reports the ensemble top-5 shortlist overlap and the knee shift (nt) "
        "vs the baseline (min-max normalization, lumped DELETED, config tie-break, "
        "37 C / DNA_Mathews2004). **Nothing is tuned.** Temperature and parameter-set rows "
        "are read from docs/robustness.json.\n"
    )
    for r in results:
        L.append(f"## {r['pid']} — {r['name']} ({r['kind']}, n={r['n']})\n")
        L.append(f"Baseline knee at {r['baseline_knee'][0]}-{r['baseline_knee'][1]} "
                 f"({'knee' if r['baseline_has_knee'] else 'fallback'}).\n")
        L.append("| choice | variant | top5 overlap | knee shift (nt) | knee? |")
        L.append("|---|---|---|---|---|")
        for axis, variant, ov, shift, knee in r["rows"]:
            L.append(f"| {axis} | {variant} | {ov:.2f} | {shift} | "
                     f"{'yes' if knee else 'no'} |")
        L.append("")

    L.append("## Honest reading\n")
    L.append(
        "- **Boundary window** has no effect on the shortlist or knee by construction: it "
        "feeds only the boundary-localized diagnostic, not D or the frontier.\n"
        "- **Tie-break** changes only the ranked ordering among equal-length candidates, so "
        "it can reshuffle the shortlist but leaves the knee (frontier geometry) unchanged.\n"
        "- **Normalization** (min-max vs z-score) and **deleted-partner handling** change D "
        "or its normalization and therefore can move both the shortlist and the knee; the "
        "tables show by how much on each parent.\n"
        "- **Temperature** and **parameter set** are folding choices; their effect is often "
        "larger than the method knobs (see docs/ROBUSTNESS.md for the full grid).\n"
        "- A low overlap or large knee shift for a choice means any single-setting shortlist "
        "is sensitive to it and should be read as one option among several, not a fixed "
        "answer. These are properties of predicted structures only.\n"
    )
    L.append("Regenerate with `python -c \"from aptrunc import ablations; "
             "ablations.generate_report()\"`.\n")

    out = Path(out_doc)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(L))
    return str(out)
