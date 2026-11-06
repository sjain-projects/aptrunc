"""Task 5: label-free robustness of the shortlist and knee to folding conditions.

For CAP, BP60 and KAN we re-score the SAME terminal candidates under different
folding conditions and ask how stable the recommended shortlist and the knee are,
versus the 37 C / DNA_Mathews2004 baseline. Nothing is tuned to improve stability;
we report what we see. Uses no outcome labels.

Axes varied:
  * temperature: 25, 30, 37, 42 C
  * DNA parameter set: every DNA loader the installed ViennaRNA exposes
    (e.g. Mathews2004 vs Mathews1999); any that are unavailable are skipped + logged
  * salt: a couple of molarities, if the ViennaRNA model-details object supports it

The DNA parameter set is varied by temporarily swapping ``fold._PARAM_SETTERS`` and
clearing the fold cache around a SERIAL pipeline run, so all existing scoring code is
reused unchanged (no reimplementation). Parallel folding workers can't see the swap,
so these runs are serial by design.
"""

from __future__ import annotations

import json
from contextlib import contextmanager
from pathlib import Path

import RNA

from . import disagree, pipeline
from . import fold as fold_mod
from .config import load_config
from .diagnostics import load_diagnostics
from .pair_information import load_parent_seq

DISCLAIMER = disagree.DISCLAIMER
BASELINE_TEMP = 37.0
BASELINE_PARAM = "DNA_Mathews2004"
TEMPERATURES = [25.0, 30.0, 37.0, 42.0]
SALTS = [0.15, 1.0]
PARENTS = ("CAP", "BP60", "KAN")


def available_dna_param_sets() -> dict:
    """Map DNA parameter-set name -> RNA loader function name, for every DNA loader
    the installed ViennaRNA exposes (always includes the baseline if present)."""
    out = {}
    for attr in dir(RNA):
        if attr.startswith("params_load_DNA_"):
            out[attr[len("params_load_"):]] = attr
    return out


def salt_supported() -> bool:
    """True if the installed ViennaRNA model-details object exposes a salt attribute."""
    try:
        return hasattr(RNA.md(), "salt")
    except Exception:
        return False


@contextmanager
def _param_override(kind, name, fn):
    """Temporarily point fold's parameter loader for ``kind`` at ``fn`` and clear the
    fold cache, restoring both afterwards."""
    orig = fold_mod._PARAM_SETTERS.get(kind)
    fold_mod._PARAM_SETTERS[kind] = (name, fn)
    fold_mod.clear_cache()
    try:
        yield
    finally:
        if orig is not None:
            fold_mod._PARAM_SETTERS[kind] = orig
        else:
            fold_mod._PARAM_SETTERS.pop(kind, None)
        fold_mod.clear_cache()


def _score_run(cfg, seq, kind, temperature, param_name, param_fn, salt, diag) -> dict:
    """Score all candidates under one condition and return the top-5 shortlist, the
    leading (knee/fallback) location, and the headline disagreement."""
    cfg.folding.kind_default = kind
    cfg.folding.temperature_C = float(temperature)
    cfg.folding.salt_molar = salt
    with _param_override(kind, param_name, param_fn):
        pf, cand = pipeline.score_all_candidates(cfg, seq)  # serial; cache cleared
        ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
        shortlist = pipeline.build_shortlist(cfg, cand, "D_ensemble", ens)
    top5 = [(int(r["start"]), int(r["end"])) for r in shortlist[:5]]
    lead = cand.iloc[ens["leading_global"]]
    head = disagree.headline_disagreement(
        cand["D_ensemble"].to_numpy(),
        cand["D_mfe"].to_numpy(),
        seed=diag.seed,
        threshold=diag.pair_sample_threshold,
        sample_size=diag.pair_sample_size,
    )
    return {
        "param_set": pf.param_set,
        "top5": top5,
        "knee_loc": [int(lead["start"]), int(lead["end"])],
        "has_knee": bool(ens["lead"]["has_knee"]),
        "prominence": round(float(ens["lead"]["prominence"]), 4),
        "headline": head["score"],
    }


def analyze_sequence(seq, name, kind, cfg, diag) -> dict:
    """Robustness grid for one sequence (used by analyze_parent and by tests)."""
    param_sets = available_dna_param_sets()
    base_fn_name = param_sets.get(BASELINE_PARAM)
    if base_fn_name is None:  # extremely unlikely; fall back to any DNA loader
        base_name, base_fn_name = next(iter(param_sets.items()))
    else:
        base_name = BASELINE_PARAM

    baseline = _score_run(cfg, seq, kind, BASELINE_TEMP, base_name, base_fn_name, None, diag)
    base_top5 = set(map(tuple, baseline["top5"]))
    skipped = []
    conditions = []

    def _add(axis, label, r):
        overlap = len(base_top5 & set(map(tuple, r["top5"]))) / max(1, len(base_top5))
        shift = abs(r["knee_loc"][0] - baseline["knee_loc"][0]) + abs(
            r["knee_loc"][1] - baseline["knee_loc"][1]
        )
        conditions.append(
            {
                "axis": axis,
                "setting": label,
                "top5_overlap": round(overlap, 3),
                "knee_loc": r["knee_loc"],
                "knee_shift_nt": int(shift),
                "has_knee": r["has_knee"],
                "prominence": r["prominence"],
                "headline": r["headline"],
            }
        )

    for t in TEMPERATURES:
        if t == BASELINE_TEMP:
            continue
        _add("temperature", f"{t:g} C", _score_run(cfg, seq, kind, t, base_name, base_fn_name, None, diag))

    for pname, pfn in sorted(param_sets.items()):
        if pname == base_name:
            continue
        _add("param_set", pname, _score_run(cfg, seq, kind, BASELINE_TEMP, pname, pfn, None, diag))

    if salt_supported():
        for s in SALTS:
            _add("salt", f"{s:g} M", _score_run(cfg, seq, kind, BASELINE_TEMP, base_name, base_fn_name, s, diag))
    else:
        skipped.append("salt (ViennaRNA md has no salt attribute)")

    return {
        "name": name,
        "kind": kind,
        "n": len(seq),
        "baseline": {
            "setting": f"{BASELINE_TEMP:g} C, {base_name}, default salt",
            "knee_loc": baseline["knee_loc"],
            "has_knee": baseline["has_knee"],
            "prominence": baseline["prominence"],
            "top5": baseline["top5"],
            "headline": baseline["headline"],
        },
        "conditions": conditions,
        "available_param_sets": sorted(param_sets.keys()),
        "salt_supported": salt_supported(),
        "skipped": skipped,
    }


def analyze_parent(pid, cfg=None, diag=None, data_dir="data") -> dict:
    """Robustness grid for a benchmark parent (loads its label-free sequence)."""
    cfg = cfg or load_config("config.yaml")
    diag = diag or load_diagnostics()
    seq, name, kind = load_parent_seq(pid, data_dir)
    out = analyze_sequence(seq, name, kind, cfg, diag)
    out["parent_id"] = pid
    return out


def run_all(cfg_path="config.yaml", diagnostics_path="configs/diagnostics.yaml",
            data_dir="data", parents=PARENTS) -> dict:
    """Run the robustness grid for all parents; returns the full result bundle."""
    cfg = load_config(cfg_path)
    diag = load_diagnostics(diagnostics_path)
    results = {}
    for pid in parents:
        results[pid] = analyze_parent(pid, cfg, diag, data_dir)
    return {"disclaimer": DISCLAIMER, "baseline_param": BASELINE_PARAM,
            "baseline_temp_C": BASELINE_TEMP, "parents": results}


def generate_report(
    cfg_path: str = "config.yaml",
    diagnostics_path: str = "configs/diagnostics.yaml",
    data_dir: str = "data",
    out_doc: str = "docs/ROBUSTNESS.md",
    out_json: str = "docs/robustness.json",
) -> str:
    """Write docs/ROBUSTNESS.md + docs/robustness.json with the full robustness grid."""
    bundle = run_all(cfg_path, diagnostics_path, data_dir)
    Path(out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(out_json).write_text(json.dumps(bundle, indent=2))

    lines = []
    lines.append("# Robustness of the shortlist and knee to folding conditions "
                 "(label-free)\n")
    lines.append(f"> {DISCLAIMER}\n")
    any_res = next(iter(bundle["parents"].values()))
    lines.append(
        f"Baseline = **{BASELINE_TEMP:g} C, {BASELINE_PARAM}, ViennaRNA default salt**. "
        f"Available DNA parameter sets: {', '.join(any_res['available_param_sets'])}. "
        f"Salt varied: {'yes' if any_res['salt_supported'] else 'no'}. "
        "`top5 overlap` = fraction of the baseline's top-5 shortlist that survives; "
        "`knee shift` = |Δstart|+|Δend| (nt) of the leading candidate vs baseline. "
        "**No setting was tuned to improve stability.**\n"
    )
    if any_res["skipped"]:
        lines.append("Skipped: " + "; ".join(any_res["skipped"]) + ".\n")

    for pid, r in bundle["parents"].items():
        b = r["baseline"]
        lines.append(f"## {pid} — {r['name']} ({r['kind']}, n={r['n']})\n")
        lines.append(
            f"Baseline leading candidate {b['knee_loc'][0]}-{b['knee_loc'][1]} "
            f"({'knee' if b['has_knee'] else 'fallback, not a detected knee'}, "
            f"prominence {b['prominence']:.3f}); headline disagreement "
            f"{b['headline']:.4f}.\n"
        )
        lines.append(
            "| axis | setting | top5 overlap | knee loc | knee shift (nt) | knee? | "
            "prominence | headline |"
        )
        lines.append("|---|---|---|---|---|---|---|---|")
        for c in r["conditions"]:
            lines.append(
                f"| {c['axis']} | {c['setting']} | {c['top5_overlap']:.2f} | "
                f"{c['knee_loc'][0]}-{c['knee_loc'][1]} | {c['knee_shift_nt']} | "
                f"{'yes' if c['has_knee'] else 'no'} | {c['prominence']:.3f} | "
                f"{c['headline']:.4f} |"
            )
        lines.append("")

    # honest reading, data-driven
    lines.append("## Honest reading\n")
    read = []
    for pid, r in bundle["parents"].items():
        overlaps = [c["top5_overlap"] for c in r["conditions"]]
        shifts = [c["knee_shift_nt"] for c in r["conditions"]]
        flips = [c for c in r["conditions"] if c["has_knee"] != r["baseline"]["has_knee"]]
        read.append(
            f"- **{pid}**: top-5 shortlist overlap ranges "
            f"{min(overlaps):.2f}-{max(overlaps):.2f} across conditions; knee shift up "
            f"to {max(shifts)} nt; "
            + (
                f"the knee flips present/absent in {len(flips)} condition(s)."
                if flips
                else "the knee stays present/absent as at baseline."
            )
        )
    lines.append("\n".join(read) + "\n")
    lines.append(
        "A high top-5 overlap and small knee shift mean the recommendation is stable to "
        "that folding choice; a low overlap or large shift means the recommendation is "
        "sensitive to it, which is a caveat on any single-condition result. These are "
        "properties of the predicted structures only and say nothing about binding.\n"
    )
    lines.append("Regenerate with `python -m aptrunc.robustness`.\n")

    out = Path(out_doc)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines))
    return str(out)


def main(argv=None):
    """`python -m aptrunc.robustness` writes docs/ROBUSTNESS.md + docs/robustness.json."""
    path = generate_report()
    print(f"wrote {path} and docs/robustness.json")


if __name__ == "__main__":
    main()
