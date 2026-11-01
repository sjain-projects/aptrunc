"""Phase C5: `aptrunc plan` — a wet-lab test plan + a frozen prediction record.

For a parent, this turns the label-free shortlist into something a wet lab can act on:
the truncated SEQUENCES to synthesize, their predicted shape change, their applicability
flags, and a dated, frozen `predictions.json` that records what the tool predicts BEFORE
any experiment. It reuses the existing pipeline and reads NO outcome label / affinity.

Outputs per parent: plan.csv (machine), plan.md (human), predictions.json (frozen
pre-registration). A single generic docs/WETLAB_PROTOCOL.md explains how to test the plan
and, crucially, what a result would and would not show.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

from . import applicability, pipeline
from .config import config_hash, load_config
from .generate import retained_indices

FOLDING_DISCLAIMER = ("Computer predictions of folding. They do not show that a shortened "
                      "aptamer binds its target.")
PREDICTION_NOTE = ("These are predictions made from secondary-structure folding BEFORE any "
                   "wet-lab result. Lower predicted shape change = predicted better. Do not "
                   "edit this file after testing; register it first.")


def _subseq(seq: str, start: int, end: int) -> str:
    return "".join(seq[j] for j in retained_indices(int(start), int(end)))


def build_plan(seq, name, pid, kind, cfg, cfg_path, diag_path, outdir, size=None) -> dict:
    """Fold/score the parent, build the shortlist with sequences + applicability flags,
    and write plan.csv, plan.md and predictions.json into ``outdir``."""
    cfg.folding.kind_default = kind
    size = size or cfg.selection.shortlist_size
    pf, cand = pipeline.score_all_candidates(cfg, seq)
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    shortlist = pipeline.build_shortlist(cfg, cand, "D_ensemble", ens)[:size]
    thr = applicability.load_thresholds(diag_path)
    parent_appl = applicability.check(seq, kind, thr, pf=pf)

    rows = []
    for d in shortlist:
        sub = _subseq(seq, d["start"], d["end"])
        appl = applicability.check(sub, kind, thr)  # cheap per-candidate flag (no fold)
        rows.append({
            "rank": d["rank"],
            "start": d["start"],
            "end": d["end"],
            "length": d["length"],
            "length_reduction": d["length_reduction"],
            "predicted_shape_change_D_norm": d["D_norm"],
            "is_leading": d["is_leading"],
            "on_frontier": d["on_frontier"],
            "applicability": appl["overall"],
            "applicability_rules": ";".join(r["rule"] for r in appl["rules_fired"]),
            "sequence": sub,
        })

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    with open(outdir / "plan.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    predictions = {
        "parent_id": pid,
        "name": name,
        "kind": kind,
        "n": len(seq),
        "method": "ensemble predicted shape change (lower = predicted better)",
        "config_sha256": config_hash(cfg_path),
        "seed": cfg.seed,
        "parent_applicability": parent_appl["overall"],
        "predicted_ranking": [
            {"rank": r["rank"], "start": r["start"], "end": r["end"],
             "length": r["length"],
             "predicted_shape_change_D_norm": r["predicted_shape_change_D_norm"],
             "applicability": r["applicability"]}
            for r in rows
        ],
        "leading": next((r for r in rows if r["is_leading"]), rows[0]),
        "disclaimer": FOLDING_DISCLAIMER,
        "note": PREDICTION_NOTE,
    }
    (outdir / "predictions.json").write_text(json.dumps(predictions, indent=2) + "\n")

    _write_plan_md(outdir / "plan.md", pid, name, kind, len(seq), parent_appl, rows)
    return {"parent_id": pid, "n_shortlist": len(rows),
            "parent_applicability": parent_appl["overall"], "outdir": str(outdir)}


def _write_plan_md(path, pid, name, kind, n, parent_appl, rows):
    L = [
        f"# Wet-lab test plan — {pid} ({name})\n",
        f"> {FOLDING_DISCLAIMER}\n",
        f"Parent: **{pid}** ({kind}, n={n}). Parent applicability: "
        f"**{parent_appl['overall']}**"
        + (f" ({', '.join(r['rule'] for r in parent_appl['rules_fired'])})"
           if parent_appl["rules_fired"] else "")
        + ". Candidates are ranked by **predicted shape change** (lower = predicted "
        "better); this is a hypothesis to TEST, not a result.\n",
        "| rank | keep positions | length | length reduction | predicted shape change | "
        "applicability | sequence |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        star = " (leading)" if r["is_leading"] else ""
        L.append(
            f"| {r['rank']}{star} | {r['start']}-{r['end']} | {r['length']} | "
            f"{r['length_reduction']:.3f} | {r['predicted_shape_change_D_norm']:.4f} | "
            f"{r['applicability']} | `{r['sequence']}` |"
        )
    L += [
        "\nSynthesize each sequence above plus the **full-length parent** (positive "
        "control) and a **scrambled** version of the parent (negative control). Measure "
        "binding for all under identical conditions, then compare each truncation to the "
        "parent. See `docs/WETLAB_PROTOCOL.md` for the procedure and for what a result "
        "does and does not show. The predicted ranking is frozen in `predictions.json`; "
        "register it before testing.\n",
    ]
    Path(path).write_text("\n".join(L) + "\n")


def write_protocol(out_doc="docs/WETLAB_PROTOCOL.md") -> str:
    """Write the generic wet-lab protocol (template; honest about interpretation)."""
    L = [
        "# Wet-lab protocol for testing an aptrunc plan\n",
        f"> {FOLDING_DISCLAIMER}\n",
        "`aptrunc` predicts, from secondary-structure folding, which terminal truncations "
        "change a parent aptamer's predicted shape the least (lower predicted shape change "
        "= predicted better). That is a HYPOTHESIS. This protocol tests it. A truncation "
        "keeping its binding is evidence about binding; the prediction alone is not.\n",
        "## 1. Design (done by aptrunc)",
        "- Take `plan.csv` for the parent: it lists the shortlisted truncations (kept "
        "positions, length, sequence) ranked by predicted shape change, each with an "
        "applicability flag.",
        "- Register `predictions.json` (the frozen predicted ranking) BEFORE any assay, so "
        "the prediction cannot be retrofitted to the result.\n",
        "## 2. Synthesize",
        "- Each shortlisted truncation.",
        "- The **full-length parent** (positive control).",
        "- A **scrambled parent** of the same length/base composition (negative control).",
        "- Use the same chemistry as the parent (DNA vs RNA; keep any required "
        "modifications). Do not mix DNA and RNA in one construct.\n",
        "## 3. Assay (use the parent paper's method and buffer)",
        "- Measure the dissociation constant (Kd) of every construct against the target "
        "under ONE identical buffer and temperature (e.g. ITC or BLI, matching the "
        "parent's source paper). Run replicates.",
        "- Keep the target, buffer, salt, and temperature identical across constructs so "
        "only the sequence differs.\n",
        "## 4. Read out (pre-registered)",
        "- For each truncation compute the ratio Kd(truncation) / Kd(parent). Call it a "
        "success if the ratio stays within the threshold fixed in `PREREG.md` (the project "
        "uses a primary ratio of 2.0). Censored / no-binding cases follow the PREREG rule.",
        "- Compare the OBSERVED success ordering to the frozen predicted ranking. Agreement "
        "is evidence the predicted shape change tracks tolerated truncation; disagreement "
        "is equally informative.\n",
        "## 5. Interpretation and caveats",
        "- A good predicted shape change does NOT mean the truncation binds; only the assay "
        "shows that. A poor predicted shape change does not rule binding out either.",
        "- Parents flagged by `aptrunc check` (e.g. G-quadruplex: CAP, BP60) may not fold "
        "as the canonical model assumes, so their predictions are weaker (see "
        "`docs/APPLICABILITY.md`). Prefer independent structure probing for those.",
        "- With only a few parents the project-level decision rule has low power "
        "(`docs/POWER_STUDY.md`, `docs/UT_POWER_PROJECTION.md`); treat a single parent's "
        "result as a case study, not a general claim.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def generate_examples(cfg_path="config.yaml", data_dir="data",
                      diag_path="configs/diagnostics.yaml",
                      examples_root="docs/plans", parents=("CAP", "BP60")) -> dict:
    """Write docs/WETLAB_PROTOCOL.md + example plans for CAP and BP60 under docs/plans/."""
    from .pair_information import load_parent_seq

    write_protocol()
    out = {}
    for pid in parents:
        cfg = load_config(cfg_path)
        seq, name, kind = load_parent_seq(pid, data_dir)
        out[pid] = build_plan(seq, name, pid, kind, cfg, cfg_path, diag_path,
                              Path(examples_root) / pid)
    return out


def main(argv=None):
    """`python -m aptrunc.plan` writes the protocol + CAP/BP60 example plans."""
    generate_examples()
    print("wrote docs/WETLAB_PROTOCOL.md and docs/plans/{CAP,BP60}/")


if __name__ == "__main__":
    main()
