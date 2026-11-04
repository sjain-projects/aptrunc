"""CLI + pipeline orchestration (CONTEXT 5.5).

`python -m aptrunc.cli run --parent CAP` (or --parent-csv / --sequence) folds the
parent, scores every terminal candidate by both methods (ensemble and MFE), and
writes per-method candidate tables, frontier tables, shortlists, and plots under
the output dir, plus a run manifest. This uses NO outcome labels, so it is
allowed on the real parents. The evaluator (labels, M5) lives in evaluate.py and
is gated on a frozen PREREG.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np


def _require_exploratory(name: str) -> None:
    """Quarantine gate (Phase 0 audit). The learned / synthetic-label modules conflict with
    the project's hard scope limits (no ML, no learned heads, no synthetic-label training),
    so their CLI commands refuse to run unless APTRUNC_ALLOW_EXPLORATORY=1 is set. Default
    OFF. Nothing is deleted; see docs/AUDIT.md section 3."""
    if os.environ.get("APTRUNC_ALLOW_EXPLORATORY") != "1":
        raise SystemExit(
            f"'{name}' is QUARANTINED: it uses learned / synthetic-label methods that are "
            "out of scope for this physics-only project (see docs/AUDIT.md). To run it "
            "anyway for exploratory purposes, set APTRUNC_ALLOW_EXPLORATORY=1."
        )

from .config import load_config, config_hash
from .manifest import build_manifest, write_manifest
from .generate import retained_indices
from . import pipeline, score, plots

VALID_DNA = set("ACGT")
VALID_RNA = set("ACGU")
MAX_LEN = 300


def load_parent_row(parent_id: str, data_dir: str = "data") -> dict:
    """Read one parent row from data/parents.csv (reading only; no labels)."""
    path = Path(data_dir) / "parents.csv"
    for r in csv.DictReader(open(path)):
        if r["parent_id"].upper() == parent_id.upper():
            return r
    raise SystemExit(f"parent {parent_id!r} not found in {path}")


def validate_sequence(seq: str, kind: str, min_length: int) -> str:
    """Normalize + validate an input sequence; raise ValueError with a clear
    message on illegal characters, mixed alphabet, or out-of-range length."""
    s = seq.strip().upper()
    if not s:
        raise ValueError("empty sequence")
    allowed = VALID_DNA if kind == "DNA" else VALID_RNA
    bad = sorted(set(s) - allowed)
    if bad:
        other = "U" if kind == "DNA" else "T"
        if other in bad:
            raise ValueError(
                f"{kind} sequence contains {other!r}; this looks like mixed "
                f"DNA/RNA. Use --kind {'RNA' if kind == 'DNA' else 'DNA'} or fix the input."
            )
        raise ValueError(
            f"illegal characters for {kind}: {''.join(bad)} "
            f"(allowed: {''.join(sorted(allowed))})"
        )
    if len(s) < min_length + 1:
        raise ValueError(
            f"sequence length {len(s)} < min_length+1 ({min_length + 1}); "
            f"no truncation candidate would exist"
        )
    if len(s) > MAX_LEN:
        raise ValueError(
            f"sequence length {len(s)} > {MAX_LEN} nt (too long for this tool)"
        )
    return s


def run_parent(
    seq: str,
    name: str,
    parent_id: str,
    cfg,
    cfg_path: str,
    outdir: Path,
    progress: bool = False,
    constraints: dict = None,
) -> dict:
    pf, cand = pipeline.score_all_candidates(cfg, seq, progress=progress)
    from . import constraints as constraints_mod

    if constraints_mod.is_active(constraints):
        cand = constraints_mod.apply(cand, constraints)
    kind, temp, salt = (
        cfg.folding.kind_default,
        cfg.folding.temperature_C,
        cfg.folding.salt_molar,
    )

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary = {
        "parent_id": parent_id,
        "name": name,
        "n": len(seq),
        "kind": kind,
        "param_set": pf.param_set,
        "n_candidates": int(len(cand)),
        "min_length": cfg.candidates.min_length,
        "methods": {},
    }

    for method, col in [("ensemble", "D_ensemble"), ("mfe", "D_mfe")]:
        a = pipeline.analyze_method(cfg, cand, col)
        L, Dn, tier, mask, udist = (
            a["L_scaled"],
            a["D_norm"],
            a["tier"],
            a["mask"],
            a["udist"],
        )
        lead, leading_global, ranks = a["lead"], a["leading_global"], a["ranks"]

        df = cand.copy()
        df["D_raw"] = cand[col]
        df["D_norm"] = Dn
        df["L_scaled"] = L
        df["tier"] = tier
        df["on_frontier"] = mask
        df["utopia_dist"] = udist
        df["rank"] = ranks

        shortlist = pipeline.build_shortlist(cfg, cand, col, a)

        df.to_csv(outdir / f"{method}_candidates.csv", index=False)
        df[mask].sort_values("L_scaled").to_csv(
            outdir / f"{method}_frontier.csv", index=False
        )

        plots.frontier_plot(
            outdir / f"frontier_{method}.png",
            L,
            Dn,
            mask,
            leading_global,
            lead["leading_kind"],
            lead["prominence"],
            method,
            name,
        )
        lr = df.iloc[leading_global]
        ridx = retained_indices(int(lr["start"]), int(lr["end"]))
        rr = score.score_candidate(pf, seq, ridx, kind, temp, salt)
        tvd_i = (
            rr["tvd_ensemble"]
            if method == "ensemble"
            else score.score_mfe(pf, rr["cand_fold"], ridx)[0]
        )
        plots.per_position_plot(
            outdir / f"per_position_{method}.png",
            ridx + 1,
            tvd_i,
            name,
            f"{int(lr['start'])}-{int(lr['end'])}",
            method,
        )

        with open(outdir / f"shortlist_{method}.json", "w") as f:
            json.dump(
                {
                    "parent_id": parent_id,
                    "method": method,
                    "leading_candidate": {
                        "kind": lead["leading_kind"],
                        "start": int(lr["start"]),
                        "end": int(lr["end"]),
                        "length": int(lr["length"]),
                    },
                    "knee_prominence": round(lead["prominence"], 6),
                    "has_knee": bool(lead["has_knee"]),
                    "clear_knee": lead["clear_knee"],
                    "knee_reason": lead.get("reason", ""),
                    "shortlist": shortlist,
                    "parameters": {
                        "kind": kind,
                        "param_set": pf.param_set,
                        "temperature_C": temp,
                        "salt_molar": salt,
                        "min_length": cfg.candidates.min_length,
                        "normalization": cfg.selection.normalization,
                    },
                },
                f,
                indent=2,
            )

        summary["methods"][method] = {
            "leading": f"{int(lr['start'])}-{int(lr['end'])}",
            "leading_kind": lead["leading_kind"],
            "knee_prominence": round(lead["prominence"], 4),
            "has_knee": bool(lead["has_knee"]),
            "n_frontier": int(mask.sum()),
        }

    man = build_manifest(config_hash(cfg_path), cfg.seed, param_set=pf.param_set)
    man["run"] = summary
    write_manifest(outdir / "manifest.json", man)
    return summary


def _resolve_inputs(args, cfg):
    """Yield (seq, name, parent_id, kind) from --parent / --parent-csv / --sequence."""
    if args.parent:
        row = load_parent_row(args.parent, args.data_dir)
        yield (
            row["sequence"].strip().upper(),
            row["name"],
            row["parent_id"],
            row.get("kind", cfg.folding.kind_default).strip().upper(),
        )
    elif args.parent_csv:
        for r in csv.DictReader(open(args.parent_csv)):
            kind = r.get("kind", cfg.folding.kind_default).strip().upper()
            seq = validate_sequence(r["sequence"], kind, cfg.candidates.min_length)
            yield seq, r.get("name", r["id"]), r["id"], kind
    elif args.sequence:
        kind = (args.kind or cfg.folding.kind_default).upper()
        seq = validate_sequence(args.sequence, kind, cfg.candidates.min_length)
        yield seq, args.name, args.name, kind
    else:
        raise SystemExit("provide --parent, --parent-csv, or --sequence")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="aptrunc")
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="score + rank truncations for a parent (no labels)")
    r.add_argument("--parent", help="parent_id in data/parents.csv (e.g. CAP, BP60)")
    r.add_argument("--parent-csv", help="CSV with columns id, kind, sequence")
    r.add_argument("--sequence", help="raw sequence (use with --kind and --name)")
    r.add_argument("--kind", choices=["DNA", "RNA"], help="alphabet for --sequence")
    r.add_argument("--name", default="custom", help="display name for --sequence")
    r.add_argument("--min-length", type=int, help="override candidates.min_length")
    r.add_argument("--seed", type=int, help="override seed")
    r.add_argument("--config", default="config.yaml")
    r.add_argument("--data-dir", default="data")
    r.add_argument("--out", default="results")
    r.add_argument("--quiet", action="store_true", help="suppress the progress bar")
    r.add_argument(
        "--consensus", action="store_true",
        help="also rank across folding temperatures (writes consensus.json + CSV)",
    )
    r.add_argument("--keep", help="constraint: candidate must RETAIN positions START-END")
    r.add_argument("--max-length", dest="max_length_c", type=int,
                   help="constraint: only candidates with kept length <= this")
    r.add_argument("--trim-primers", action="store_true",
                   help="constraint: remove both primer regions (needs --parent primers)")

    rp = sub.add_parser("report", help="write a self-contained HTML report (no labels)")
    rp.add_argument("--parent", help="parent_id in data/parents.csv")
    rp.add_argument("--parent-csv", help="CSV with columns id, kind, sequence")
    rp.add_argument("--sequence", help="raw sequence (use with --kind and --name)")
    rp.add_argument("--kind", choices=["DNA", "RNA"], help="alphabet for --sequence")
    rp.add_argument("--name", default="custom", help="display name for --sequence")
    rp.add_argument("--min-length", type=int, help="override candidates.min_length")
    rp.add_argument("--config", default="config.yaml")
    rp.add_argument("--data-dir", default="data")
    rp.add_argument("--out", default="results")

    fp = sub.add_parser("figures", help="generate poster figures (no outcome labels)")
    fp.add_argument("--parent", help="parent_id in data/parents.csv")
    fp.add_argument("--sequence", help="raw sequence (use with --kind and --name)")
    fp.add_argument("--kind", choices=["DNA", "RNA"], help="alphabet for --sequence")
    fp.add_argument("--name", default="custom", help="display name for --sequence")
    fp.add_argument("--parent-csv", help=argparse.SUPPRESS)
    fp.add_argument(
        "--all", action="store_true", help="CAP, BP60, KAN, toy DNA, toy RNA"
    )
    fp.add_argument("--config", default="config.yaml")
    fp.add_argument("--data-dir", default="data")
    fp.add_argument("--out", default="figures")

    vd = sub.add_parser("validate-data", help="validate data/ integrity (reads only)")
    vd.add_argument("--data-dir", default="data")

    dr = sub.add_parser(
        "dryrun", help="SYNTHETIC dry-run evaluation report (no real Kd)"
    )
    dr.add_argument("--out", default="results")
    dr.add_argument(
        "--scenario",
        default="ensemble_truth",
        choices=["null", "ensemble_truth", "mfe_truth", "length_truth"],
    )
    dr.add_argument("--noise", type=float, default=1.0)
    dr.add_argument("--seed", type=int, default=20261031)
    dr.add_argument("--config", default="config.yaml")
    dr.add_argument("--data-dir", default="data")

    dg = sub.add_parser(
        "disagree", help="ensemble-vs-MFE disagreement diagnostic (no labels)"
    )
    dg.add_argument("--parent", help="parent_id in data/parents.csv (e.g. CAP, BP60)")
    dg.add_argument("--parent-csv", help="CSV with columns id, kind, sequence")
    dg.add_argument("--sequence", help="raw sequence (use with --kind and --name)")
    dg.add_argument("--kind", choices=["DNA", "RNA"], help="alphabet for --sequence")
    dg.add_argument("--name", default="custom", help="display name for --sequence")
    dg.add_argument("--min-length", type=int, help="override candidates.min_length")
    dg.add_argument("--seed", type=int, help="override seed")
    dg.add_argument("--config", default="config.yaml")
    dg.add_argument("--data-dir", default="data")
    dg.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    dg.add_argument("--out", default="results")
    dg.add_argument(
        "--all",
        action="store_true",
        help="run CAP, BP60, KAN + both toys and (re)write docs/DISAGREEMENT.md",
    )
    dg.add_argument("--quiet", action="store_true", help="suppress the progress bar")

    sg = sub.add_parser(
        "screen",
        help="screen candidate parents by ensemble-vs-MFE disagreement (no labels)",
    )
    sg.add_argument(
        "--candidates",
        required=True,
        help="CSV with columns id, kind, sequence[, measured_variants]",
    )
    sg.add_argument("--config", default="config.yaml")
    sg.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    sg.add_argument("--min-length", type=int, help="override candidates.min_length")
    sg.add_argument("--out", default="results/screen")
    sg.add_argument("--quiet", action="store_true", help="suppress the progress bar")

    ui = sub.add_parser(
        "ut-ingest",
        help="ingest the UTexas workbook into a label-blind clean CSV (no affinities)",
    )
    ui.add_argument(
        "--workbook",
        default="data/ut/raw/UTexas Aptamer Database dataset_Sept2023.xlsx",
    )
    ui.add_argument("--aptadb", default=None,
                    help="AptaDB CSV directory; writes docs/APTADB_SCHEMA.md (schema only)")
    ui.add_argument("--out-clean", default="data/ut/ut_aptamers_clean.csv")
    ui.add_argument("--out-sealed", default="data/ut/sealed/ut_affinity_sealed.csv")

    um = sub.add_parser(
        "ut-mine", help="mine truncation leads from the UTexas clean CSV (label-blind)"
    )
    um.add_argument("--clean", default="data/ut/ut_aptamers_clean.csv")
    um.add_argument("--out", default="data/ut/ut_leads.csv")

    us = sub.add_parser(
        "ut-screen",
        help="rank UTexas leads by coordinates-only disagreement + reconcile with AptaDB",
    )
    us.add_argument("--clean", default="data/ut/ut_aptamers_clean.csv")
    us.add_argument("--leads", default="data/ut/ut_leads.csv")
    us.add_argument("--aptadb", default="data/private/aptadb")
    us.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    us.add_argument("--config", default="config.yaml")

    uw = sub.add_parser(
        "ut-worksheet",
        help="write a staging worksheet for new parents (seeded from UTexas leads)",
    )
    uw.add_argument("--clean", default="data/ut/ut_aptamers_clean.csv")
    uw.add_argument("--leads", default="data/ut/ut_leads.csv")
    uw.add_argument("--top", type=int, default=5, help="seed this many top parents")
    uw.add_argument("--out", default="data/staging/new_parents_worksheet.csv")

    uc = sub.add_parser(
        "ut-check-worksheet",
        help="validate a filled staging worksheet (label-blind; refuses affinity columns)",
    )
    uc.add_argument("--worksheet", required=True)
    uc.add_argument("--parents", default="data/parents.csv")
    uc.add_argument("--min-length", type=int, default=15)

    ig = sub.add_parser(
        "igem-package",
        help="write docs/IGEM_CURRENT_WORK.md + 4 captioned figures (no labels)",
    )
    ig.add_argument("--config", default="config.yaml")
    ig.add_argument("--data-dir", default="data")
    ig.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    ig.add_argument("--out", default="docs/igem_figures")
    ig.add_argument("--doc", default="docs/IGEM_CURRENT_WORK.md")
    ig.add_argument("--quiet", action="store_true", help="suppress the progress bar")

    pl = sub.add_parser(
        "plan",
        help="wet-lab test plan + frozen predictions for a parent (no labels)",
    )
    pl.add_argument("--parent", help="parent_id in data/parents.csv (e.g. CAP, BP60)")
    pl.add_argument("--sequence", help="raw sequence (use with --kind and --name)")
    pl.add_argument("--kind", choices=["DNA", "RNA"], help="alphabet for --sequence")
    pl.add_argument("--name", default="custom", help="display name for --sequence")
    pl.add_argument("--size", type=int, help="shortlist size (default config value)")
    pl.add_argument("--all", action="store_true",
                    help="write docs/WETLAB_PROTOCOL.md + CAP/BP60 example plans")
    pl.add_argument("--config", default="config.yaml")
    pl.add_argument("--data-dir", default="data")
    pl.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    pl.add_argument("--out", default="results/plan")

    ml = sub.add_parser(
        "melting",
        help="predicted melting midpoint (Tm) from a folding temperature sweep (no labels)",
    )
    ml.add_argument("--parent", help="parent_id in data/parents.csv (e.g. CAP, BP60)")
    ml.add_argument("--sequence", help="raw sequence (use with --kind)")
    ml.add_argument("--kind", choices=["DNA", "RNA"], help="alphabet for --sequence")
    ml.add_argument("--name", default="query", help="display name for --sequence")
    ml.add_argument("--all", action="store_true",
                    help="run CAP, BP60, KAN and (re)write docs/MELTING.md")
    ml.add_argument("--config", default="config.yaml")
    ml.add_argument("--data-dir", default="data")

    dv = sub.add_parser(
        "divergence",
        help="KL/JS divergences + Pinsker on the disruption distributions (no labels)",
    )
    dv.add_argument("--config", default="config.yaml")
    dv.add_argument("--data-dir", default="data")
    dv.add_argument("--out-doc", default="docs/DIVERGENCES.md")

    ws = sub.add_parser(
        "wasserstein",
        help="EXPLORATORY Wasserstein 'stretch' lens vs the TVD score (no labels)",
    )
    ws.add_argument("--config", default="config.yaml")
    ws.add_argument("--data-dir", default="data")
    ws.add_argument("--out-doc", default="docs/WASSERSTEIN.md")

    va = sub.add_parser(
        "variance",
        help="variance decomposition of D over candidate x temperature (no labels)",
    )
    va.add_argument("--parent", help="parent_id in data/parents.csv")
    va.add_argument("--all", action="store_true",
                    help="run CAP, BP60, KAN and (re)write docs/VARIANCE_DECOMPOSITION.md")
    va.add_argument("--config", default="config.yaml")
    va.add_argument("--data-dir", default="data")

    bay = sub.add_parser(
        "bayes",
        help="Bayesian hierarchical model + SYNTHETIC coverage check (no real labels)",
    )
    bay.add_argument("--out-doc", default="docs/BAYES_MODEL.md")

    md = sub.add_parser(
        "ml-design",
        help="constrained learning + learning curves on SYNTHETIC labels (no real Kd)",
    )
    md.add_argument("--parent", default="CAP", help="parent_id for the demo")
    md.add_argument("--config", default="config.yaml")
    md.add_argument("--data-dir", default="data")

    af = sub.add_parser(
        "affinity-fold",
        help="EXPLORATORY affinity-fold predictor on SYNTHETIC labels (no real Kd)",
    )
    af.add_argument("--parent", help="parent_id in data/parents.csv")
    af.add_argument("--all", action="store_true",
                    help="write docs/AFFINITY_FOLD.md + PREREG_ADDENDUM_DRAFT.md")
    af.add_argument("--config", default="config.yaml")
    af.add_argument("--data-dir", default="data")

    pp = sub.add_parser(
        "power-projection",
        help="project the PREREG rule's power vs number of parents (SYNTHETIC labels)",
    )
    pp.add_argument("--config", default="config.yaml")
    pp.add_argument("--data-dir", default="data")
    pp.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    pp.add_argument("--out-doc", default="docs/UT_POWER_PROJECTION.md")

    bt = sub.add_parser(
        "batch",
        help="run the label-free pipeline over a FASTA of sequences (no labels)",
    )
    bt.add_argument("--fasta", required=True, help="FASTA file of sequences")
    bt.add_argument("--kind", choices=["DNA", "RNA"],
                    help="force alphabet (default: infer per sequence)")
    bt.add_argument("--full", action="store_true",
                    help="also write full per-sequence run outputs")
    bt.add_argument("--config", default="config.yaml")
    bt.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    bt.add_argument("--out", default="results/batch")
    bt.add_argument("--quiet", action="store_true", help="suppress the progress bar")

    ck = sub.add_parser(
        "check",
        help="applicability check: flag sequences where the folding model may not apply",
    )
    ck.add_argument("--parent", help="parent_id in data/parents.csv (e.g. CAP, BP60)")
    ck.add_argument("--parent-csv", help="CSV with columns id, kind, sequence")
    ck.add_argument("--sequence", help="raw sequence (use with --kind)")
    ck.add_argument("--kind", choices=["DNA", "RNA"], help="alphabet for --sequence")
    ck.add_argument("--name", default="query", help="display name for --sequence")
    ck.add_argument("--no-fold", action="store_true",
                    help="cheap checks only (skip folding and disagreement)")
    ck.add_argument("--all", action="store_true",
                    help="run CAP, BP60, KAN + examples and (re)write docs/APPLICABILITY.md")
    ck.add_argument("--config", default="config.yaml")
    ck.add_argument("--data-dir", default="data")
    ck.add_argument("--diagnostics", default="configs/diagnostics.yaml")

    args = ap.parse_args(argv)
    if args.cmd == "ut-ingest":
        from . import ut_ingest

        summary = ut_ingest.ingest(
            args.workbook, args.out_clean, args.out_sealed, aptadb_dir=args.aptadb
        )
        print(json.dumps(summary, indent=2))
        return
    if args.cmd == "ut-mine":
        from . import ut_mine

        summary = ut_mine.mine(args.clean, args.out)
        print(json.dumps(summary, indent=2))
        return
    if args.cmd == "ut-screen":
        from . import ut_screen

        summary = ut_screen.screen(
            args.clean, args.leads, args.diagnostics, args.aptadb, args.config
        )
        print(json.dumps(summary, indent=2))
        return
    if args.cmd == "ut-worksheet":
        from . import ut_worksheet

        summary = ut_worksheet.write_worksheet(args.out, args.clean, args.leads, args.top)
        print(json.dumps(summary, indent=2))
        return
    if args.cmd == "ut-check-worksheet":
        from . import ut_worksheet

        report = ut_worksheet.check_worksheet(
            args.worksheet, args.parents, args.min_length
        )
        print(json.dumps(report, indent=2))
        raise SystemExit(0 if report["ok"] else 1)
    if args.cmd == "igem-package":
        from . import igem

        cfg = load_config(args.config)
        igem.build(
            cfg, args.config, data_dir=args.data_dir, outdir=args.out, doc=args.doc,
            diagnostics_path=args.diagnostics, progress=not args.quiet,
        )
        print(f"wrote {args.doc} and figures to {args.out}")
        return
    if args.cmd == "plan":
        from . import plan as plan_mod

        if args.all:
            out = plan_mod.generate_examples(args.config, args.data_dir, args.diagnostics)
            print(json.dumps({"wrote": "docs/WETLAB_PROTOCOL.md + docs/plans/",
                              "parents": list(out)}, indent=2))
            return
        cfg = load_config(args.config)
        if args.parent:
            row = load_parent_row(args.parent, args.data_dir)
            seq = row["sequence"].strip().upper()
            kind = row.get("kind", cfg.folding.kind_default).strip().upper()
            name, pid = row["name"], row["parent_id"]
        elif args.sequence:
            kind = (args.kind or cfg.folding.kind_default).upper()
            seq = validate_sequence(args.sequence, kind, cfg.candidates.min_length)
            name = pid = args.name
        else:
            raise SystemExit("provide --parent, --sequence, or --all")
        outdir = Path(args.out) / pid
        summary = plan_mod.build_plan(seq, name, pid, kind, cfg, args.config,
                                      args.diagnostics, outdir, size=args.size)
        print(json.dumps(summary, indent=2))
        return
    if args.cmd == "divergence":
        from . import divergence

        path = divergence.generate_report(args.config, args.data_dir, args.out_doc)
        print(f"wrote {path}")
        return
    if args.cmd == "wasserstein":
        from . import wasserstein

        path = wasserstein.generate_report(args.config, args.data_dir, args.out_doc)
        print(f"wrote {path}")
        return
    if args.cmd == "variance":
        from . import variance
        from .pair_information import load_parent_seq

        if args.all:
            path = variance.generate_report(args.config, args.data_dir)
            print(f"wrote {path}")
            return
        if not args.parent:
            raise SystemExit("provide --parent or --all")
        cfg = load_config(args.config)
        seq, name, kind = load_parent_seq(args.parent, args.data_dir)
        print(json.dumps({"parent_id": args.parent,
                          **variance.analyze_sequence(seq, kind, cfg)}, indent=2))
        return
    if args.cmd == "bayes":
        _require_exploratory("bayes")
        from . import bayes

        path = bayes.generate_report(args.out_doc)
        print(f"wrote {path}")
        return
    if args.cmd == "ml-design":
        _require_exploratory("ml-design")
        from . import ml_design

        path = ml_design.generate_report(args.config, args.data_dir, parent=args.parent)
        print(f"wrote {path}, docs/DATA_REQUIREMENTS.md, ML_PREREG_ADDENDUM_DRAFT.md")
        return
    if args.cmd == "affinity-fold":
        _require_exploratory("affinity-fold")
        from . import affinity_fold
        from .pair_information import load_parent_seq

        if args.all:
            path = affinity_fold.generate_report(args.config, args.data_dir)
            print(f"wrote {path} and PREREG_ADDENDUM_DRAFT.md")
            return
        if not args.parent:
            raise SystemExit("provide --parent or --all")
        cfg = load_config(args.config)
        seq, name, kind = load_parent_seq(args.parent, args.data_dir)
        print(json.dumps({"parent_id": args.parent,
                          **affinity_fold.demo(cfg, seq, kind)}, indent=2))
        return
    if args.cmd == "power-projection":
        _require_exploratory("power-projection")
        from . import power_projection as ppmod

        cfg = load_config(args.config)
        s = ppmod.load_settings(args.diagnostics)
        result = ppmod.project(
            cfg, args.data_dir, ks=s["ks"], noises=s["noises"], scenario=s["scenario"],
            n_sims=s["n_sims"], n_boot=s["n_boot"], seed=s["seed"],
        )
        docdir = Path(args.out_doc).parent
        ppmod.write_json(result, docdir / "ut_power_projection.json")
        ppmod.figure(result, docdir / "ut_power_projection.png")
        ppmod.write_doc(result, args.out_doc)
        print(f"wrote {args.out_doc}, ut_power_projection.png, .json")
        return
    if args.cmd == "batch":
        from . import batch

        cfg = load_config(args.config)
        summary = batch.run_batch(
            args.fasta, cfg, args.config, outdir=args.out,
            diag_path=args.diagnostics, kind=args.kind, full=args.full,
            progress=not args.quiet,
        )
        print(json.dumps({k: summary[k] for k in
                          ("n_input", "n_scored", "n_errors", "results", "errors")},
                         indent=2))
        return
    if args.cmd == "melting":
        from . import melting

        if args.all:
            path = melting.generate_report(args.config, args.data_dir)
            print(f"wrote {path}")
            return
        cfg = load_config(args.config)
        if args.parent:
            row = load_parent_row(args.parent, args.data_dir)
            seq = row["sequence"].strip().upper()
            kind = row.get("kind", "DNA").strip().upper()
            name = row["parent_id"]
            cfg.folding.kind_default = kind
            res = melting.analyze_parent_and_leading(seq, kind, cfg)
            print(json.dumps({"name": name, **res}, indent=2))
        elif args.sequence:
            kind = (args.kind or "DNA").upper()
            res = melting.analyze(args.sequence.strip().upper(), kind)
            print(json.dumps({"name": args.name, **res}, indent=2))
        else:
            raise SystemExit("provide --parent, --sequence, or --all")
        return
    if args.cmd == "check":
        from . import applicability

        if args.all:
            path = applicability.generate_report(
                args.config, args.data_dir, args.diagnostics
            )
            print(f"wrote {path}")
            return
        thr = applicability.load_thresholds(args.diagnostics)
        # resolve inputs WITHOUT the run-time min-length gate (short seqs are the point)
        queries = []  # (name, kind, seq)
        if args.parent:
            row = load_parent_row(args.parent, args.data_dir)
            queries.append((row["parent_id"], row.get("kind", "DNA").strip().upper(),
                            row["sequence"].strip().upper()))
        elif args.parent_csv:
            for r in csv.DictReader(open(args.parent_csv)):
                queries.append((r.get("name", r["id"]),
                                r.get("kind", "DNA").strip().upper(),
                                r["sequence"].strip().upper()))
        elif args.sequence:
            queries.append((args.name, (args.kind or "DNA").upper(),
                            args.sequence.strip().upper()))
        else:
            raise SystemExit("provide --parent, --parent-csv, --sequence, or --all")
        cfg = load_config(args.config)
        for name, kind, seq in queries:
            if args.no_fold:
                res = applicability.check(seq, kind, thr)
            else:
                res = applicability.check_sequence(
                    seq, kind, cfg=load_config(args.config), diag_path=args.diagnostics
                )
            print(json.dumps({"name": name, "kind": kind, "length": len(seq), **res},
                             indent=2))
        return
    if args.cmd == "validate-data":
        from . import validate_data

        raise SystemExit(validate_data.print_report(args.data_dir))
    if args.cmd == "dryrun":
        from . import dryrun

        cfg = load_config(args.config)
        res = dryrun.build_dryrun(
            cfg, args.data_dir, seed=args.seed, scenario=args.scenario, noise=args.noise
        )
        outdir = Path(args.out)
        outdir.mkdir(parents=True, exist_ok=True)
        path = outdir / "dryrun.html"
        path.write_text(dryrun.render_html(res))
        print(f"{path}  (label={res['label']}, robust={res['robust']})")
        return
    if args.cmd == "figures":
        from . import figures as figures_mod

        cfg = load_config(args.config)
        if args.all:
            stems = figures_mod.generate_all(cfg, args.out, data_dir=args.data_dir)
            print(f"wrote {len(stems)} figures to {args.out}")
        else:
            for seq, name, pid, kind in _resolve_inputs(args, cfg):
                res = figures_mod.generate_parent_figures(
                    seq, name, pid, kind, cfg, args.out
                )
                print(f"{pid}: {len(res['stems'])} figures -> {args.out}")
        return
    if args.cmd == "report":
        from . import report as report_mod

        cfg = load_config(args.config)
        if args.min_length is not None:
            cfg.candidates.min_length = args.min_length
        for seq, name, pid, kind in _resolve_inputs(args, cfg):
            cfg.folding.kind_default = kind
            outdir = Path(args.out) / pid
            outdir.mkdir(parents=True, exist_ok=True)
            html_text = report_mod.build_html_report(pid, name, seq, cfg, args.config)
            path = outdir / "report.html"
            path.write_text(html_text)
            print(str(path))
        return
    if args.cmd == "disagree":
        from . import disagree as disagree_mod
        from . import diagnostics as diag_mod

        cfg = load_config(args.config)
        if args.min_length is not None:
            cfg.candidates.min_length = args.min_length
        if args.seed is not None:
            cfg.seed = args.seed
        diag = diag_mod.load_diagnostics(args.diagnostics)
        if args.all:
            out_doc = disagree_mod.generate_report(
                args.config, args.data_dir, args.diagnostics, out_root=args.out
            )
            print(json.dumps({"wrote": out_doc}, indent=2))
            return
        for seq, name, pid, kind in _resolve_inputs(args, cfg):
            cfg.folding.kind_default = kind
            summary = disagree_mod.run_disagree(
                seq, name, pid, cfg, args.config, Path(args.out) / pid, diag,
                progress=not args.quiet,
            )
            print(json.dumps(summary, indent=2))
        return
    if args.cmd == "screen":
        from . import screen as screen_mod
        from . import diagnostics as diag_mod

        cfg = load_config(args.config)
        if args.min_length is not None:
            cfg.candidates.min_length = args.min_length
        diag = diag_mod.load_diagnostics(args.diagnostics)
        ranked = screen_mod.run_screen(
            cfg, args.candidates, args.out, diag, progress=not args.quiet
        )
        print(
            json.dumps(
                {
                    "out": args.out,
                    "ranking": [
                        {
                            "rank": r["rank"],
                            "id": r["id"],
                            "screening_score": r["screening_score"],
                            "basis": r["screening_basis"],
                        }
                        for r in ranked
                    ],
                },
                indent=2,
            )
        )
        return
    if args.cmd == "run":
        cfg = load_config(args.config)
        if args.min_length is not None:
            cfg.candidates.min_length = args.min_length
        if args.seed is not None:
            cfg.seed = args.seed
        from . import constraints as constraints_mod

        constraints = None
        if args.keep or args.max_length_c or args.trim_primers:
            primer5 = primer3 = None
            if args.trim_primers and args.parent:
                prow = load_parent_row(args.parent, args.data_dir)
                primer5 = int(prow["primer_5p_end"]) if prow.get("primer_5p_end") else None
                primer3 = (int(prow["primer_3p_start"])
                           if prow.get("primer_3p_start") else None)
            constraints = {
                "keep": constraints_mod.parse_keep(args.keep) if args.keep else None,
                "max_length": args.max_length_c,
                "trim_primers": args.trim_primers,
                "primer5": primer5,
                "primer3": primer3,
            }
        for seq, name, pid, kind in _resolve_inputs(args, cfg):
            cfg.folding.kind_default = kind
            outdir = Path(args.out) / pid
            summary = run_parent(
                seq, name, pid, cfg, args.config, outdir, progress=not args.quiet,
                constraints=constraints,
            )
            if constraints_mod.is_active(constraints):
                summary["constraints"] = constraints_mod.describe(constraints)
            if getattr(args, "consensus", False):
                from . import consensus as consensus_mod

                cfg.folding.kind_default = kind
                csummary = consensus_mod.run_consensus(seq, name, pid, cfg, outdir)
                summary["consensus"] = {
                    "shortlist_overlap_fraction": csummary["shortlist_overlap_fraction"],
                    "spearman_consensus_vs_single": csummary[
                        "spearman_consensus_vs_single"
                    ],
                    "leading_agrees": csummary["leading_agrees"],
                    "temperatures_C": csummary["temperatures_C"],
                }
            print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
