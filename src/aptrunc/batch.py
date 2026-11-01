"""Phase C6: `aptrunc batch --fasta` — run the label-free pipeline over many sequences.

Reads a FASTA file, folds/scores each sequence's terminal truncations (reusing the
pipeline), and writes one combined summary row per sequence: leading candidate, knee
prominence, and the applicability flag. No outcome label / affinity value is read. With
--full it also writes the usual per-sequence run outputs.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

from . import applicability, pipeline
from .config import load_config

DISCLAIMER = ("Computer predictions of folding. They do not show that a shortened aptamer "
              "binds its target.")
VALID = {"DNA": set("ACGT"), "RNA": set("ACGU")}


def parse_fasta(path) -> list:
    """Parse a FASTA file into [(id, sequence)] (multi-line sequences supported)."""
    records, rid, parts = [], None, []
    for raw in Path(path).read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if rid is not None:
                records.append((rid, "".join(parts)))
            rid = line[1:].strip().split()[0] if len(line) > 1 else f"seq{len(records)}"
            parts = []
        else:
            parts.append(line)
    if rid is not None:
        records.append((rid, "".join(parts)))
    return records


def infer_kind(seq: str, default="DNA") -> str:
    """Infer DNA vs RNA from the alphabet: U -> RNA, T -> DNA, else default."""
    s = seq.upper()
    if "U" in s and "T" not in s:
        return "RNA"
    if "T" in s and "U" not in s:
        return "DNA"
    return default


def _one(cfg, rid, seq, kind, diag_path):
    cfg.folding.kind_default = kind
    pf, cand = pipeline.score_all_candidates(cfg, seq)
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    lr = cand.iloc[ens["leading_global"]]
    thr = applicability.load_thresholds(diag_path)
    appl = applicability.check(seq, kind, thr, pf=pf)
    return {
        "id": rid,
        "kind": kind,
        "n": len(seq),
        "n_candidates": int(len(cand)),
        "leading_start": int(lr["start"]),
        "leading_end": int(lr["end"]),
        "leading_length": int(lr["length"]),
        "knee_prominence": round(float(ens["lead"]["prominence"]), 4),
        "has_knee": bool(ens["lead"]["has_knee"]),
        "applicability": appl["overall"],
    }


def run_batch(fasta_path, cfg, cfg_path, outdir="results/batch",
              diag_path="configs/diagnostics.yaml", kind=None, full=False,
              progress=False) -> dict:
    """Run every FASTA record; write batch_summary.csv/json; return the summary."""
    records = parse_fasta(fasta_path)
    if not records:
        raise SystemExit(f"no sequences found in {fasta_path}")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rows, errors = [], []
    for rid, seq in records:
        s = seq.upper()
        k = (kind or infer_kind(s)).upper()
        bad = sorted(set(s) - VALID[k])
        if not s or bad:
            errors.append({"id": rid, "error": f"illegal {k} chars {''.join(bad)}"
                           if bad else "empty sequence"})
            continue
        if len(s) < cfg.candidates.min_length + 1:
            errors.append({"id": rid, "error": f"too short (<{cfg.candidates.min_length + 1})"})
            continue
        cfg2 = load_config(cfg_path)
        rows.append(_one(cfg2, rid, s, k, diag_path))
        if full:
            from .cli import run_parent

            cfg3 = load_config(cfg_path)
            cfg3.folding.kind_default = k
            run_parent(s, rid, rid, cfg3, cfg_path, outdir / rid, progress=progress)

    if rows:
        with open(outdir / "batch_summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    summary = {"disclaimer": DISCLAIMER, "n_input": len(records),
               "n_scored": len(rows), "n_errors": len(errors),
               "results": rows, "errors": errors}
    (outdir / "batch_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary
