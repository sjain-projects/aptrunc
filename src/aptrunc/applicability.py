"""Applicability heuristics (Phase C1; shared with A3 screening).

Flags sequences where the ViennaRNA secondary-structure model is least likely to apply:
G-quadruplex motif, length out of range, low complexity, high mean positional entropy,
and high ensemble-vs-MFE disagreement. These are UNCALIBRATED heuristics (warnings), not
tuned cutoffs; thresholds live in configs/diagnostics.yaml.

Overall verdict: UNRELIABLE (G-quadruplex -> ViennaRNA cannot model it) > CAUTION > OK.
"""

from __future__ import annotations

import re

import yaml

# four G-runs of >= 2 G separated by loops of 1-7 nt (DNA or RNA)
_G4 = re.compile(r"G{2,}[ACGTU]{1,7}G{2,}[ACGTU]{1,7}G{2,}[ACGTU]{1,7}G{2,}", re.I)

DEFAULTS = {
    "min_length": 25,
    "max_length": 150,
    "mean_entropy_caution": 1.5,
    "disagreement_caution": 0.30,
    "low_complexity_distinct_3mers": 6,
}


def load_thresholds(diag_path="configs/diagnostics.yaml") -> dict:
    out = dict(DEFAULTS)
    try:
        raw = yaml.safe_load(open(diag_path)) or {}
        out.update({k: v for k, v in (raw.get("applicability") or {}).items()
                    if k in DEFAULTS})
    except FileNotFoundError:
        pass
    return out


def has_g_quadruplex(seq: str) -> bool:
    return bool(_G4.search(seq.upper()))


def distinct_3mers(seq: str) -> int:
    s = seq.upper()
    return len({s[i:i + 3] for i in range(max(0, len(s) - 2))})


def is_low_complexity(seq: str, max_distinct=6) -> bool:
    return len(seq) >= 3 and distinct_3mers(seq) <= max_distinct


def check(seq, kind="DNA", thresholds=None, pf=None, headline=None) -> dict:
    """Applicability verdict for one sequence. `pf` (a FoldResult) enables the mean-entropy
    rule; `headline` (ensemble-vs-MFE disagreement in [0,1]) enables the disagreement rule.
    Both are optional so cheap checks run without folding."""
    t = thresholds or dict(DEFAULTS)
    fired = []  # (rule, severity, detail)
    n = len(seq)

    if has_g_quadruplex(seq):
        fired.append(("g_quadruplex", "UNRELIABLE",
                      "four G-runs with short loops; ViennaRNA does not model G4"))
    if n < t["min_length"]:
        fired.append(("short_length", "CAUTION", f"length {n} < {t['min_length']} nt"))
    elif n > t["max_length"]:
        fired.append(("long_length", "CAUTION", f"length {n} > {t['max_length']} nt"))
    if is_low_complexity(seq, t["low_complexity_distinct_3mers"]):
        fired.append(("low_complexity", "CAUTION",
                      f"only {distinct_3mers(seq)} distinct 3-mers"))
    mean_entropy = None
    if pf is not None:
        mean_entropy = float(pf.positional_entropy.mean())
        if mean_entropy > t["mean_entropy_caution"]:
            fired.append(("high_entropy", "CAUTION",
                          f"mean positional entropy {mean_entropy:.2f} bits"))
    if headline is not None and headline > t["disagreement_caution"]:
        fired.append(("high_disagreement", "CAUTION",
                      f"ensemble-vs-MFE disagreement {headline:.3f}"))

    if any(s == "UNRELIABLE" for _, s, _ in fired):
        overall = "UNRELIABLE"
    elif fired:
        overall = "CAUTION"
    else:
        overall = "OK"
    return {
        "overall": overall,
        "rules_fired": [{"rule": r, "severity": s, "detail": d} for r, s, d in fired],
        "metrics": {"length": n, "distinct_3mers": distinct_3mers(seq),
                    "g_quadruplex": has_g_quadruplex(seq),
                    "mean_entropy": mean_entropy, "disagreement": headline},
        "note": "Uncalibrated heuristics (warnings); flags, not tuned cutoffs.",
    }


DISCLAIMER = ("Computer predictions of folding. They do not show that a shortened "
              "aptamer binds its target.")

# fixed, public example sequences for the doc (thrombin 15-mer consensus + a control)
DOC_EXAMPLES = [
    ("thrombin consensus (15-mer)", "GGTTGGTGTGGTTGG", "DNA"),
    ("synthetic control (varied 40-mer)", "ACGTCAGTCTGACTTGCAATCGGATCCAGTTACGATCGAT", "DNA"),
]


def _rules_cell(res: dict) -> str:
    return ", ".join(r["rule"] for r in res["rules_fired"]) or "(none)"


def generate_report(cfg_path="config.yaml", data_dir="data",
                    diag_path="configs/diagnostics.yaml",
                    out_doc="docs/APPLICABILITY.md") -> str:
    """Run the applicability check on the benchmark parents (CAP, BP60, KAN) and two fixed
    public examples, and write docs/APPLICABILITY.md. Folds via the shared pipeline; reads
    no outcome label / affinity value."""
    import csv
    from pathlib import Path

    from .config import load_config

    t = load_thresholds(diag_path)
    parents = {r["parent_id"]: r for r in
               csv.DictReader(open(Path(data_dir) / "parents.csv"))}
    rows = []  # (label, kind, length, verdict)
    for pid in ("CAP", "BP60", "KAN"):
        r = parents[pid]
        seq = r["sequence"].strip().upper()
        res = check_sequence(seq, r["kind"], cfg=load_config(cfg_path),
                             diag_path=diag_path)
        rows.append((pid, r["kind"], len(seq), res))
    for label, seq, kind in DOC_EXAMPLES:
        res = check_sequence(seq, kind, cfg=load_config(cfg_path), diag_path=diag_path)
        rows.append((label, kind, len(seq), res))

    L = [
        "# Applicability of the folding model (uncalibrated warnings)\n",
        f"> {DISCLAIMER}\n",
        "`aptrunc check` flags sequences where the ViennaRNA secondary-structure model is "
        "least likely to apply, so predicted shape change should be read with extra "
        "caution. These are **uncalibrated heuristics (warnings), not tuned cutoffs**, and "
        "they say nothing about binding.\n",
        "## Rules and thresholds",
        "| rule | severity | threshold (configs/diagnostics.yaml) |",
        "|---|---|---|",
        "| G-quadruplex motif (4 G-runs, short loops) | UNRELIABLE | ViennaRNA does not "
        "model G4 |",
        f"| length out of range | CAUTION | < {t['min_length']} or > {t['max_length']} nt |",
        f"| low complexity | CAUTION | <= {t['low_complexity_distinct_3mers']} distinct "
        "3-mers |",
        f"| high mean positional entropy | CAUTION | > {t['mean_entropy_caution']} bits |",
        f"| high ensemble-vs-MFE disagreement | CAUTION | > {t['disagreement_caution']} |\n",
        "Verdict precedence: **UNRELIABLE** (any G-quadruplex) > **CAUTION** (any other "
        "flag) > **OK**.\n",
        "## Benchmark parents and examples",
        "| sequence | kind | length | verdict | rules fired |",
        "|---|---|---|---|---|",
    ]
    for label, kind, n, res in rows:
        L.append(f"| {label} | {kind} | {n} | **{res['overall']}** | {_rules_cell(res)} |")
    L += [
        "\n## What the flags mean here",
        "- **CAP and BP60 trip the G-quadruplex flag.** Both carry G-rich runs (their "
        "`g4_status` in `data/parents.csv` is NOT_ASSESSED), and the standard ViennaRNA "
        "model does not represent G-quadruplex folding. This is a genuine limitation of "
        "the folding model on these two parents: the predicted shape change assumes "
        "canonical secondary structure, which may not be the folded state. It should be "
        "stated plainly wherever CAP/BP60 predictions are shown.",
        "- **KAN** draws a CAUTION for high positional entropy and high ensemble-vs-MFE "
        "disagreement: its fold is less certain, so single-structure readings are weaker.",
        "- **thrombin consensus** is UNRELIABLE on every count (G-quadruplex, short, low "
        "complexity) -- a classic G4 aptamer the canonical model is not built for.",
        "- A flag is a reason to check, not a verdict about binding. No affinity value or "
        "outcome label is read by this tool.\n",
        "Regenerate with `aptrunc check --all`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def check_sequence(seq, kind="DNA", cfg=None, diag_path="configs/diagnostics.yaml",
                   with_disagreement=True):
    """Convenience: fold the sequence and (optionally) compute headline disagreement over
    its candidate set, then run `check`. Folds once via the shared pipeline."""
    from .config import load_config
    from .diagnostics import load_diagnostics
    from .fold import fold

    cfg = cfg or load_config("config.yaml")
    cfg.folding.kind_default = kind
    t = load_thresholds(diag_path)
    pf = fold(seq, kind, cfg.folding.temperature_C, cfg.folding.salt_molar)
    headline = None
    if with_disagreement and len(seq) > cfg.candidates.min_length:
        from . import disagree, pipeline
        diag = load_diagnostics(diag_path)
        _, cand = pipeline.score_all_candidates(cfg, seq)
        headline = disagree.headline_disagreement(
            cand["D_ensemble"].to_numpy(), cand["D_mfe"].to_numpy(),
            seed=diag.seed, threshold=diag.pair_sample_threshold,
            sample_size=diag.pair_sample_size)["score"]
    return check(seq, kind, t, pf=pf, headline=headline)
