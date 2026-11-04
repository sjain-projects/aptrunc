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

# G-quadruplex detection (Phase 1 fix). The previous heuristic required four G{2,} runs,
# which false-positived on any G-rich sequence: the chloramphenicol parent (CAP) has NO GGG
# tract yet matched. We now use the canonical motif (four G3+ tracts, loops 1-7 nt) and a
# windowed G4Hunter score (Bedrat, Lacroix & Mergny 2016, NAR 44:1746). Thresholds are FIXED
# literature values, never fitted. Flags are SOFT and never auto-exclude a candidate.
_G4_CANONICAL = re.compile(
    r"G{3,}[ACGTUN]{1,7}G{3,}[ACGTUN]{1,7}G{3,}[ACGTUN]{1,7}G{3,}", re.I)
_G4_TWO_TETRAD = re.compile(
    r"G{2,}[ACGTUN]{1,7}G{2,}[ACGTUN]{1,7}G{2,}[ACGTUN]{1,7}G{2,}", re.I)
G4HUNTER_THRESHOLD = 1.0   # |G4Hunter| >= 1.0 = G4 propensity (standard; FIXED, not fitted)
G4HUNTER_WINDOW = 25       # standard G4Hunter sliding-window size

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


def _g4hunter_base_scores(seq: str):
    """Per-base G4Hunter scores: a run of k consecutive G scores +min(k,4) at each of its
    positions; a run of k consecutive C scores -min(k,4); other bases 0 (Bedrat 2016)."""
    s = seq.upper()
    out, i, n = [], 0, len(s)
    while i < n:
        c = s[i]
        j = i
        while j < n and s[j] == c:
            j += 1
        run = j - i
        v = min(run, 4) if c == "G" else (-min(run, 4) if c == "C" else 0)
        out.extend([v] * run)
        i = j
    return out


def g4hunter_score(seq: str, window: int = G4HUNTER_WINDOW):
    """Return (mean, windowed-max) G4Hunter score. The windowed max localizes a G4-prone
    stretch inside a longer, mixed sequence, which the whole-sequence mean dilutes."""
    b = _g4hunter_base_scores(seq)
    if not b:
        return 0.0, 0.0
    mean = sum(b) / len(b)
    if len(b) <= window:
        return mean, mean
    winmax = max(sum(b[k:k + window]) / window for k in range(0, len(b) - window + 1))
    return mean, winmax


def canonical_g4(seq: str) -> bool:
    """True if the sequence contains four G3+ tracts with 1-7 nt loops (canonical G4)."""
    return bool(_G4_CANONICAL.search(seq.upper()))


def g4_status(seq: str, g4hunter_threshold: float = G4HUNTER_THRESHOLD) -> dict:
    """Soft G-quadruplex flag (never auto-excludes). Returns the status label plus the
    evidence. Status in {"canonical G4 likely", "possible G4, unconfirmed", "no G4 motif"}.

    Rule: canonical motif -> "canonical G4 likely"; else G4Hunter windowed-max above the
    (fixed) threshold -> "possible G4, unconfirmed" (this is what flags the real two-tetrad
    thrombin aptamer while leaving the merely G-rich CAP as "no G4 motif"); else none. A
    two-tetrad regex match is recorded as evidence but does NOT by itself trigger "possible"
    (that was the source of the CAP false positive)."""
    s = seq.upper()
    canon = canonical_g4(s)
    two_tetrad = bool(_G4_TWO_TETRAD.search(s))
    mean, winmax = g4hunter_score(s)
    if canon:
        status = "canonical G4 likely"
    elif winmax >= g4hunter_threshold:
        status = "possible G4, unconfirmed"
    else:
        status = "no G4 motif"
    return {"status": status, "canonical_motif": canon, "two_tetrad_motif": two_tetrad,
            "g4hunter_mean": round(mean, 3), "g4hunter_winmax": round(winmax, 3)}


def has_g_quadruplex(seq: str) -> bool:
    """Backward-compatible alias: True unless the status is 'no G4 motif'. Prefer
    g4_status() for the three-way soft flag."""
    return g4_status(seq)["status"] != "no G4 motif"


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

    g4 = g4_status(seq)
    if g4["status"] == "canonical G4 likely":
        fired.append(("g4_canonical", "UNRELIABLE",
                      f"four G3+ tracts (canonical G4); ViennaRNA cannot model "
                      f"G-quadruplex folding (G4Hunter winmax {g4['g4hunter_winmax']})"))
    elif g4["status"] == "possible G4, unconfirmed":
        fired.append(("g4_possible", "CAUTION",
                      f"G4 propensity (G4Hunter winmax {g4['g4hunter_winmax']} >= "
                      f"{G4HUNTER_THRESHOLD}); unconfirmed, the secondary-structure model "
                      "may not apply"))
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
                    "g4_status": g4["status"],
                    "g4hunter_winmax": g4["g4hunter_winmax"],
                    "canonical_g4": g4["canonical_motif"],
                    "mean_entropy": mean_entropy, "disagreement": headline},
        "note": "Soft, fixed-threshold structural flags (not fitted, not a confidence head).",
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
        "| rule | severity | threshold |",
        "|---|---|---|",
        "| canonical G4 (four G3+ tracts, loops 1-7 nt) | UNRELIABLE (label only; never "
        "auto-excludes) | regex; ViennaRNA cannot model G4 |",
        f"| possible G4 (G4Hunter windowed-max >= {G4HUNTER_THRESHOLD}) | CAUTION | "
        f"G4Hunter >= {G4HUNTER_THRESHOLD} (fixed, not fitted) |",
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
        "\n## What the flags mean here (Phase 1 G4 correction)",
        "- **CAP is NOT flagged.** The previous heuristic (four G{2,} runs) false-positived "
        "on CAP, which has zero GGG tracts and a low G4Hunter score; the corrected check "
        "reports `no G4 motif`. This removes an inflated caveat the tool used to print.",
        "- **BP60** draws a soft `possible G4, unconfirmed` because its 5' end is genuinely "
        "G-rich (windowed G4Hunter above the fixed threshold); it has only two G3 tracts, "
        "not the four a canonical G4 needs, so it is unconfirmed, not canonical.",
        "- **thrombin consensus** (a real two-tetrad G4) is flagged `possible G4` by "
        "G4Hunter even though it has no G3 tract; combined with its short length and low "
        "complexity this is a soft CAUTION, never an auto-exclude.",
        "- **Kanamycin (KAN):** the sequence heuristic reports `no G4 motif`, and "
        "SEPARATELY the source paper's circular-dichroism experiment excluded a G4 "
        "(recorded in `data/parents.csv` g4_status). These are two independent lines of "
        "evidence and are kept distinct.",
        "- A flag is a reason to check, not a verdict about binding, and nothing is "
        "auto-excluded. No affinity value or outcome label is read by this tool.\n",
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
