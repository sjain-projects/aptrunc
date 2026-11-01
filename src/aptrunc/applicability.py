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
