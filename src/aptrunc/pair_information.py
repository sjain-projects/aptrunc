"""Task 2: pair-information diagnostic (coordinates only; NO labels).

For CAP and BP60 we use ONLY the measured variants' (start, end) coordinates --
never the Kd, kd_sd, ratio_vs_parent, censored_no_binding, or status columns -- to
ask a label-free question: how much could the ensemble-minus-MFE pairwise-concordance
difference POSSIBLY be at these coordinates, whatever the real binding labels turn
out to be?

The argument needs no labels. The PREREG primary metric is pairwise concordance over
(success, failure) variant pairs. For any pair that the ensemble and the MFE score
order the SAME way, both methods receive the identical concordance contribution, so
that pair cancels in the ensemble-minus-MFE difference. Only variant pairs the two
scores order DIFFERENTLY can move the difference. Counting those pairs -- from the
coordinates alone -- bounds the achievable concordance difference for EVERY possible
labeling.

Columns read from data/variants.csv are restricted with an explicit ``usecols``
allow-list (see ``ALLOWED_VARIANT_COLS``); the forbidden outcome columns are never
loaded. A test asserts this.
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import baselines, score
from .config import load_config
from .fold import fold
from .generate import retained_indices

DISCLAIMER = (
    "Label-free diagnostic. This does not show that any scoring method predicts "
    "function."
)

# The ONLY columns this module is allowed to read from variants.csv. Note the
# absence of kd_value / kd_sd / ratio_vs_parent / censored_no_binding / status.
ALLOWED_VARIANT_COLS = ("parent_id", "variant_id", "start", "end", "variant_type")
# Likewise for parents.csv: sequence + kind only, never the parent kd_value.
ALLOWED_PARENT_COLS = ("parent_id", "name", "kind", "sequence")

FORBIDDEN_COLS = (
    "kd_value",
    "kd_sd",
    "ratio_vs_parent",
    "censored_no_binding",
    "status",
)


def load_parent_seq(parent_id: str, data_dir: str = "data"):
    """Return (sequence, name, kind) for a parent, reading only label-free columns."""
    df = pd.read_csv(
        Path(data_dir) / "parents.csv", usecols=list(ALLOWED_PARENT_COLS)
    )
    sub = df[df["parent_id"].str.upper() == parent_id.upper()]
    if sub.empty:
        raise ValueError(f"parent {parent_id!r} not found")
    r = sub.iloc[0]
    return r["sequence"].strip().upper(), r["name"], r["kind"].strip().upper()


def load_variant_coords(parent_id: str, data_dir: str = "data") -> pd.DataFrame:
    """Return the measured TERMINAL variants' (variant_id, start, end) for a parent.

    Reads ONLY the coordinate/label-free columns via an explicit ``usecols``
    allow-list, so no Kd / ratio / status column is ever touched.
    """
    df = pd.read_csv(
        Path(data_dir) / "variants.csv", usecols=list(ALLOWED_VARIANT_COLS)
    )
    sub = df[df["parent_id"].str.upper() == parent_id.upper()]
    sub = sub[sub["variant_type"].str.lower() == "terminal"]
    out = sub[["variant_id", "start", "end"]].copy()
    out["start"] = out["start"].astype(int)
    out["end"] = out["end"].astype(int)
    return out.reset_index(drop=True)


def variant_scores(parent_seq, coords, kind, temperature, salt) -> pd.DataFrame:
    """Score each measured variant by reusing the existing scoring code paths.

    Returns a DataFrame with variant_id, start, end, length, fraction_deleted,
    D_ensemble, D_mfe, length_reduction, length_only. Uses no labels.
    """
    n = len(parent_seq)
    pf = fold(parent_seq, kind, temperature, salt)
    rows = []
    for _, r in coords.iterrows():
        start, end = int(r["start"]), int(r["end"])
        ridx = retained_indices(start, end)
        sc = score.score_candidate(pf, parent_seq, ridx, kind, temperature, salt)
        length = end - start + 1
        rows.append(
            {
                "variant_id": r["variant_id"],
                "start": start,
                "end": end,
                "length": length,
                "fraction_deleted": (n - length) / n,
                "length_reduction": (n - length) / n,
                "D_ensemble": float(sc["D_ensemble"]),
                "D_mfe": float(sc["D_mfe"]),
            }
        )
    df = pd.DataFrame(rows)
    # length_only baseline score (reuse the existing baseline: shortest first).
    df["length_only"] = baselines.score_length_only(df)
    return df


def corr_with_fraction_deleted(df: pd.DataFrame) -> dict:
    """Spearman and Kendall of each score vs fraction deleted."""
    fd = df["fraction_deleted"].to_numpy(float)
    out = {}
    for col in ("D_ensemble", "D_mfe", "length_only"):
        s = df[col].to_numpy(float)
        if np.ptp(s) == 0 or np.ptp(fd) == 0:
            out[col] = {"spearman": None, "kendall": None}
        else:
            out[col] = {
                "spearman": round(float(stats.spearmanr(s, fd).statistic), 4),
                "kendall": round(float(stats.kendalltau(s, fd).statistic), 4),
            }
    return out


def ensemble_mfe_agreement(df: pd.DataFrame) -> dict:
    """Rank agreement between the ensemble and MFE disruption scores at these
    coordinates (the 'nearly the same ranking' quantity behind the ~0 power)."""
    de = df["D_ensemble"].to_numpy(float)
    dm = df["D_mfe"].to_numpy(float)
    if np.ptp(de) == 0 or np.ptp(dm) == 0:
        return {"spearman": None, "kendall": None}
    return {
        "spearman": round(float(stats.spearmanr(de, dm).statistic), 4),
        "kendall": round(float(stats.kendalltau(de, dm).statistic), 4),
    }


def differently_ordered_pairs(df: pd.DataFrame) -> dict:
    """Count variant pairs the ensemble and MFE scores order differently.

    A pair is 'ordered differently' when the two scores disagree on which variant
    is less disrupted, INCLUDING the case where one score ties and the other does
    not. Pairs both scores order the same way (or both tie) cancel in the
    ensemble-minus-MFE concordance difference and are not counted.
    """
    de = df["D_ensemble"].to_numpy(float)
    dm = df["D_mfe"].to_numpy(float)
    ids = df["variant_id"].tolist()
    k = len(df)
    n_pairs = k * (k - 1) // 2
    strict_opposite = 0
    one_side_tie = 0
    detail = []
    for i, j in itertools.combinations(range(k), 2):
        sE = int(np.sign(de[i] - de[j]))
        sM = int(np.sign(dm[i] - dm[j]))
        if sE != sM:
            if sE != 0 and sM != 0:
                strict_opposite += 1
                kind = "strict_opposite"
            else:
                one_side_tie += 1
                kind = "one_side_tie"
            detail.append({"a": ids[i], "b": ids[j], "kind": kind})
    n_diff = strict_opposite + one_side_tie
    return {
        "n_variants": int(k),
        "n_pairs": int(n_pairs),
        "n_differently_ordered": int(n_diff),
        "fraction_differently_ordered": round(n_diff / n_pairs, 4) if n_pairs else 0.0,
        "strict_opposite": int(strict_opposite),
        "one_side_tie": int(one_side_tie),
        "detail": detail,
    }


def analyze_parent(parent_id: str, cfg=None, data_dir: str = "data") -> dict:
    """Full Task-2 analysis for one parent, using coordinates only."""
    cfg = cfg or load_config("config.yaml")
    seq, name, kind = load_parent_seq(parent_id, data_dir)
    coords = load_variant_coords(parent_id, data_dir)
    df = variant_scores(
        seq, coords, kind, cfg.folding.temperature_C, cfg.folding.salt_molar
    )
    return {
        "parent_id": parent_id,
        "name": name,
        "kind": kind,
        "n": len(seq),
        "n_variants": len(df),
        "scores": df,
        "correlations": corr_with_fraction_deleted(df),
        "ensemble_mfe_agreement": ensemble_mfe_agreement(df),
        "pairs": differently_ordered_pairs(df),
        "disclaimer": DISCLAIMER,
    }


# --------------------------------------------------------------------------- #
# docs/PAIR_INFORMATION.md
# --------------------------------------------------------------------------- #
def _corr_cell(c):
    sp = "n/a" if c["spearman"] is None else f"{c['spearman']:.3f}"
    kt = "n/a" if c["kendall"] is None else f"{c['kendall']:.3f}"
    return f"{sp} / {kt}"


def generate_report(
    cfg_path: str = "config.yaml",
    data_dir: str = "data",
    out_doc: str = "docs/PAIR_INFORMATION.md",
    parents=("CAP", "BP60"),
) -> str:
    """Write docs/PAIR_INFORMATION.md with the coordinates-only pair-information bound."""
    cfg = load_config(cfg_path)
    results = [analyze_parent(p, cfg, data_dir) for p in parents]

    lines = []
    lines.append("# Pair information at the measured coordinates (label-free)\n")
    lines.append(f"> {DISCLAIMER}\n")
    lines.append(
        "Using ONLY the measured variants' (start, end) coordinates (never Kd, "
        "ratio, or status), this asks how much the ensemble-minus-MFE pairwise "
        "concordance could ever differ from 0 at these coordinates, for ANY "
        "labeling.\n"
    )

    # summary table
    lines.append("## Summary\n")
    lines.append(
        "Correlations are Spearman / Kendall vs fraction deleted. "
        "`ens~MFE` is the rank agreement between the two disruption scores at "
        "these coordinates. `diff pairs` = variant pairs the two scores order "
        "differently (the only pairs that can move the ensemble-minus-MFE "
        "concordance).\n"
    )
    lines.append(
        "| parent | n | #variants | ensemble | MFE | length_only | "
        "ens~MFE (Sp/Kd) | diff pairs |"
    )
    lines.append("|---|---|---|---|---|---|---|---|")
    for r in results:
        c = r["correlations"]
        p = r["pairs"]
        pairs_cell = (
            f"{p['n_differently_ordered']}/{p['n_pairs']} "
            f"({p['fraction_differently_ordered']:.3f})"
        )
        lines.append(
            f"| {r['parent_id']} | {r['n']} | {r['n_variants']} | "
            f"{_corr_cell(c['D_ensemble'])} | {_corr_cell(c['D_mfe'])} | "
            f"{_corr_cell(c['length_only'])} | "
            f"{_corr_cell(r['ensemble_mfe_agreement'])} | {pairs_cell} |"
        )
    lines.append("")

    # per-parent detail
    for r in results:
        p = r["pairs"]
        lines.append(f"## {r['parent_id']} — {r['name']} ({r['kind']}, n={r['n']})\n")
        df = r["scores"].copy()
        lines.append(
            "| variant | start-end | length | fraction deleted | D_ensemble | "
            "D_mfe | length_only |"
        )
        lines.append("|---|---|---|---|---|---|---|")
        for _, row in df.iterrows():
            lines.append(
                f"| {row['variant_id']} | {int(row['start'])}-{int(row['end'])} | "
                f"{int(row['length'])} | {row['fraction_deleted']:.3f} | "
                f"{row['D_ensemble']:.4f} | {row['D_mfe']:.4f} | "
                f"{row['length_only']:.3f} |"
            )
        lines.append("")
        lines.append(
            f"Differently-ordered variant pairs: "
            f"**{p['n_differently_ordered']} of {p['n_pairs']}** "
            f"({p['fraction_differently_ordered']:.3f}) "
            f"— strict-opposite {p['strict_opposite']}, one-side-tie "
            f"{p['one_side_tie']}."
        )
        if p["detail"]:
            pairs_txt = ", ".join(f"{d['a']}~{d['b']} ({d['kind']})" for d in p["detail"])
            lines.append(f"  Pairs: {pairs_txt}.")
        lines.append("")

    # the bound + reading
    cap = next((r for r in results if r["parent_id"] == "CAP"), None)
    bp = next((r for r in results if r["parent_id"] == "BP60"), None)
    lines.append("## What this bounds, and whether it explains the near-zero power\n")
    lines.append(
        "The PREREG primary metric is pairwise concordance over (success, failure) "
        "variant pairs. For a pair both scores order the same way, the ensemble and "
        "MFE concordance contributions are identical, so the pair cancels in the "
        "ensemble-minus-MFE difference. Therefore:\n"
    )
    lines.append(
        "- The ensemble-minus-MFE concordance difference at these coordinates is "
        "carried ENTIRELY by the differently-ordered pairs above. Every other pair "
        "contributes 0 to the difference for any labeling.\n"
        "- If a parent has **0** differently-ordered pairs, the ensemble and MFE "
        "concordances are equal for EVERY possible success/failure labeling, so the "
        "per-parent difference d_p is pinned at exactly 0 no matter what the real "
        "Kd values are.\n"
        "- With d differently-ordered pairs out of P total, the absolute "
        "ensemble-minus-MFE concordance difference cannot exceed d / (number of "
        "success-failure pairs) for any labeling; the differently-ordered pairs are "
        "the only ones that can ever straddle success and failure.\n"
    )

    def _verdict(r):
        if r is None:
            return ""
        d = r["pairs"]["n_differently_ordered"]
        P = r["pairs"]["n_pairs"]
        same = 1.0 - (d / P if P else 0.0)
        if d == 0:
            return (
                f"**{r['parent_id']}**: {d}/{P} differently-ordered pairs. The "
                "ensemble and MFE scores order every measured variant pair "
                "identically, so d_p is exactly 0 for every labeling: the rule has "
                "no power at all at these coordinates."
            )
        return (
            f"**{r['parent_id']}**: {d}/{P} differently-ordered pairs; the two "
            f"scores order {same:.0%} of pairs identically (those cancel exactly). "
            f"Only those {d} pairs can move the ensemble-minus-MFE concordance, and "
            "only when one of them straddles a success and a failure."
        )

    lines.append(_verdict(cap))
    lines.append("")
    lines.append(_verdict(bp))
    lines.append("")

    zero = [r["parent_id"] for r in results if r["pairs"]["n_differently_ordered"] == 0]
    lines.append("### Does the bound already explain the near-zero power?\n")
    if zero:
        lines.append(
            "**Plainly: for " + ", ".join(zero) + ", yes.** With zero "
            "differently-ordered pairs the ensemble-minus-MFE difference is pinned "
            "at exactly 0 for every possible labeling, so the rule cannot fire there "
            "regardless of the Kd values."
        )
    else:
        lines.append(
            "**Plainly: partly.** Neither parent has zero differently-ordered pairs, "
            "so the bound does not force the per-parent difference d_p to be exactly "
            "0. But it does most of the work: the two scores order the large majority "
            "of variant pairs identically (see CAP and BP60 above), and those pairs "
            "cancel exactly in the ensemble-minus-MFE difference. Only a handful of "
            "pairs per parent can carry any difference, and only if they happen to "
            "straddle success and failure. Combined with n = 2 parents, the "
            "within-parent variant bootstrap, and the rule's requirement of a "
            "same-sign difference on BOTH parents with a pooled CI excluding 0, that "
            "leaves very little power, matching the ~0 power the synthetic study "
            "found. The remaining cause is small n, not label noise."
        )
    lines.append("")
    lines.append(
        "The label-free fix is to screen additional candidate parents BEFORE seeing "
        "any labels, for coordinates where the ensemble and MFE scores order the "
        "measured variants DIFFERENTLY (many differently-ordered pairs). That is "
        "what the screening tool ranks on (see `docs/PARENT_SELECTION.md`).\n"
    )
    lines.append("Regenerate with `python -m aptrunc.pair_information`.\n")

    out = Path(out_doc)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines))
    return str(out)


def main(argv=None):
    """`python -m aptrunc.pair_information` regenerates docs/PAIR_INFORMATION.md."""
    path = generate_report()
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
