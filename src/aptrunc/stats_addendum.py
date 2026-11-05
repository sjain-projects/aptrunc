"""Phase B (post-hoc): better uncertainty quantification for the primary result.

POST-HOC / EXPLORATORY reporting only. It does NOT change the frozen primary AUROC/Spearman
numbers (those stay exactly as produced by retro_eval under prereg-v1); it reads the frozen
per-variant scores and reports statistics that are more honest at this tiny n than the
parent-level min/max "CI". Nothing is tuned against outcomes. No label feeds the score.

Adds, per both-class parent (AChE, CAP, BP60):
  - a VARIANT-level paired bootstrap of AUROC(ensemble) - AUROC(MFE), 10,000 resamples,
    fixed seed, 95% percentile interval (resample variants within the parent, recompute both
    AUROCs on the same resample);
  - the three per-parent differences individually;
  - the tie fraction of the MFE vs ensemble score, and an exploratory re-computation after
    breaking MFE ties by a fixed, outcome-independent rule (fewer deleted nt first);
  - the positive/negative pair count behind each AUROC;
  - the exact sign-test floor (p = 0.25 for 3/3; 0.125 for 4/4).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .retro_eval import auroc

AUROC_PARENTS = ("ACHE", "CAP", "BP60")
PRIMARY = "results/frozen_primary_snapshot/per_variant.csv"


def tie_fraction(x) -> float:
    """Fraction of unordered pairs (i<j) with exactly equal score (mid-rank tie mass)."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 2:
        return 0.0
    _, counts = np.unique(x, return_counts=True)
    tied = int((counts * (counts - 1) // 2).sum())
    return tied / (n * (n - 1) // 2)


def variant_bootstrap_diff(d_ens, d_mfe, func, n_boot=10000, seed=20261101):
    """Percentile bootstrap of AUROC(-D_ens) - AUROC(-D_mfe), resampling VARIANTS within the
    parent. Returns (point, lo, hi, discard_rate). Resamples with a single class are
    discarded (AUROC undefined)."""
    d_ens = np.asarray(d_ens, float)
    d_mfe = np.asarray(d_mfe, float)
    func = np.asarray(func, bool)
    point = auroc(-d_ens, func) - auroc(-d_mfe, func)
    rng = np.random.default_rng(seed)
    n = len(func)
    diffs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        fb = func[idx]
        if fb.all() or (~fb).all():
            continue
        diffs.append(auroc(-d_ens[idx], fb) - auroc(-d_mfe[idx], fb))
    diffs = np.array(diffs)
    if len(diffs) == 0:
        return point, float("nan"), float("nan"), 1.0
    return (round(point, 4), round(float(np.percentile(diffs, 2.5)), 4),
            round(float(np.percentile(diffs, 97.5)), 4),
            round(1 - len(diffs) / n_boot, 4))


def mfe_tiebroken_diff(d_ens, d_mfe, frac_removed, func):
    """EXPLORATORY: break MFE ties by a fixed outcome-independent rule (fewer deleted nt
    ranked as more-functional), then recompute AUROC(ensemble) - AUROC(MFE-tiebroken)."""
    d_mfe = np.asarray(d_mfe, float)
    frac = np.asarray(frac_removed, float)
    func = np.asarray(func, bool)
    # predictor high = predicted functional; MFE dominates, frac_removed only breaks ties
    pred_mfe = -(d_mfe * 1e6 + frac)
    return round(auroc(-np.asarray(d_ens, float), func) - auroc(pred_mfe, func), 4)


def compute(primary_csv=PRIMARY) -> dict:
    df = pd.read_csv(primary_csv)
    out = {"disclaimer": "Post-hoc reporting; the frozen primary AUROCs are unchanged.",
           "per_parent": {}, "sign_test_floor": {"3_of_3": 0.25, "4_of_4": 0.125}}
    for pid in AUROC_PARENTS:
        d = df[df["parent"] == pid]
        func = d["functional"].to_numpy(bool)
        npos, nneg = int(func.sum()), int((~func).sum())
        point, lo, hi, disc = variant_bootstrap_diff(
            d["D_ensemble"].to_numpy(), d["D_mfe"].to_numpy(), func)
        out["per_parent"][pid] = {
            "n_pos": npos, "n_neg": nneg, "auroc_pairs": npos * nneg,
            "minority_class_n": min(npos, nneg),
            "auroc_unreliable_small_minority": min(npos, nneg) < 3,
            "auroc_diff_point": point,
            "variant_bootstrap_ci95": [lo, hi],
            "bootstrap_discard_rate": disc,
            "tie_fraction_mfe": round(tie_fraction(d["D_mfe"].to_numpy()), 4),
            "tie_fraction_ensemble": round(tie_fraction(d["D_ensemble"].to_numpy()), 4),
            "auroc_diff_mfe_tiebroken": mfe_tiebroken_diff(
                d["D_ensemble"].to_numpy(), d["D_mfe"].to_numpy(),
                d["frac_removed"].to_numpy(), func),
        }
    return out


def tier_sensitivity(primary_csv=PRIMARY, variants_csv="data/variants.csv") -> dict:
    """Phase C3/C5: per-parent AUROC under (a) all data, (c) Tier-1 (verified-label) only,
    and the across-parent picture excluding BP60. Reads the FROZEN per-variant D values and
    joins the tier column; does not refold or change the primary numbers."""
    df = pd.read_csv(primary_csv)
    tier = {r["variant_id"]: r["tier"]
            for r in __import__("csv").DictReader(open(variants_csv))}
    df["tier"] = df["variant_id"].map(tier)
    out = {}
    for name, sub in (("all", df), ("verified_tier1_only", df[df["tier"] == "1"])):
        per = {}
        for pid in AUROC_PARENTS:
            d = sub[sub["parent"] == pid]
            func = d["functional"].to_numpy(bool)
            if func.sum() == 0 or (~func).sum() == 0:
                per[pid] = None
                continue
            ae = auroc(-d["D_ensemble"].to_numpy(), func)
            am = auroc(-d["D_mfe"].to_numpy(), func)
            per[pid] = {"n_pos": int(func.sum()), "n_neg": int((~func).sum()),
                        "auroc_ensemble": round(ae, 3), "auroc_mfe": round(am, 3),
                        "diff": round(ae - am, 3)}
        diffs = [v["diff"] for v in per.values() if v]
        out[name] = {"per_parent": per,
                     "mean_diff": round(float(np.mean(diffs)), 3) if diffs else None,
                     "n_positive": sum(1 for x in diffs if x > 0), "n_parents": len(diffs),
                     "mean_diff_excluding_BP60": round(
                         float(np.mean([per[p]["diff"] for p in ("ACHE", "CAP")
                                        if per.get(p)])), 3)}
    return out


def generate_report(primary_csv=PRIMARY, out_doc="docs/STATISTICS_POSTHOC.md") -> str:
    res = compute(primary_csv)
    pp = res["per_parent"]
    orig = json.loads(Path("results/frozen_primary_snapshot/metrics.json").read_text())
    emm = orig["ensemble_minus_mfe"]
    L = [
        "# Post-hoc statistics (Phase B) — original vs corrected\n",
        "> POST-HOC / EXPLORATORY. The pre-registered PRIMARY AUROCs and per-parent "
        "ensemble-minus-MFE differences are UNCHANGED (see docs/RESULTS_PHASE5.md and "
        "`results/frozen_primary_snapshot/`). This page only improves the UNCERTAINTY "
        "reporting, which was not meaningful at n = 3 parents. Nothing is tuned to outcomes.\n",
        "## B1 - uncertainty: original vs corrected",
        "| quantity | value | note |",
        "|---|---|---|",
        f"| ORIGINAL parent-level bootstrap CI of the mean diff | {emm['bootstrap_ci_95']} "
        "| **NOT a meaningful interval at n=3** (it is essentially the min-max of three "
        "numbers) |",
        f"| ORIGINAL mean ensemble-minus-MFE | {emm['mean_diff']} | direction only |",
        f"| exact sign-test floor | p = {emm['sign_test_p']} | 3/3 positive; the smallest "
        "possible value at n=3 is 0.25, so significance is UNREACHABLE (4 parents would floor "
        "at 0.125) |",
        "\n**Corrected (per-parent VARIANT-level paired bootstrap, 10,000 resamples, "
        "seed 20261101):**\n",
        "| parent | AUROC diff (ens - MFE) | 95% variant-bootstrap CI | pos/neg (pairs) | "
        "minority n | MFE tie frac | ens tie frac | diff after MFE tie-break |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for pid in AUROC_PARENTS:
        p = pp[pid]
        flag = " (AUROC unreliable: <3 minority)" if p["auroc_unreliable_small_minority"] else ""
        L.append(
            f"| {pid} | {p['auroc_diff_point']:+.3f} | {p['variant_bootstrap_ci95']} | "
            f"{p['n_pos']}/{p['n_neg']} ({p['auroc_pairs']}){flag} | "
            f"{p['minority_class_n']} | {p['tie_fraction_mfe']:.3f} | "
            f"{p['tie_fraction_ensemble']:.3f} | {p['auroc_diff_mfe_tiebroken']:+.3f} |")
    L += [
        "\n## B2 - ties and the resolution effect",
        "AUROC and Spearman use mid-rank tie handling (ties contribute 0.5). The MFE-degenerate "
        "score is COARSE (its disruption is a fraction k/m, so many candidates tie), while the "
        "ensemble score is near-continuous (few ties). A coarse score with many ties is "
        "mechanically penalised in AUROC relative to a continuous one (a 'resolution effect'), "
        "so part of the ensemble's AUROC advantage may be resolution, not biology. The last "
        "column breaks MFE ties by a fixed, outcome-independent rule (fewer deleted nt first) "
        "and recomputes the difference: where it shrinks toward 0, the advantage was partly a "
        "tie-resolution artefact; where it persists, it was not.",
        "\n## B3 - 'grouped leave-one-aptamer-out'",
        "No weights are fitted anywhere, so there is no training step and grouped "
        "leave-one-aptamer-out reduces to INDEPENDENT per-parent evaluation. There is no "
        "cross-validation claim and no train/test leakage by construction. The LOO grouping "
        "code is therefore a no-op for this analysis and is documented as such.",
        "\n## B4 - label-threshold sensitivity + class balance",
        "Results at every pre-registered fold-change threshold (1.5 / 2.0 / 3.0) are in "
        "docs/SENSITIVITY.md. Minority-class counts are shown above; any parent with < 3 "
        "minority-class variants has an UNRELIABLE AUROC (flagged). The pos/neg pair count "
        "behind each AUROC is small (single digits x single digits), which is the real reason "
        "the intervals are wide.",
        "\n## B5 - length confound",
        "Partial Spearman of disruption controlling for length, and length-only vs residual "
        "AUROC, are reported per parent in docs/RESULTS_PHASE5.md (CAP retains a beyond-length "
        "signal; BP60 does not). A within-length-bin comparison is NOT estimable at this n "
        "(bins would hold 1-3 variants).",
        "\n## B6 - multiple comparisons",
        "This project reports many quantities (3 primary AUROC parents x {ensemble, MFE, "
        "length-only, residual}; 5 baselines; Spearman + partial Spearman; a 36-cell "
        "sensitivity grid; shuffle-null percentiles). **No multiple-comparison correction was "
        "applied; all results are descriptive, not confirmatory.**",
        "\nRegenerate with `python -m aptrunc.stats_addendum`.\n",
    ]
    Path(out_doc).write_text("\n".join(L) + "\n")
    return out_doc


def main(argv=None):
    print(generate_report())


if __name__ == "__main__":
    main()
