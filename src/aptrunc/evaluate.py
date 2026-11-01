"""M5: benchmark evaluation (CONTEXT 5.6).

Real-benchmark evaluation must NOT run until PREREG.md is frozen (CONTEXT 7.8):
`is_prereg_frozen` detects unfilled `____` placeholders and callers refuse real
runs while any remain. The loader and all metric functions are tested on
synthetic/toy data; the loader slice-check reads the real CSVs for VALIDATION
only (no outcome labels, no ranking).

Unit of analysis = the parent aptamer. Scoring parameters are fixed, not fitted,
so grouped leave-one-aptamer-out is satisfied by construction: `evaluate_parent`
sees only one parent plus config and cannot leak across parents.
"""

from __future__ import annotations

import csv
import hashlib
import math
import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from . import pipeline
from .generate import count_terminal_candidates


MFE_BIAS_DISCLOSURE = (
    "DISCLOSURE (CONTEXT 8.2): every benchmark parent's published truncations "
    "were designed with MFE-family tools (Mfold / NUPACK). The tested set already "
    "encodes MFE intuition, biasing this retrospective comparison TOWARD the MFE "
    "baseline. A prospective test is stronger; retrospective results are suggestive only."
)


def small_n_warning(n_parents: int, threshold: int) -> str:
    if n_parents >= threshold:
        return ""
    return (
        f"SMALL-n WARNING: {n_parents} parent(s) with usable terminal series "
        f"(< {threshold}). Bootstrap CIs are wide and not inferential; no "
        f"confirmatory p-values. 'No detectable difference' != 'no difference'."
    )


# ----------------------------------------------------------------- loader


@dataclass
class ParentData:
    parent_id: str
    name: str
    kind: str
    sequence: str
    kd_value: float
    variants: list = field(default_factory=list)


def load_benchmark(data_dir: str = "data", include_statuses=("verified",)):
    """Read parents.csv + variants.csv, keep only terminal variants whose status
    is allowed, and VALIDATE every kept sequence == parent[start-1:end]. Returns
    (parents: dict[id->ParentData], report: dict). Never computes outcomes."""
    data_dir = Path(data_dir)
    prows = {r["parent_id"]: r for r in csv.DictReader(open(data_dir / "parents.csv"))}
    vrows = list(csv.DictReader(open(data_dir / "variants.csv")))

    parents: dict[str, ParentData] = {}
    excluded = []
    kept = 0
    for v in vrows:
        reason = None
        if v["status"] not in include_statuses:
            reason = f"status={v['status']}"
        elif v["variant_type"] != "terminal":
            reason = f"variant_type={v['variant_type']}"
        elif not v["start"] or not v["end"]:
            reason = "no start/end (unmapped)"
        if reason:
            excluded.append((v["variant_id"], reason))
            continue

        pid = v["parent_id"]
        pseq = prows[pid]["sequence"].strip().upper()
        s, e = int(v["start"]), int(v["end"])
        if pseq[s - 1 : e] != v["sequence"].strip().upper():
            raise ValueError(
                f"{v['variant_id']}: sequence != parent[{s}-{e}] "
                f"(data integrity failure; NOT auto-fixed)"
            )
        if pid not in parents:
            p = prows[pid]
            parents[pid] = ParentData(
                parent_id=pid,
                name=p["name"],
                kind=p["kind"],
                sequence=pseq,
                kd_value=float(p["kd_value"]),
            )
        parents[pid].variants.append(v)
        kept += 1

    report = {
        "n_parents_with_terminal_variants": len(
            [p for p in parents.values() if p.variants]
        ),
        "n_variants_kept": kept,
        "n_variants_excluded": len(excluded),
        "excluded": excluded,
    }
    return parents, report


# ----------------------------------------------------------------- labels


def outcome_label(ratio, censored_no_binding, success_ratio, censored_as="failure"):
    """1 = success, 0 = failure, None = excluded. ratio = Kd_var/Kd_parent."""
    if censored_no_binding:
        return 0 if censored_as == "failure" else None
    if ratio is None or not np.isfinite(ratio):
        return None
    return 1 if ratio <= success_ratio else 0


def ratio_sd(kd_var, sd_var, kd_parent, sd_parent):
    """SD of ratio = Kd_var/Kd_parent via relative-error propagation of a quotient."""
    rel = 0.0
    if kd_var:
        rel += (sd_var / kd_var) ** 2
    if kd_parent:
        rel += (sd_parent / kd_parent) ** 2
    return (kd_var / kd_parent) * math.sqrt(rel)


def uncertain_label(ratio, ratio_sd_value, success_ratio, k=1.0):
    """True if ratio +/- k*SD straddles the success threshold (CONTEXT 6.3 / 7.4)."""
    if ratio_sd_value is None or not np.isfinite(ratio_sd_value):
        return False
    return bool(
        (ratio - k * ratio_sd_value) <= success_ratio <= (ratio + k * ratio_sd_value)
    )


# ----------------------------------------------------------------- rank metrics


def reciprocal_rank(ranks, labels):
    succ = [r for r, y in zip(ranks, labels) if y == 1]
    return (1.0 / min(succ)) if succ else 0.0


def rank_first_success(ranks, labels):
    succ = [r for r, y in zip(ranks, labels) if y == 1]
    return min(succ) if succ else float("inf")


def top1_success(ranks, labels):
    for r, y in zip(ranks, labels):
        if r == 1:
            return int(y == 1)
    return 0


def pairwise_concordance(ranks, labels):
    """Fraction of (success, failure) pairs where the success is ranked better.
    Ties = 0.5. nan if no such pair (CONTEXT 5.6)."""
    succ = [r for r, y in zip(ranks, labels) if y == 1]
    fail = [r for r, y in zip(ranks, labels) if y == 0]
    if not succ or not fail:
        return float("nan")
    tot = 0.0
    for rs in succ:
        for rf in fail:
            tot += 1.0 if rs < rf else (0.5 if rs == rf else 0.0)
    return tot / (len(succ) * len(fail))


def balanced_accuracy(pred, true):
    pred = np.asarray(pred, int)
    true = np.asarray(true, int)
    tp = int(((pred == 1) & (true == 1)).sum())
    fn = int(((pred == 0) & (true == 1)).sum())
    tn = int(((pred == 0) & (true == 0)).sum())
    fp = int(((pred == 1) & (true == 0)).sum())
    if (tp + fn) == 0 or (tn + fp) == 0:
        return float("nan")
    return 0.5 * (tp / (tp + fn) + tn / (tn + fp))


def precision_recall(pred, true):
    pred = np.asarray(pred, int)
    true = np.asarray(true, int)
    tp = int(((pred == 1) & (true == 1)).sum())
    fp = int(((pred == 1) & (true == 0)).sum())
    fn = int(((pred == 0) & (true == 1)).sum())
    precision = tp / (tp + fp) if (tp + fp) else float("nan")
    recall = tp / (tp + fn) if (tp + fn) else float("nan")
    return precision, recall


def bootstrap_ci(values, n_resamples, seed, ci=0.95):
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    means = [
        rng.choice(values, len(values), replace=True).mean() for _ in range(n_resamples)
    ]
    lo = float(np.percentile(means, 100 * (1 - ci) / 2))
    hi = float(np.percentile(means, 100 * (1 + ci) / 2))
    return (lo, hi)


# ----------------------------------------------------------------- per-parent eval


def evaluate_parent(parent_seq, tested_variants, cfg, name="", parent_id=""):
    """Score the full candidate set, locate each tested variant, rank it, and
    compute per-method metrics. tested_variants: list of dicts with start, end,
    ratio (float|None), censored_no_binding (bool), optional ratio_sd."""
    pf, cand = pipeline.score_all_candidates(cfg, parent_seq)
    key_to_row = {
        (int(r.start), int(r.end)): i for i, r in enumerate(cand.itertuples())
    }

    labels = [
        outcome_label(
            v.get("ratio"),
            v.get("censored_no_binding", False),
            cfg.evaluation.success_ratio,
            cfg.evaluation.censored_no_binding_counts_as,
        )
        for v in tested_variants
    ]
    ratios = [v.get("ratio") for v in tested_variants]
    uncertain = [
        (
            uncertain_label(
                v.get("ratio"),
                v.get("ratio_sd"),
                cfg.evaluation.success_ratio,
                cfg.evaluation.uncertain_label_sd_multiplier,
            )
            if v.get("ratio") is not None
            else False
        )
        for v in tested_variants
    ]

    out = {
        "parent_id": parent_id,
        "name": name,
        "excluded_variants": [],
        "uncertain_labels": uncertain,
        "methods": {},
    }

    present_idx = []
    for k, v in enumerate(tested_variants):
        if (int(v["start"]), int(v["end"])) in key_to_row:
            present_idx.append(k)
        else:
            out["excluded_variants"].append(
                {
                    "start": v["start"],
                    "end": v["end"],
                    "reason": "not in candidate set (below min_length or not terminal)",
                }
            )

    for method, col in [("ensemble", "D_ensemble"), ("mfe", "D_mfe")]:
        a = pipeline.analyze_method(cfg, cand, col)
        D_norm, tier, udist = a["D_norm"], a["tier"], a["udist"]
        leading_D_norm = float(D_norm[a["leading_global"]])

        rows = [
            key_to_row[
                (int(tested_variants[k]["start"]), int(tested_variants[k]["end"]))
            ]
            for k in present_idx
        ]
        v_labels = [labels[k] for k in present_idx]
        v_ratios = [ratios[k] for k in present_idx]
        v_tier = tier[rows]
        v_udist = udist[rows]
        v_Dnorm = D_norm[rows]
        v_Draw = cand[col].to_numpy()[rows]

        order = np.lexsort(
            (v_udist, v_tier)
        )  # tiers from full set, restricted to tested
        ranks = np.empty(len(order), int)
        ranks[order] = np.arange(1, len(order) + 1)

        pred = (v_Dnorm <= leading_D_norm + 1e-12).astype(int)

        fin = [
            i
            for i in range(len(v_ratios))
            if v_ratios[i] is not None and np.isfinite(v_ratios[i])
        ]
        if len(fin) >= 3:
            rho, _ = spearmanr(
                v_Draw[fin], np.log(np.asarray([v_ratios[i] for i in fin]))
            )
        else:
            rho = float("nan")

        known = [y for y in v_labels if y is not None]
        pr_prec, pr_rec = precision_recall(
            [p for p, y in zip(pred, v_labels) if y is not None], known
        )

        out["methods"][method] = {
            "n_tested_present": len(rows),
            "ranks": ranks.tolist(),
            "labels": v_labels,
            "reciprocal_rank": reciprocal_rank(ranks, v_labels),
            "rank_first_success": rank_first_success(ranks, v_labels),
            "top1_success": top1_success(ranks, v_labels),
            "pairwise_concordance": pairwise_concordance(ranks, v_labels),
            "balanced_accuracy": balanced_accuracy(
                [p for p, y in zip(pred, v_labels) if y is not None], known
            ),
            "precision": pr_prec,
            "recall": pr_rec,
            "spearman_Draw_logratio": float(rho),
            "leading_D_norm": leading_D_norm,
            "has_knee": bool(a["lead"]["has_knee"]),
            "knee_prominence": float(a["lead"]["prominence"]),
        }
    return out


# ----------------------------------------------------------------- aggregate / verdict


def aggregate_paired(parent_results, metric, cfg):
    """Paired (ensemble - MFE) difference of `metric` across parents, with a
    bootstrap CI over parents and the small-n warning (CONTEXT 5.6)."""
    ens, mfe = [], []
    for pr in parent_results:
        e = pr["methods"]["ensemble"][metric]
        m = pr["methods"]["mfe"][metric]
        if np.isfinite(e) and np.isfinite(m):
            ens.append(e)
            mfe.append(m)
    diffs = np.asarray(ens) - np.asarray(mfe)
    n = len(diffs)
    mean_diff = float(diffs.mean()) if n else float("nan")
    sd = float(diffs.std(ddof=1)) if n > 1 else float("nan")
    effect = (mean_diff / sd) if (n > 1 and sd > 0) else float("nan")
    ci = bootstrap_ci(diffs, cfg.evaluation.bootstrap_resamples, cfg.seed)
    return {
        "metric": metric,
        "n_parents": n,
        "ensemble_values": ens,
        "mfe_values": mfe,
        "paired_diffs": diffs.tolist(),
        "mean_paired_diff": mean_diff,
        "effect_size_mean_over_sd": effect,
        "bootstrap_ci": ci,
        "warning": small_n_warning(n, cfg.evaluation.small_n_warning_below),
    }


def decide_verdict(parent_results, metric="pairwise_concordance"):
    """Section-J verdict: 'ensemble_supported' if ensemble beats MFE on the metric
    for EVERY parent; 'mfe_supported' if the reverse; else 'no_detectable_difference'.
    """
    comps = []
    for pr in parent_results:
        e = pr["methods"]["ensemble"][metric]
        m = pr["methods"]["mfe"][metric]
        if np.isfinite(e) and np.isfinite(m):
            comps.append((e, m))
    if not comps:
        return "no_detectable_difference"
    if all(e > m for e, m in comps):
        return "ensemble_supported"
    if all(m > e for e, m in comps):
        return "mfe_supported"
    return "no_detectable_difference"


def pick_primary_threshold_result(results_by_threshold, cfg):
    """Select the headline result for the primary threshold (decision_rules
    .primary_threshold). Reads the config key so it is behaviorally wired."""
    return results_by_threshold[cfg.decision_rules.primary_threshold]


def select_rank_metric_parents(parents, cfg):
    """Parent ids used for rank metrics: in primary_parents, not excluded (H)."""
    return [
        pid
        for pid in parents
        if pid in cfg.evaluation.primary_parents
        and pid not in cfg.evaluation.rank_metric_excluded_parents
    ]


def enabled_baselines(cfg):
    """Baseline names whose config flag is on (CONTEXT 5.7)."""
    b = cfg.baselines
    # shuffle_control is a diagnostic (controls_extra), not a per-candidate ranking
    # baseline, so it is intentionally NOT included here.
    return [
        n
        for n in (
            "length_only",
            "primer_first",
            "trim_unpaired_termini",
            "random",
        )
        if getattr(b, n)
    ]


def success_ratio_sensitivity_labels(ratios, censored, cfg):
    """labels per threshold in [primary] + success_ratio_sensitivity."""
    thresholds = [cfg.evaluation.success_ratio] + list(
        cfg.evaluation.success_ratio_sensitivity
    )
    return {
        t: [
            outcome_label(r, c, t, cfg.evaluation.censored_no_binding_counts_as)
            for r, c in zip(ratios, censored)
        ]
        for t in thresholds
    }


def min_length_candidate_counts(cfg, n):
    """Candidate counts per min_length in [primary] + min_length_sensitivity."""
    mls = [cfg.candidates.min_length] + list(cfg.evaluation.min_length_sensitivity)
    return {ml: count_terminal_candidates(n, ml) for ml in mls}


# ----------------------------------------------------------------- PREREG guard


def _git_tag_exists(tag, repo_dir) -> bool:
    try:
        r = subprocess.run(
            ["git", "-C", str(repo_dir), "tag", "--list", tag],
            capture_output=True,
            text=True,
        )
        return r.returncode == 0 and tag in r.stdout.split()
    except Exception:
        return False


def _config_sha_at_tag(tag, repo_dir, rel_config):
    try:
        r = subprocess.run(
            ["git", "-C", str(repo_dir), "show", f"{tag}:{rel_config}"],
            capture_output=True,
        )
        if r.returncode != 0:
            return None
        return hashlib.sha256(r.stdout).hexdigest()
    except Exception:
        return None


def _prereg_freeze_fields(text):
    """Return (date, sha256, commit, all_filled). A field is 'filled' if present
    and not a '____' blank."""

    def grab(label):
        m = re.search(label + r":\s*(\S+)", text)
        return m.group(1).strip() if m else ""

    date = grab(r"Frozen on \(date\)")
    sha = grab(r"config\.yaml sha256")
    commit = grab(r"git commit")

    def ok(v):
        return bool(v) and set(v) != {"_"}

    return date, sha, commit, (ok(date) and ok(sha) and ok(commit))


def is_prereg_frozen(
    prereg_path="PREREG.md",
    config_path=None,
    repo_dir=None,
    tag="prereg-v1",
    rel_config="config.yaml",
    _tag_exists=None,
    _tag_config_sha=None,
) -> bool:
    """Real-label evaluation is allowed only when the PREREG is frozen. Frozen iff
    ALL of:
      (1) the git tag `prereg-v1` exists;
      (2) PREREG.md date/hash/commit fields are filled (no '____');
      (3) the sha256 written in PREREG.md equals the sha256 of config.yaml at the
          tagged commit; and
      (4) the working-tree config.yaml still equals that sha256.
    Any missing/mismatched piece returns False. A path with no surrounding git repo
    (e.g. a tmp file in a test) has no tag and returns False. The `_tag_exists` and
    `_tag_config_sha` hooks are for testing each failure mode without real tags.
    """
    p = Path(prereg_path)
    try:
        text = p.read_text()
    except FileNotFoundError:
        return False
    repo_dir = Path(repo_dir) if repo_dir else p.resolve().parent
    config_path = Path(config_path) if config_path else (repo_dir / rel_config)

    tag_exists = (
        _tag_exists if _tag_exists is not None else _git_tag_exists(tag, repo_dir)
    )
    if not tag_exists:
        return False
    _date, sha_field, _commit, filled = _prereg_freeze_fields(text)
    if not filled:
        return False
    tagged_sha = (
        _tag_config_sha
        if _tag_config_sha is not None
        else _config_sha_at_tag(tag, repo_dir, rel_config)
    )
    if not tagged_sha or sha_field.lower() != tagged_sha.lower():
        return False
    try:
        wt_sha = hashlib.sha256(config_path.read_bytes()).hexdigest()
    except FileNotFoundError:
        return False
    return wt_sha.lower() == tagged_sha.lower()
