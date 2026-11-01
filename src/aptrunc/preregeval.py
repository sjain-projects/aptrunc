"""Task 2: the PREREG v2 evaluation rules (details #1-#7), implemented exactly.

Direction (#1): LOWER predicted disruption = predicted better retention, so a
success should score LOWER than a failure. length_only score = fraction of the
parent deleted (more deletion = worse), i.e. 1 - length/N.

Concordance (#2): over all (success, failure) variant pairs within a parent, 1 if
the success scores strictly lower, 0.5 on exact ties, 0 otherwise; mean over pairs.
Ensemble, MFE and length_only are scored on the SAME pairs.

Mapping (#3): a measured variant maps to the enumerated candidate with the identical
(start, end); variants below min_length or absent are excluded and listed.

Bootstrap (#4): resample VARIANTS within each parent (stratified), the same resample
for all methods; discard resamples with 0 successes or 0 failures and report the
discard rate; pooled statistic = pair-weighted mean concordance difference across
parents; a pair-level bootstrap is reported as a secondary number.

Decision (#6) and length_only (#7) as written in PREREG.md.

The statistics are pure (arrays in) so they are unit-testable without folding;
`build_parent_scores` does the folding. No real Kd labels are used anywhere here.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field

import numpy as np

from . import pipeline

METHODS = ("ensemble", "mfe", "length_only")


@dataclass
class ParentScores:
    pid: str
    labels: np.ndarray  # 1 success / 0 failure, included variants only
    scores: dict  # method -> np.ndarray (lower = better)
    excluded: list = field(default_factory=list)  # (variant_id, reason)
    included_ids: list = field(default_factory=list)

    def n_pairs(self) -> int:
        ns = int(self.labels.sum())
        return ns * (len(self.labels) - ns)


# ------------------------------------------------------------------ pure stats


def concordance(labels, scores) -> float:
    """Fraction of (success, failure) pairs where the success scores LOWER.
    Ties = 0.5. nan if there is no success or no failure (no pairs)."""
    labels = np.asarray(labels)
    scores = np.asarray(scores, dtype=float)
    s = np.where(labels == 1)[0]
    f = np.where(labels == 0)[0]
    if len(s) == 0 or len(f) == 0:
        return float("nan")
    tot = 0.0
    for i in s:
        for j in f:
            si, sj = scores[i], scores[j]
            tot += 1.0 if si < sj else (0.5 if si == sj else 0.0)
    return tot / (len(s) * len(f))


def parent_concordances(ps: ParentScores) -> dict:
    return {m: concordance(ps.labels, ps.scores[m]) for m in METHODS}


def pooled_pairweighted_diff(parents, a="ensemble", b="mfe") -> float:
    """Pair-weighted mean of (concordance_a - concordance_b) across parents."""
    num = den = 0.0
    for ps in parents:
        w = ps.n_pairs()
        if w == 0:
            continue
        ca = concordance(ps.labels, ps.scores[a])
        cb = concordance(ps.labels, ps.scores[b])
        if not (np.isfinite(ca) and np.isfinite(cb)):
            continue
        num += w * (ca - cb)
        den += w
    return num / den if den else float("nan")


def bootstrap_pooled_diff(
    parents, a="ensemble", b="mfe", n_resamples=10000, seed=20261031, level="variant"
):
    """Stratified-within-parent bootstrap of the pooled pair-weighted (a-b) diff.
    level='variant' resamples variants (PREREG #4); level='pair' resamples the
    (success,failure) pairs (secondary). The same resample is applied to a and b.
    Returns (ci_lo, ci_hi, discard_rate, point_estimate)."""
    rng = np.random.default_rng(seed)
    diffs = []
    discarded = 0
    for _ in range(n_resamples):
        num = den = 0.0
        ok = True
        for ps in parents:
            n = len(ps.labels)
            if level == "variant":
                idx = rng.integers(0, n, n)
                lab = ps.labels[idx]
                ns = int(lab.sum())
                nf = n - ns
                if ns == 0 or nf == 0:
                    ok = False
                    break
                w = ns * nf
                ca = concordance(lab, ps.scores[a][idx])
                cb = concordance(lab, ps.scores[b][idx])
            else:  # pair-level
                s = np.where(ps.labels == 1)[0]
                f = np.where(ps.labels == 0)[0]
                if len(s) == 0 or len(f) == 0:
                    ok = False
                    break
                npairs = len(s) * len(f)
                si = s[rng.integers(0, len(s), npairs)]
                fj = f[rng.integers(0, len(f), npairs)]
                w = npairs
                ca = _pair_conc(ps.scores[a], si, fj)
                cb = _pair_conc(ps.scores[b], si, fj)
            num += w * (ca - cb)
            den += w
        if not ok or den == 0:
            discarded += 1
            continue
        diffs.append(num / den)
    if not diffs:
        return (float("nan"), float("nan"), 1.0, float("nan"))
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    return (float(lo), float(hi), discarded / n_resamples, float(np.mean(diffs)))


def _pair_conc(scores, si, fj):
    a = scores[si]
    b = scores[fj]
    return float(np.mean(np.where(a < b, 1.0, np.where(a == b, 0.5, 0.0))))


def decide(parents, pooled_ci, a="ensemble", b="mfe"):
    """PREREG decision rule #6 for a-vs-b (default ensemble vs MFE).
    supported_a iff d_p>0 for ALL parents AND pooled 95% CI excludes 0 (lo>0);
    supported_b mirrors; else no_detectable_difference."""
    d = {
        ps.pid: (
            concordance(ps.labels, ps.scores[a]) - concordance(ps.labels, ps.scores[b])
        )
        for ps in parents
    }
    lo, hi = pooled_ci
    vals = [v for v in d.values() if np.isfinite(v)]
    if len(vals) == len(d) and all(v > 0 for v in vals) and np.isfinite(lo) and lo > 0:
        label = f"{a}_supported"
    elif (
        len(vals) == len(d) and all(v < 0 for v in vals) and np.isfinite(hi) and hi < 0
    ):
        label = f"{b}_supported"
    else:
        label = "no_detectable_difference"
    return label, d


def robustness_label(primary_pooled, sensitivity_pooled, nonnull: bool):
    """Robust iff a non-null pooled difference keeps its sign across every
    sensitivity setting; else fragile. For the null case, report whether the sign
    pattern flips anywhere. Returns (label, sign_flips_bool_or_None)."""
    vals = [v for v in sensitivity_pooled if np.isfinite(v)]
    if not nonnull:
        signs = {
            np.sign(v) for v in ([primary_pooled] + vals) if np.isfinite(v) and v != 0
        }
        return ("n/a (no_detectable_difference)", len(signs) > 1)
    ref = np.sign(primary_pooled)
    same = ref != 0 and all(np.sign(v) == ref for v in vals)
    return ("robust" if same else "fragile", None)


def length_only_verdict(parents, pooled_ci_ens_len):
    """#7: is ensemble above length_only by the same bar as the main decision?
    Returns 'beats length_only' | 'no better than length alone'."""
    label, _ = decide(parents, pooled_ci_ens_len, a="ensemble", b="length_only")
    return (
        "beats length_only"
        if label == "ensemble_supported"
        else "no better than length alone"
    )


# ------------------------------------------------------------------ folding builder


def evaluate_real(
    cfg, data_dir="data", prereg_path="PREREG.md", config_path="config.yaml"
):
    """The REAL-label evaluation path. GATED: refuses unless PREREG is frozen
    (HARD LIMIT 1 / CONTEXT 7.8). Only when frozen does it read real Kd labels and
    run the v2 rules; it is never executed unfrozen (and this session never freezes)."""
    from .evaluate import is_prereg_frozen, load_benchmark, outcome_label

    if not is_prereg_frozen(prereg_path, config_path=config_path):
        raise RuntimeError(
            "real-label evaluation is gated: PREREG.md is not frozen. "
            "Freeze it (fill fields, tag prereg-v1) first."
        )
    # --- only reached when frozen ---
    parents, _ = load_benchmark(data_dir, tuple(cfg.evaluation.include_statuses))
    e = cfg.evaluation
    out = []
    for pid in e.primary_parents:
        pdata = parents[pid]
        variants = []
        for v in pdata.variants:
            ratio = (float(v["kd_value"]) / pdata.kd_value) if v["kd_value"] else None
            cens = str(v.get("censored_no_binding", "")).lower() == "true"
            lab = outcome_label(
                ratio, cens, e.success_ratio, e.censored_no_binding_counts_as
            )
            if lab is None:
                continue
            variants.append(
                {
                    "variant_id": v["variant_id"],
                    "start": int(v["start"]),
                    "end": int(v["end"]),
                    "label": lab,
                    "censored": cens,
                }
            )
        out.append(build_parent_scores(pid, pdata.sequence, variants, cfg))
    ci = bootstrap_pooled_diff(out, "ensemble", "mfe", e.bootstrap_resamples, cfg.seed)
    label, d = decide(out, (ci[0], ci[1]))
    return {"parents": out, "pooled_ci": ci, "label": label, "d_p": d}


def sensitivity_settings(cfg):
    """Named sensitivity settings from config (PREREG decisions 1/3/4/7). Each is a
    dict of overrides passed to a score builder. 'primary' first."""
    e = cfg.evaluation
    out = [("primary", {})]
    for sr in e.success_ratio_sensitivity:
        out.append((f"success_ratio={sr}", {"success_ratio": sr}))
    for ml in e.min_length_sensitivity:
        out.append((f"min_length={ml}", {"min_length": ml}))
    for t in e.temperature_sensitivity_C:
        out.append((f"temperature={t}C", {"temperature": t}))
    if "exclude" in e.censored_no_binding_sensitivity:
        out.append(("no_binding_excluded", {"drop_censored": True}))
    return out


def grid_pooled_diffs(builder, settings, a="ensemble", b="mfe") -> dict:
    """Pooled pair-weighted (a-b) diff under each setting. `builder(overrides)`
    returns the list[ParentScores] for that setting."""
    return {name: pooled_pairweighted_diff(builder(ov), a, b) for name, ov in settings}


def build_parent_scores(
    pid,
    parent_seq,
    variants,
    cfg,
    temperature=None,
    min_length=None,
    drop_censored=False,
):
    """Fold the candidate set under (temperature, min_length) and map each measured
    variant (dict with variant_id, start, end, label, optional censored) to its
    candidate. Excludes variants absent / below min_length (listed). label is taken
    as given (synthetic planted labels); no real Kd is read here."""
    c = copy.deepcopy(cfg)
    if temperature is not None:
        c.folding.temperature_C = temperature
    if min_length is not None:
        c.candidates.min_length = min_length

    _, cand = pipeline.score_all_candidates(c, parent_seq)
    key = {(int(r.start), int(r.end)): i for i, r in enumerate(cand.itertuples())}
    d_ens = cand["D_ensemble"].to_numpy()
    d_mfe = cand["D_mfe"].to_numpy()
    lr = cand["length_reduction"].to_numpy()

    labels, ens, mfe, lo_only, ids, excluded = [], [], [], [], [], []
    for v in variants:
        if drop_censored and v.get("censored"):
            excluded.append(
                (v["variant_id"], "censored no-binding excluded (sensitivity)")
            )
            continue
        k = (int(v["start"]), int(v["end"]))
        if k not in key:
            excluded.append(
                (
                    v["variant_id"],
                    f"not in candidate set at min_length={c.candidates.min_length}",
                )
            )
            continue
        i = key[k]
        labels.append(int(v["label"]))
        ens.append(d_ens[i])
        mfe.append(d_mfe[i])
        lo_only.append(lr[i])
        ids.append(v["variant_id"])

    return ParentScores(
        pid=pid,
        labels=np.asarray(labels, int),
        scores={
            "ensemble": np.asarray(ens, float),
            "mfe": np.asarray(mfe, float),
            "length_only": np.asarray(lo_only, float),
        },
        excluded=excluded,
        included_ids=ids,
    )
