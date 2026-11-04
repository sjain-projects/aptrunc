"""Phase 5: the pre-registered retrospective evaluation (prereg-v1).

Runs ONCE on the real, published data under the frozen rules in config/prereg.yaml. It uses
real Kd LABELS for EVALUATION only; the disruption score itself reads no label and fits
nothing. Everything here is retrospective; there are zero experimental results from us.

Primary question (verbatim): "Can scoring aptamer truncations by their full range of
possible folded shapes predict which ones actually retain function better than scoring by a
single predicted shape?"  Operationally: does the ensemble disruption D separate functional
from nonfunctional truncations better than the MFE-only degenerate case, and does it add
information BEYOND length?
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

from . import baselines, controls, pipeline, score
from .config import load_config
from .evaluate import load_benchmark
from .fold import fold
from .generate import generate_terminal, retained_indices

# monovalent (Na+ + K+) molarity from each parent's recorded assay buffer; AChE not stated.
BUFFER_MONOVALENT_M = {"CAP": 0.105, "BP60": 0.125, "KAN": 0.05, "ACHE": None}


# ----------------------------- metrics ------------------------------------- #
def auroc(predictor, positive) -> float:
    """AUROC = P(predictor higher for a positive than a negative), ties = 0.5.
    `predictor` should be oriented so HIGHER = more likely positive (functional)."""
    predictor = np.asarray(predictor, float)
    positive = np.asarray(positive, bool)
    pos, neg = predictor[positive], predictor[~positive]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    gt = (pos[:, None] > neg[None, :]).sum()
    eq = (pos[:, None] == neg[None, :]).sum()
    return float((gt + 0.5 * eq) / (len(pos) * len(neg)))


def spearman(x, y) -> float:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float("nan")
    return float(stats.spearmanr(x, y).statistic)


def partial_spearman(D, y, L) -> float:
    """Spearman(D, y) controlling for L, via the first-order partial-correlation formula."""
    r_dy, r_dl, r_yl = spearman(D, y), spearman(D, L), spearman(y, L)
    denom = np.sqrt(max(1e-12, (1 - r_dl ** 2) * (1 - r_yl ** 2)))
    if not np.isfinite(denom) or denom == 0:
        return float("nan")
    return float((r_dy - r_dl * r_yl) / denom)


def residualize(D, L):
    """Residual of D after a linear fit on L (fraction removed)."""
    D = np.asarray(D, float)
    L = np.asarray(L, float)
    A = np.column_stack([np.ones_like(L), L])
    coef, *_ = np.linalg.lstsq(A, D, rcond=None)
    return D - A @ coef


# ----------------------- per-parent scoring -------------------------------- #
def score_measured(parent, temp, salt):
    """Score each MEASURED terminal variant of a parent (variants are raw CSV dict rows):
    D_ensemble, D_mfe, fraction removed, functional label (1/0), log10 fold-change."""
    pseq = parent.sequence
    pf = fold(pseq, "DNA", temp, salt)
    rows = []
    for v in parent.variants:
        s, e = int(v["start"]), int(v["end"])
        ridx = retained_indices(s, e)
        r = score.score_candidate(pf, pseq, ridx, "DNA", temp, salt)
        frac = (len(pseq) - (e - s + 1)) / len(pseq)
        censored = str(v.get("censored_no_binding")) == "True"
        rv = v.get("ratio_vs_parent")
        ratio = float(rv) if rv not in (None, "") else None
        functional = (not censored) and (ratio is not None) and ratio <= 2.0
        rows.append({
            "variant_id": v["variant_id"], "start": s, "end": e,
            "length": e - s + 1, "frac_removed": frac,
            "D_ensemble": r["D_ensemble"], "D_mfe": r["D_mfe"],
            "censored": censored, "ratio": ratio,
            "log10_ratio": (float("nan") if (censored or ratio is None)
                            else float(np.log10(ratio))),
            "functional": bool(functional),
        })
    return pf, pd.DataFrame(rows)


def baseline_aurocs(parent, df, pf, seed, primer5, primer3, n_random=1000):
    """AUROC of each fixed baseline on the measured variants (predictor oriented so
    higher = predicted functional). Random -> mean + 95% CI over n_random seeds."""
    func = df["functional"].to_numpy(bool)
    cand = df.rename(columns={}).copy()
    cand["a"] = df["start"] - 1
    cand["b"] = pf.n - df["end"]
    cand["length_reduction"] = df["frac_removed"]
    out = {}
    # mfe-only: lower D_mfe = functional
    out["mfe_only"] = auroc(-df["D_mfe"].to_numpy(), func)
    # length-only: less removed = functional
    out["length_only"] = auroc(-df["frac_removed"].to_numpy(), func)
    # primer-first: prefer removing primers (higher score = preferred = predicted functional)
    out["primer_first"] = auroc(
        baselines.score_primer_first(cand, primer5, primer3, pf.n), func)
    # trim-unpaired-termini: safer trim = predicted functional
    out["trim_unpaired_termini"] = auroc(
        baselines.score_trim_unpaired_termini(cand, pf), func)
    # random: distribution
    rand = [auroc(baselines.score_random(cand, seed + i), func) for i in range(n_random)]
    rand = np.array(rand)
    out["random_mean"] = float(np.nanmean(rand))
    out["random_ci"] = [float(np.nanpercentile(rand, 2.5)),
                        float(np.nanpercentile(rand, 97.5))]
    return out


def frontier_and_membership(parent, df, cfg, temp, salt):
    """Enumerate ALL terminal candidates, find the ensemble frontier + knee, and report
    (descriptively) whether each measured FUNCTIONAL variant lies on the frontier or in the
    top-3 lowest-D candidates. NOT a trial-reduction claim."""
    cfg.folding.kind_default = "DNA"
    cfg.folding.temperature_C = temp
    cfg.folding.salt_molar = salt
    pf, cand = pipeline.score_all_candidates(cfg, parent.sequence)
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    on_front = set(zip(cand[ens["mask"]]["start"].astype(int),
                       cand[ens["mask"]]["end"].astype(int)))
    order = cand.assign(D=cand["D_ensemble"]).sort_values(
        ["D", "start"]).reset_index(drop=True)
    top3 = set(zip(order["start"].astype(int)[:3], order["end"].astype(int)[:3]))
    lead = cand.iloc[ens["leading_global"]]
    members = []
    for r in df[df["functional"]].itertuples():
        members.append({"variant_id": r.variant_id, "start": int(r.start),
                        "end": int(r.end),
                        "on_frontier": (int(r.start), int(r.end)) in on_front,
                        "in_top3_lowest_D": (int(r.start), int(r.end)) in top3})
    return {"n_candidates": int(len(cand)),
            "leading_knee": {"start": int(lead["start"]), "end": int(lead["end"]),
                             "has_knee": bool(ens["lead"]["has_knee"]),
                             "prominence": round(float(ens["lead"]["prominence"]), 4)},
            "functional_membership": members}


def shuffle_null(parent, df, temp, salt, n_shuffles, seed):
    """Dinucleotide-preserving shuffle null: for each measured variant (start,end), the null
    is D of that same cut applied to n_shuffles shuffled parents. Report the percentile of the
    real D within the null. Control for generic foldability, not a validity proof."""
    rng = np.random.default_rng(seed)
    pseq = parent.sequence
    shuffles = [controls.dinucleotide_shuffle(pseq, rng) for _ in range(n_shuffles)]
    shuf_folds = [fold(s, "DNA", temp, salt) for s in shuffles]
    pct = {}
    for r in df.itertuples():
        ridx = retained_indices(int(r.start), int(r.end))
        null = []
        for s, sf in zip(shuffles, shuf_folds):
            cf = score.fold_candidate(s, ridx, "DNA", temp, salt)
            null.append(score.score_ensemble(sf, cf, ridx)[1])
        null = np.array(null)
        pct[r.variant_id] = float((null < r.D_ensemble).mean() * 100.0)
    return pct


# ------------------------------ driver ------------------------------------- #
def run(prereg_path="config/prereg.yaml", data_dir="data", out_dir="results/retro",
        cfg_path="config.yaml") -> dict:
    prereg = yaml.safe_load(open(prereg_path))
    temp = float(prereg["folding"]["temperature_C"])
    seed = int(prereg["statistics"]["seed"])
    n_boot = int(prereg["statistics"]["bootstrap_resamples"])
    n_shuf = int(prereg["shuffle_null"]["n_shuffles"])
    auroc_parents = prereg["metrics"]["auroc_parents"]

    import csv as _csv
    parents, report = load_benchmark(Path(data_dir))
    prows = {r["parent_id"]: r
             for r in _csv.DictReader(open(Path(data_dir) / "parents.csv"))}
    cfg = load_config(cfg_path)

    per_variant, per_parent = [], {}
    for pid, parent in parents.items():
        prow = prows[pid]
        primer5 = int(prow["primer_5p_end"]) if prow.get("primer_5p_end") else None
        primer3 = int(prow["primer_3p_start"]) if prow.get("primer_3p_start") else None
        salt = BUFFER_MONOVALENT_M.get(pid)
        pf, df = score_measured(parent, temp, salt)
        df["parent"] = pid
        n_func = int(df["functional"].sum())
        n_non = int((~df["functional"]).sum())
        entry = {"n_variants": len(df), "n_functional": n_func,
                 "n_nonfunctional": n_non, "salt_molar": salt}
        if pid in auroc_parents and n_func > 0 and n_non > 0:
            func = df["functional"].to_numpy(bool)
            De, Dm, L = (df["D_ensemble"].to_numpy(), df["D_mfe"].to_numpy(),
                         df["frac_removed"].to_numpy())
            entry["auroc_ensemble"] = auroc(-De, func)
            entry["auroc_mfe"] = auroc(-Dm, func)
            entry["auroc_length_only"] = auroc(-L, func)
            entry["auroc_ensemble_residual_vs_length"] = auroc(-residualize(De, L), func)
            nc = df[~df["censored"]]
            entry["spearman_ensemble"] = spearman(nc["D_ensemble"], nc["log10_ratio"])
            entry["spearman_mfe"] = spearman(nc["D_mfe"], nc["log10_ratio"])
            entry["partial_spearman_ensemble_given_length"] = partial_spearman(
                nc["D_ensemble"].to_numpy(), nc["log10_ratio"].to_numpy(),
                nc["frac_removed"].to_numpy())
            entry["baselines"] = baseline_aurocs(parent, df, pf, seed, primer5, primer3)
            entry["frontier"] = frontier_and_membership(parent, df, load_config(cfg_path),
                                                        temp, salt)
        entry["shuffle_percentile_ensemble"] = shuffle_null(parent, df, temp, salt,
                                                            n_shuf, seed)
        for r in df.to_dict("records"):
            r["shuffle_percentile_ensemble"] = entry["shuffle_percentile_ensemble"].get(
                r["variant_id"])
            per_variant.append(r)
        per_parent[pid] = entry

    # ensemble-minus-MFE paired difference across AUROC parents
    diffs = {pid: per_parent[pid]["auroc_ensemble"] - per_parent[pid]["auroc_mfe"]
             for pid in auroc_parents if "auroc_ensemble" in per_parent[pid]}
    dvals = np.array(list(diffs.values()))
    rng = np.random.default_rng(seed)
    boot = [np.mean(rng.choice(dvals, len(dvals), replace=True)) for _ in range(n_boot)]
    n_pos = int((dvals > 0).sum())
    n_eff = int((dvals != 0).sum())
    sign_p = float(stats.binomtest(n_pos, n_eff, 0.5).pvalue) if n_eff else float("nan")
    ens_vs_mfe = {
        "per_parent_diff": {k: round(v, 4) for k, v in diffs.items()},
        "mean_diff": round(float(dvals.mean()), 4),
        "bootstrap_ci_95": [round(float(np.percentile(boot, 2.5)), 4),
                            round(float(np.percentile(boot, 97.5)), 4)],
        "sign_test_p": round(sign_p, 4),
        "n_parents": len(dvals),
        "note": "n is tiny; the CI is very wide. Lead with effect sizes, not p.",
    }

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(per_variant).to_csv(out / "per_variant.csv", index=False)
    results = {"prereg_version": prereg["prereg_version"],
               "folding_temperature_C": temp, "per_parent": per_parent,
               "ensemble_minus_mfe": ens_vs_mfe,
               "loader_report": report,
               "disclaimer": "Retrospective; zero experimental results from us. n=4 DNA parents."}
    (out / "metrics.json").write_text(json.dumps(results, indent=2, default=str) + "\n")
    _write_manifest(out / "manifest.json", prereg_path)
    return results


def _write_manifest(path, prereg_path):
    import RNA
    import scipy
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"],
                                         text=True).strip()
    except Exception:
        commit = "unknown"
    import hashlib
    prereg_sha = hashlib.sha256(Path(prereg_path).read_bytes()).hexdigest()
    Path(path).write_text(json.dumps({
        "git_commit": commit, "prereg_sha256": prereg_sha,
        "viennarna": RNA.__version__, "numpy": np.__version__,
        "scipy": scipy.__version__, "pandas": pd.__version__,
    }, indent=2) + "\n")


def _scores_for_condition(parents, temp, salt_mode):
    """Score measured variants of every parent at one (temperature, salt-mode) condition."""
    out = {}
    for pid, parent in parents.items():
        salt = BUFFER_MONOVALENT_M.get(pid) if salt_mode == "buffer_matched" else None
        _pf, df = score_measured(parent, temp, salt)
        out[pid] = df
    return out


def sensitivity(prereg_path="config/prereg.yaml", data_dir="data",
                out_dir="results/retro"):
    """Sweep the pre-registered sensitivity grid (folding temperature x salt x label
    threshold x length floor) and report whether 'ensemble beats MFE' holds. Cheap: refolds
    only the measured variants per (temp, salt). Reads labels for evaluation only."""
    prereg = yaml.safe_load(open(prereg_path))
    s = prereg["sensitivity"]
    temps = [float(t) for t in s["folding_temperature_C"]]
    salt_modes = ["buffer_matched", "default"]
    labels = [float(x) for x in s["label_threshold_ratio"]]
    floors = [int(x) for x in s["min_length_floor"]]
    auroc_parents = prereg["metrics"]["auroc_parents"]
    parents, _ = load_benchmark(Path(data_dir))

    grid = []
    for temp in temps:
        for salt_mode in salt_modes:
            scores = _scores_for_condition(parents, temp, salt_mode)
            for thr in labels:
                for floor in floors:
                    diffs = []
                    per = {}
                    for pid in auroc_parents:
                        d = scores[pid]
                        d = d[d["length"] >= floor]
                        ratio = d["ratio"].to_numpy(dtype=float)
                        cens = d["censored"].to_numpy(bool)
                        func = (~cens) & np.isfinite(ratio) & (ratio <= thr)
                        if func.sum() == 0 or (~func).sum() == 0:
                            continue
                        ae = auroc(-d["D_ensemble"].to_numpy(), func)
                        am = auroc(-d["D_mfe"].to_numpy(), func)
                        per[pid] = {"auroc_ensemble": round(ae, 3),
                                    "auroc_mfe": round(am, 3), "diff": round(ae - am, 3)}
                        diffs.append(ae - am)
                    grid.append({
                        "temp_C": temp, "salt": salt_mode, "label_ratio": thr,
                        "length_floor": floor, "n_parents": len(diffs),
                        "mean_diff": round(float(np.mean(diffs)), 3) if diffs else None,
                        "ensemble_wins": int(sum(1 for x in diffs if x > 0)),
                        "per_parent": per})
    cells = [g for g in grid if g["n_parents"] > 0]
    n_all_win = sum(1 for g in cells if g["ensemble_wins"] == g["n_parents"])
    n_mean_pos = sum(1 for g in cells if g["mean_diff"] and g["mean_diff"] > 0)
    summary = {"n_cells": len(cells),
               "cells_ensemble_wins_all_parents": n_all_win,
               "cells_mean_diff_positive": n_mean_pos,
               "grid": grid}
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    (Path(out_dir) / "sensitivity.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def generate_plots(results_dir="results/retro", out_dir="docs/results_phase5",
                   cfg_path="config.yaml", data_dir="data",
                   prereg_path="config/prereg.yaml"):
    """Read the saved results and write the five pre-registered plots (committed)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from . import viz
    res = json.loads((Path(results_dir) / "metrics.json").read_text())
    pv = pd.read_csv(Path(results_dir) / "per_variant.csv")
    temp = float(res["folding_temperature_C"])
    pp = res["per_parent"]
    aur = [p for p in ("ACHE", "CAP", "BP60") if "auroc_ensemble" in pp.get(p, {})]
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    DISC = ("Retrospective predictions of folding on published data; zero experimental "
            "results from us. n=4 DNA parents.")

    # 1. disruption vs log fold-change, colored by outcome
    fig, axes = plt.subplots(1, len(aur), figsize=(4.2 * len(aur), 4), squeeze=False)
    for ax, pid in zip(axes[0], aur):
        d = pv[(pv["parent"] == pid) & (~pv["censored"])]
        c = ["#1b9e77" if f else "#d95f02" for f in d["functional"]]
        ax.scatter(d["D_ensemble"], d["log10_ratio"], c=c, s=40)
        ax.axhline(np.log10(2.0), ls="--", c="gray", lw=1)
        ax.set_title(f"{pid} (rho={pp[pid]['spearman_ensemble']:.2f})", fontsize=10)
        ax.set_xlabel("ensemble predicted disruption D")
    axes[0][0].set_ylabel("log10 Kd(variant)/Kd(parent)")
    fig.suptitle("Predicted disruption vs fold-change (green=functional, orange=non)\n"
                 + DISC, fontsize=9)
    fig.tight_layout(); fig.savefig(out / "01_disruption_vs_foldchange.png", dpi=150)
    plt.close(fig)

    # 2. frontier + knee per parent (regenerate; fold cache warm)
    cfg = load_config(cfg_path)
    cfg.folding.temperature_C = temp
    parents, _ = load_benchmark(Path(data_dir))
    fig, axes = plt.subplots(1, len(aur), figsize=(4.2 * len(aur), 4), squeeze=False)
    for ax, pid in zip(axes[0], aur):
        cfg.folding.kind_default = "DNA"
        cfg.folding.salt_molar = BUFFER_MONOVALENT_M.get(pid)
        _pf, cand = pipeline.score_all_candidates(cfg, parents[pid].sequence)
        ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
        L, D, m = ens["L_scaled"], ens["D_norm"], ens["mask"]
        ax.scatter(L[~m], D[~m], s=6, c="lightgray")
        ax.scatter(L[m], D[m], s=18, c=viz.FRONTIER_COLOR)
        lg = ens["leading_global"]
        ax.scatter([L[lg]], [D[lg]], s=140, marker="*", c=viz.LEADING_COLOR)
        ax.set_title(f"{pid} knee prom={ens['lead']['prominence']:.2f}", fontsize=10)
        ax.set_xlabel("length reduction (scaled)")
    axes[0][0].set_ylabel("predicted disruption D (norm)")
    fig.suptitle("Pareto frontier + knee (ensemble)\n" + DISC, fontsize=9)
    fig.tight_layout(); fig.savefig(out / "02_frontier_knee.png", dpi=150)
    plt.close(fig)

    # 3. ensemble vs MFE AUROC
    fig, ax = plt.subplots(figsize=(6, 4))
    x = np.arange(len(aur)); w = 0.38
    ax.bar(x - w / 2, [pp[p]["auroc_ensemble"] for p in aur], w,
           color="#1b9e77", label="ensemble")
    ax.bar(x + w / 2, [pp[p]["auroc_mfe"] for p in aur], w,
           color="#d95f02", label="MFE-only")
    ax.axhline(0.5, ls="--", c="gray", lw=1)
    ax.set_xticks(x); ax.set_xticklabels(aur)
    ax.set_ylabel("AUROC (functional vs nonfunctional)"); ax.set_ylim(0, 1)
    emm = res["ensemble_minus_mfe"]
    ax.set_title(f"Ensemble vs MFE AUROC; mean diff {emm['mean_diff']:+.3f} "
                 f"CI{emm['bootstrap_ci_95']}, sign p={emm['sign_test_p']}\n" + DISC,
                 fontsize=8)
    ax.legend(); fig.tight_layout(); fig.savefig(out / "03_auroc_ensemble_vs_mfe.png", dpi=150)
    plt.close(fig)

    # 4. length-adjusted comparison
    fig, ax = plt.subplots(figsize=(6.5, 4))
    x = np.arange(len(aur)); w = 0.27
    ax.bar(x - w, [pp[p]["auroc_ensemble"] for p in aur], w, color="#1b9e77",
           label="ensemble D")
    ax.bar(x, [pp[p]["auroc_ensemble_residual_vs_length"] for p in aur], w,
           color="#7570b3", label="ensemble residual (length removed)")
    ax.bar(x + w, [pp[p]["auroc_length_only"] for p in aur], w, color="#999999",
           label="length-only")
    ax.axhline(0.5, ls="--", c="gray", lw=1)
    ax.set_xticks(x); ax.set_xticklabels(aur); ax.set_ylim(0, 1)
    ax.set_ylabel("AUROC"); ax.legend(fontsize=8)
    ax.set_title("Length-adjusted: does disruption add information beyond length?\n" + DISC,
                 fontsize=8)
    fig.tight_layout(); fig.savefig(out / "04_length_adjusted.png", dpi=150)
    plt.close(fig)

    # 5. shuffle-null percentiles
    fig, ax = plt.subplots(figsize=(7, 4))
    for i, pid in enumerate(["ACHE", "CAP", "BP60", "KAN"]):
        d = pv[pv["parent"] == pid]
        ax.scatter([i] * len(d), d["shuffle_percentile_ensemble"], s=25, alpha=0.7)
    ax.axhline(50, ls="--", c="gray", lw=1)
    ax.set_xticks(range(4)); ax.set_xticklabels(["ACHE", "CAP", "BP60", "KAN"])
    ax.set_ylabel("percentile of real D vs dinucleotide-shuffle null")
    ax.set_title("Shuffle null (generic-foldability control, NOT a validity proof)\n" + DISC,
                 fontsize=8)
    fig.tight_layout(); fig.savefig(out / "05_shuffle_null_percentiles.png", dpi=150)
    plt.close(fig)
    return str(out)


def main(argv=None):
    res = run()
    print(json.dumps(res["ensemble_minus_mfe"], indent=2))


if __name__ == "__main__":
    main()
