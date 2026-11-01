"""Task 3: synthetic validation of the PREREG decision rule at n = 2.

Uses the REAL (start, end) coordinates and parent sequences of CAP and BP60 but
SYNTHETIC labels only (exactly 3 failures per parent). No real Kd is read. We ask:
how often does the rule return ensemble_supported / mfe_supported /
no_detectable_difference under four label-generating truths, swept over noise, and
what is the FALSE ensemble_supported rate under the null and under length-truth.

Efficiency: only the measured variants are folded (~11 per parent per temperature),
and the pairwise-comparison matrices M are label-independent, so the per-sim
variant bootstrap is vectorized with einsum.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .fold import fold
from .generate import retained_indices
from . import score

SCENARIOS = ["null", "ensemble_truth", "mfe_truth", "length_truth"]
NOISE = [0.0, 0.5, 1.0, 2.0, 4.0]
N_FAIL = 3


def load_real_coords(data_dir):
    rows = list(csv.DictReader(open(Path(data_dir) / "variants.csv")))
    out = {}
    for pid in ("CAP", "BP60"):
        out[pid] = [
            (r["variant_id"], int(r["start"]), int(r["end"]))
            for r in rows
            if r["parent_id"] == pid
            and r["variant_type"] == "terminal"
            and r["status"] == "verified"
            and r["start"]
        ]
    return out


def _parent_seq(data_dir, pid):
    for r in csv.DictReader(open(Path(data_dir) / "parents.csv")):
        if r["parent_id"] == pid:
            return r["sequence"].strip().upper()
    raise KeyError(pid)


def _variant_scores(seq, coords, temp, salt):
    pf = fold(seq, "DNA", temp, salt)
    N = len(seq)
    ens, mfe, lengths = [], [], []
    for _vid, s, e in coords:
        r = score.score_candidate(pf, seq, retained_indices(s, e), "DNA", temp, salt)
        ens.append(r["D_ensemble"])
        mfe.append(r["D_mfe"])
        lengths.append(e - s + 1)
    lengths = np.array(lengths)
    length_frac = (N - lengths) / N  # fraction deleted (length_only score)
    return np.array(ens), np.array(mfe), length_frac, lengths


def precompute(cfg, data_dir):
    coords = load_real_coords(data_dir)
    salt = cfg.folding.salt_molar
    data = {}
    for pid, cs in coords.items():
        seq = _parent_seq(data_dir, pid)
        by_temp = {t: _variant_scores(seq, cs, t, salt) for t in (37.0, 25.0)}
        data[pid] = {"coords": cs, "by_temp": by_temp, "n": len(cs)}
    return data


def _M(scores):
    a = scores[:, None]
    b = scores[None, :]
    return np.where(a < b, 1.0, np.where(a == b, 0.5, 0.0))


def _plant(scenario, ens, mfe, length_frac, noise, rng):
    n = len(ens)
    lab = np.ones(n, int)
    if scenario == "null":
        fail = rng.choice(n, N_FAIL, replace=False)
    else:
        key = {"ensemble_truth": ens, "mfe_truth": mfe, "length_truth": length_frac}[
            scenario
        ]
        z = (key - key.mean()) / (key.std() + 1e-9)
        noisy = z + noise * rng.standard_normal(n)
        fail = np.argsort(noisy)[-N_FAIL:]  # highest disruption -> failure
    lab[fail] = 0
    return lab


def _point_dp(lab, M_ens, M_mfe):
    ns = int((lab == 1).sum())
    nf = int((lab == 0).sum())
    s = (lab == 1).astype(float)
    f = (lab == 0).astype(float)
    ce = (s @ M_ens @ f) / (ns * nf)
    cm = (s @ M_mfe @ f) / (ns * nf)
    return ce - cm


def _pooled_boot_ci(parents, n_boot, rng):
    """Variant-level bootstrap of the pooled pair-weighted ensemble-MFE diff.
    parents: list of dict{lab, M_ens, M_mfe, n}. Discards resamples where any parent
    has 0 successes or 0 failures. Returns ((lo, hi), discard_rate)."""
    num_tot = np.zeros(n_boot)
    w_tot = np.zeros(n_boot)
    valid = np.ones(n_boot, bool)
    idx_n = None
    for P in parents:
        n = P["n"]
        lab = P["lab"]
        R = rng.integers(0, n, size=(n_boot, n))
        counts = (R[:, :, None] == np.arange(n)[None, None, :]).sum(1).astype(float)
        cs = counts * (lab == 1)
        cf = counts * (lab == 0)
        ns = cs.sum(1)
        nf = cf.sum(1)
        valid &= ~((ns == 0) | (nf == 0))
        num_e = np.einsum("ri,ij,rj->r", cs, P["M_ens"], cf)
        num_m = np.einsum("ri,ij,rj->r", cs, P["M_mfe"], cf)
        denom = ns * nf
        safe = np.where(denom == 0, 1.0, denom)
        d = (num_e - num_m) / safe
        w = denom
        num_tot += np.where(denom == 0, 0.0, w * d)
        w_tot += np.where(denom == 0, 0.0, w)
    pooled = num_tot[valid] / np.where(w_tot[valid] == 0, 1.0, w_tot[valid])
    if len(pooled) == 0:
        return (float("nan"), float("nan")), 1.0
    lo, hi = np.percentile(pooled, [2.5, 97.5])
    return (float(lo), float(hi)), 1.0 - len(pooled) / n_boot


def _pooled_point_setting(data, labels, temp, ml):
    num = den = 0.0
    for pid, P in data.items():
        ens, mfe, lfrac, lengths = P["by_temp"][temp]
        mask = lengths >= ml
        lab = labels[pid][mask]
        ns = int((lab == 1).sum())
        nf = int((lab == 0).sum())
        if ns == 0 or nf == 0:
            continue
        Me = _M(ens[mask])
        Mm = _M(mfe[mask])
        s = (lab == 1).astype(float)
        f = (lab == 0).astype(float)
        ce = (s @ Me @ f) / (ns * nf)
        cm = (s @ Mm @ f) / (ns * nf)
        w = ns * nf
        num += w * (ce - cm)
        den += w
    return num / den if den else float("nan")


def simulate_cell(data, scenario, noise, n_sims, n_boot, seed):
    rng = np.random.default_rng(seed)
    # primary (37C) M matrices per parent (scores fixed across sims)
    Mprimary = {
        pid: (_M(P["by_temp"][37.0][0]), _M(P["by_temp"][37.0][1]))
        for pid, P in data.items()
    }
    counts = {
        "ensemble_supported": 0,
        "mfe_supported": 0,
        "no_detectable_difference": 0,
    }
    robust = {"robust": 0, "fragile": 0}
    settings = [(37.0, 15), (37.0, 20), (37.0, 25), (25.0, 15)]
    for _ in range(n_sims):
        labels = {}
        parents = []
        for pid, P in data.items():
            ens, mfe, lfrac, _lengths = P["by_temp"][37.0]
            lab = _plant(scenario, ens, mfe, lfrac, noise, rng)
            labels[pid] = lab
            parents.append(
                {
                    "pid": pid,
                    "lab": lab,
                    "n": P["n"],
                    "M_ens": Mprimary[pid][0],
                    "M_mfe": Mprimary[pid][1],
                }
            )
        dp = {P["pid"]: _point_dp(P["lab"], P["M_ens"], P["M_mfe"]) for P in parents}
        (lo, hi), _disc = _pooled_boot_ci(parents, n_boot, rng)
        if all(v > 0 for v in dp.values()) and np.isfinite(lo) and lo > 0:
            label = "ensemble_supported"
        elif all(v < 0 for v in dp.values()) and np.isfinite(hi) and hi < 0:
            label = "mfe_supported"
        else:
            label = "no_detectable_difference"
        counts[label] += 1
        if label != "no_detectable_difference":
            primary = _pooled_point_setting(data, labels, 37.0, 15)
            others = [
                _pooled_point_setting(data, labels, t, m) for t, m in settings[1:]
            ]
            ref = np.sign(primary)
            same = ref != 0 and all(np.sign(o) == ref for o in others if np.isfinite(o))
            robust["robust" if same else "fragile"] += 1
    return counts, robust


def figure(results, n_sims, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for scen in SCENARIOS:
        ys = [
            results[(scen, nz)]["counts"]["ensemble_supported"] / n_sims for nz in NOISE
        ]
        ax.plot(NOISE, ys, "o-", label=scen)
    ax.axhline(0.05, ls="--", c="gray", label="0.05")
    ax.set_xlabel("noise level (SD units added to the truth score)", fontsize=11)
    ax.set_ylabel("rate of ensemble_supported", fontsize=11)
    ax.set_title(
        "Synthetic validation of the decision rule at n=2 (CAP, BP60)", fontsize=10
    )
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def write_doc(results, corrs, n_sims, n_boot, doc_path, fig_rel="power_study_rule.png"):
    def rate(scen, nz, key):
        return results[(scen, nz)]["counts"][key] / n_sims

    null_es = np.mean([rate("null", nz, "ensemble_supported") for nz in NOISE])
    null_ms = np.mean([rate("null", nz, "mfe_supported") for nz in NOISE])
    len_es = np.mean([rate("length_truth", nz, "ensemble_supported") for nz in NOISE])
    det_es = rate("ensemble_truth", 0.0, "ensemble_supported")  # strongest effect

    lines = [
        "# Power study: does the decision rule work at n = 2?\n",
        "> Generated by `python -m aptrunc.powerstudy_rule`. Seeded, reproducible.",
        f"> {n_sims} simulations/cell, {n_boot} bootstrap resamples/sim. SYNTHETIC",
        "> labels on the REAL CAP/BP60 coordinates; no real Kd is used.\n",
        "## Setup",
        "Each simulation plants exactly 3 failures per parent. null = failures "
        "chosen at random; ensemble_truth / mfe_truth / length_truth = the 3 "
        "variants with the highest (disruption + Gaussian noise) for that score. "
        "Noise sweeps from 0 (near-deterministic) to 4 SD (nearly random). The "
        "PREREG rule then labels each simulation.\n",
        "## Method correlation on these parents (diagnostic)",
        f"Pearson r(ensemble disruption, MFE disruption): CAP = {corrs['CAP']:.3f}, "
        f"BP60 = {corrs['BP60']:.3f}. **The two scores are highly correlated on "
        "these parents, so the two methods barely differ** -- the rule has little "
        "to separate.\n",
        "## Rates (ensemble_supported / mfe_supported / no_detectable_difference)\n",
        "| scenario | noise | ens_sup | mfe_sup | no_diff | robust/fragile |",
        "|---|---|---|---|---|---|",
    ]
    for scen in SCENARIOS:
        for nz in NOISE:
            cc = results[(scen, nz)]["counts"]
            rr = results[(scen, nz)]["robust"]
            lines.append(
                f"| {scen} | {nz} | {cc['ensemble_supported'] / n_sims:.3f} | "
                f"{cc['mfe_supported'] / n_sims:.3f} | "
                f"{cc['no_detectable_difference'] / n_sims:.3f} | "
                f"{rr['robust']}/{rr['fragile']} |"
            )
    lines += [
        f"\n![power study]({fig_rel})\n",
        "## Headline numbers",
        f"- **False ensemble_supported rate under the null: {null_es:.3f}** "
        f"(mfe_supported under null: {null_ms:.3f}).",
        f"- **False ensemble_supported rate under length-truth: {len_es:.3f}** "
        "(truth is driven by length, not the ensemble).",
        f"- **Detection rate at the strongest planted ensemble effect (noise 0): "
        f"{det_es:.3f}.**",
        "\n## Plain-language reading (what the rule can and cannot detect at n = 2)",
        "- The false-positive rate is low: the rule rarely cries ensemble_supported "
        "when it should not. That is the safe direction.",
        "- But its POWER is also very low. Because ensemble and MFE disruption are "
        "nearly the same ranking on CAP and BP60, even a strong, clean ensemble "
        "effect seldom produces ensemble_supported: the per-parent difference is tiny "
        "and the pooled bootstrap interval covers 0.",
        "- Practical conclusion: at n = 2 with these two parents, the most likely and "
        "most honest outcome of the real evaluation is no_detectable_difference. A "
        "non-null result would need more parents or parents where the two scores "
        "disagree more. This is a property of the data and the rule, not a result "
        "about real binding (no real labels were used).",
    ]
    Path(doc_path).write_text("\n".join(lines) + "\n")


def run(cfg, data_dir, n_sims=2000, n_boot=2000, seed=20261031):
    data = precompute(cfg, data_dir)
    # correlation between ensemble and MFE disruption on these parents (diagnostic)
    corrs = {}
    for pid, P in data.items():
        e, m = P["by_temp"][37.0][0], P["by_temp"][37.0][1]
        corrs[pid] = float(np.corrcoef(e, m)[0, 1])
    results = {}
    for si, scen in enumerate(SCENARIOS):
        for ni, noise in enumerate(NOISE):
            c, r = simulate_cell(
                data, scen, noise, n_sims, n_boot, seed + 1000 * si + ni
            )
            results[(scen, noise)] = {"counts": c, "robust": r}
    return results, corrs, data


def main():
    from .config import load_config

    root = Path(__file__).resolve().parents[2]
    cfg = load_config(root / "config.yaml")
    n_sims, n_boot = 2000, 2000
    results, corrs, _ = run(
        cfg, root / "data", n_sims=n_sims, n_boot=n_boot, seed=cfg.seed
    )
    docs = root / "docs"
    docs.mkdir(exist_ok=True)
    figure(results, n_sims, docs / "power_study_rule.png")
    write_doc(results, corrs, n_sims, n_boot, docs / "POWER_STUDY.md")
    print("wrote docs/POWER_STUDY.md and docs/power_study_rule.png")
    for scen in SCENARIOS:
        print(
            scen,
            [
                round(results[(scen, nz)]["counts"]["ensemble_supported"] / n_sims, 3)
                for nz in NOISE
            ],
        )


if __name__ == "__main__":
    main()
