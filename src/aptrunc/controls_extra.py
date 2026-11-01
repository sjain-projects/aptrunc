"""Item 10: shuffle-control comparison (real parent vs its dinucleotide shuffles)
and the baseline orchestrator. No outcome labels anywhere here.

Cost control: scoring every (a,b) for 200 shuffles is infeasible for an 80-nt
parent, so the control scores a FIXED, seeded candidate sample (the same sample
for the real parent and every shuffle). Real and shuffles are therefore compared
like-for-like; this is stated in docs/SHUFFLE_CONTROL.md.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import pipeline, score, baselines, controls
from .fold import fold
from .generate import retained_indices
from .evaluate import enabled_baselines


def _sample_stats(cfg, sequence, cand):
    """Score a fixed candidate sample for `sequence`; return summary stats."""
    kind, temp, salt = (
        cfg.folding.kind_default,
        cfg.folding.temperature_C,
        cfg.folding.salt_molar,
    )
    pf = fold(sequence, kind, temp, salt)
    s = cand["start"].to_numpy()
    e = cand["end"].to_numpy()
    D = np.empty(len(cand))
    for i in range(len(cand)):
        ridx = retained_indices(int(s[i]), int(e[i]))
        D[i] = score.score_candidate(pf, sequence, ridx, kind, temp, salt)["D_ensemble"]
    tmp = cand.copy()
    tmp["D_ensemble"] = D
    a = pipeline.analyze_method(cfg, tmp, "D_ensemble")
    return {
        "mean_D": float(D.mean()),
        "max_D": float(D.max()),
        "frontier_size": int(a["mask"].sum()),
        "knee_prominence": float(a["lead"]["prominence"]),
    }


def shuffle_control_compare(
    seq, cfg, n_shuffles=200, candidate_sample=80, method="dinucleotide", seed=None
):
    """Compare the real parent to `n_shuffles` seeded shuffles on a fixed candidate
    sample. Returns real stats, shuffle distributions, and the percentile of the
    real value within the shuffle distribution for each statistic."""
    seed = cfg.seed if seed is None else seed
    rng = np.random.default_rng(seed)
    full = pipeline.generate_candidates(cfg, len(seq))
    m = min(candidate_sample, len(full))
    rows = np.sort(rng.choice(len(full), m, replace=False))
    cand = full.iloc[rows].reset_index(drop=True)

    real = _sample_stats(cfg, seq, cand)
    shuffler = (
        controls.dinucleotide_shuffle
        if method == "dinucleotide"
        else controls.mononucleotide_shuffle
    )
    dist = {k: [] for k in real}
    for _ in range(n_shuffles):
        st = _sample_stats(cfg, shuffler(seq, rng), cand)
        for k in dist:
            dist[k].append(st[k])

    pct = {k: float((np.asarray(dist[k]) <= real[k]).mean()) for k in real}
    return {
        "parent_len": len(seq),
        "n_shuffles": n_shuffles,
        "candidate_sample": m,
        "method": method,
        "seed": seed,
        "real": real,
        "shuffle_mean": {k: float(np.mean(dist[k])) for k in real},
        "shuffle_sd": {k: float(np.std(dist[k])) for k in real},
        "real_percentile_within_shuffles": pct,
        "shuffle_values": dist,
    }


def run_baselines(cfg, cand, parent_fold=None, primer5=None, primer3=None):
    """Run every ENABLED baseline (cfg.baselines.*) and return {name: ranks}."""
    out = {}
    for name in enabled_baselines(cfg):
        if name == "shuffle_control":
            continue  # handled separately (not a per-candidate ranking)
        out[name] = baselines.rank_baseline(
            name,
            cand,
            parent_fold=parent_fold,
            primer_5p_end=primer5,
            primer_3p_start=primer3,
            seed=cfg.seed,
        )
    return out


def shuffle_figure(result, path, parent_name):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    vals = result["shuffle_values"]["knee_prominence"]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(vals, bins=25, color="lightsteelblue", label="shuffles")
    ax.axvline(
        result["real"]["knee_prominence"],
        color="#e7298a",
        lw=2,
        label=f"real ({result['real']['knee_prominence']:.3f})",
    )
    ax.set_xlabel("knee prominence", fontsize=12)
    ax.set_ylabel("shuffles", fontsize=12)
    ax.set_title(
        f"{parent_name} — knee prominence vs {result['n_shuffles']} "
        f"{result['method']} shuffles",
        fontsize=10,
    )
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def run_and_save(cfg, parents, outdir, docs_dir, n_shuffles=200, candidate_sample=80):
    """parents: list of (pid, name, seq). Saves JSON + figure per parent and a doc."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    Path(docs_dir).mkdir(exist_ok=True)
    rows = []
    for pid, name, seq in parents:
        res = shuffle_control_compare(
            seq, cfg, n_shuffles=n_shuffles, candidate_sample=candidate_sample
        )
        (outdir / f"{pid}_shuffle.json").write_text(json.dumps(res, indent=2))
        shuffle_figure(res, Path(docs_dir) / f"shuffle_{pid}.png", name)
        rows.append((pid, res))

    lines = [
        "# Shuffle control (real parents vs dinucleotide shuffles)\n",
        "> Generated by `python -m aptrunc.controls_extra`. Seeded; no outcome labels.",
        f"> {n_shuffles} shuffles/parent on a fixed seeded sample of "
        f"{candidate_sample} candidates (same sample for real and shuffles).\n",
        "| parent | real knee | shuffle knee mean(sd) | real pct | real meanD | shuffle meanD |",
        "|---|---|---|---|---|---|",
    ]
    for pid, r in rows:
        lines.append(
            f"| {pid} | {r['real']['knee_prominence']:.3f} | "
            f"{r['shuffle_mean']['knee_prominence']:.3f}"
            f"({r['shuffle_sd']['knee_prominence']:.3f}) | "
            f"{r['real_percentile_within_shuffles']['knee_prominence']:.2f} | "
            f"{r['real']['mean_D']:.3f} | {r['shuffle_mean']['mean_D']:.3f} |"
        )
    lines.append("")
    for pid, _ in rows:
        lines.append(f"![{pid} shuffle control](shuffle_{pid}.png)")
    lines += [
        "\n## What this control CAN show",
        "- Whether a real parent's predicted-disruption landscape (score distribution, "
        "frontier shape, knee prominence) is unusual relative to sequences with the same "
        "dinucleotide composition. If the real parent looks like its shuffles, much of "
        "the score reflects generic foldability rather than anything specific.",
        "## What it CANNOT show",
        "- Shuffled sequences have no binding outcomes, so this says nothing about "
        "function. It is a property of the score, not evidence the method works.",
        "- It uses a candidate SAMPLE for tractability; absolute frontier sizes are "
        "sample-dependent (real and shuffles use the identical sample, so the comparison "
        "is fair).",
    ]
    Path(docs_dir).mkdir(exist_ok=True)
    (Path(docs_dir) / "SHUFFLE_CONTROL.md").write_text("\n".join(lines) + "\n")
    return rows


def main():
    import csv
    from .config import load_config

    root = Path(__file__).resolve().parents[2]
    cfg = load_config(root / "config.yaml")
    prows = {r["parent_id"]: r for r in csv.DictReader(open(root / "data/parents.csv"))}
    parents = [
        (pid, prows[pid]["name"], prows[pid]["sequence"].strip().upper())
        for pid in ("CAP", "BP60")
    ]
    run_and_save(
        cfg,
        parents,
        root / "results" / "shuffle",
        root / "docs",
        n_shuffles=200,
        candidate_sample=80,
    )
    print("wrote docs/SHUFFLE_CONTROL.md and results/shuffle/*")


if __name__ == "__main__":
    main()
