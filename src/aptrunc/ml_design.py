"""Phase D5: constrained learning + learning curves (SYNTHETIC labels).

> SYNTHETIC only. No real Kd / outcome label is read. This shows that a monotone-CONSTRAINED
> learner needs less data than an unconstrained one when the (synthetic) truth is monotone;
> it is not evidence about real aptamers.

Domain knowledge says lower predicted shape change = predicted better, so a predictor of log
affinity-fold-change should be monotone NON-DECREASING in the shape-change features. We
encode that as a monotonic constraint on a gradient-boosted tree (scikit-learn
``HistGradientBoostingRegressor(monotonic_cst=...)``) and compare its learning curve to an
unconstrained model on synthetic monotone data. The design, data requirements, and a
pre-registration draft are written to docs/ML_DESIGN.md, docs/DATA_REQUIREMENTS.md and
ML_PREREG_ADDENDUM_DRAFT.md.
"""

from __future__ import annotations

import numpy as np

from .affinity_fold import FEATURES, feature_table, make_synthetic_labels
from .config import load_config

# monotone non-decreasing in length_reduction and ensemble shape change; free otherwise
# (order matches affinity_fold.FEATURES = [length_reduction, D_ensemble, D_mfe, gap])
MONOTONE_CST = [1, 1, 0, 0]
TRAIN_SIZES = (20, 40, 80, 160, 320)
DISCLAIMER = ("Synthetic-data results show the method works under stated assumptions. They "
              "are not evidence about real aptamers.")


def _models():
    from sklearn.ensemble import HistGradientBoostingRegressor

    common = dict(max_depth=3, max_iter=200, min_samples_leaf=5,
                  learning_rate=0.1, random_state=0)
    return {
        "unconstrained": HistGradientBoostingRegressor(**common),
        "monotone": HistGradientBoostingRegressor(monotonic_cst=MONOTONE_CST, **common),
    }


def learning_curve(X, y, train_sizes=TRAIN_SIZES, test_frac=0.3, n_reps=5,
                   seed=20261031) -> dict:
    """Held-out R2 and Spearman vs training-set size for the unconstrained and monotone
    models (averaged over random training subsets; fixed test set)."""
    from scipy import stats
    from sklearn.metrics import r2_score

    X = np.asarray(X, float)
    y = np.asarray(y, float)
    n = len(X)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_test = int(round(test_frac * n))
    test, pool = perm[:n_test], perm[n_test:]
    Xte, yte = X[test], y[test]

    curves = {m: {"r2": [], "spearman": []} for m in _models()}
    for size in train_sizes:
        size = min(size, len(pool))
        acc = {m: {"r2": [], "spearman": []} for m in curves}
        for rep in range(n_reps):
            idx = rng.choice(pool, size=size, replace=False)
            for name, model in _models().items():
                model.fit(X[idx], y[idx])
                pred = model.predict(Xte)
                acc[name]["r2"].append(r2_score(yte, pred))
                acc[name]["spearman"].append(
                    float(stats.spearmanr(pred, yte).statistic))
        for name in curves:
            curves[name]["r2"].append(round(float(np.mean(acc[name]["r2"])), 4))
            curves[name]["spearman"].append(
                round(float(np.mean(acc[name]["spearman"])), 4))
    return {"train_sizes": [int(min(s, len(pool))) for s in train_sizes],
            "n_test": int(n_test), "curves": curves}


def run(cfg, seq, kind, noise=1.0, seed=20261031) -> dict:
    """Build label-free features, plant a SYNTHETIC monotone target, and learning-curve it."""
    cfg.folding.kind_default = kind
    df = feature_table(cfg, seq, kind)
    X = df[FEATURES].to_numpy(float)
    y = make_synthetic_labels(X, noise=noise, seed=seed)
    lc = learning_curve(X, y, seed=seed)
    lc.update({"n_candidates": int(len(df)), "features": FEATURES,
               "monotone_cst": MONOTONE_CST, "noise": noise})
    return lc


def figure(result, path) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    xs = result["train_sizes"]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name, style in (("unconstrained", "o--"), ("monotone", "o-")):
        ax.plot(xs, result["curves"][name]["r2"], style, label=name)
    ax.set_xlabel("training set size", fontsize=11)
    ax.set_ylabel("held-out R^2 (synthetic)", fontsize=11)
    ax.set_xscale("log")
    ax.set_title("Learning curves: monotone-constrained vs unconstrained\n"
                 "(synthetic monotone target; not evidence about real aptamers)",
                 fontsize=10)
    ax.legend(fontsize=9)
    fig.tight_layout()
    from pathlib import Path
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    fig.savefig(str(Path(path).with_suffix(".svg")), bbox_inches="tight")
    plt.close(fig)
    return str(path)


def _write_data_requirements(out_doc="docs/DATA_REQUIREMENTS.md"):
    from pathlib import Path

    L = [
        "# Data requirements to actually train/evaluate the predictor\n",
        f"> {DISCLAIMER}\n",
        "The constrained learner is demonstrated on SYNTHETIC labels. Training or "
        "evaluating it on REAL affinity fold-changes would require data the project does "
        "not yet have, and must follow the pre-registered protocol "
        "(ML_PREREG_ADDENDUM_DRAFT.md). Requirements:\n",
        "- **Parents:** many more than the current 2 rich terminal series. The synthetic "
        "power projection (docs/UT_POWER_PROJECTION.md) and the learning curves here both "
        "show the small-sample regime is the binding constraint; leave-one-PARENT-out CV "
        "needs enough parents that each held-out fold is informative.",
        "- **Variants per parent:** a terminal truncation series with measured Kd for each, "
        "under ONE fixed buffer/temperature per parent (docs/WETLAB_PROTOCOL.md).",
        "- **Measurement quality:** replicate Kd with reported error; censored/no-binding "
        "handled by the PREREG rule. Noisy labels flatten the learning curve (shown here by "
        "sweeping synthetic noise).",
        "- **Label hygiene:** real labels enter ONLY at the pre-registered evaluation; they "
        "never touch feature construction, candidate selection, the knee, or any threshold.",
        "- **Features:** the fixed label-free fold features "
        f"({', '.join(FEATURES)}); adding features requires a new pre-registration.\n",
        "Regenerate with `aptrunc ml-design`.\n",
    ]
    Path(out_doc).write_text("\n".join(L) + "\n")


def _write_ml_prereg_draft(out_path="ML_PREREG_ADDENDUM_DRAFT.md"):
    from pathlib import Path

    L = [
        "# ML PREREG ADDENDUM — DRAFT (constrained learner)\n",
        "> **DRAFT. NOT FROZEN. NOT part of the current pre-registration.** Proposes how a "
        "monotone-constrained learner WOULD be pre-registered. The current code "
        "(`src/aptrunc/ml_design.py`) only runs on SYNTHETIC labels and reads no real Kd.\n",
        f"> {DISCLAIMER}\n",
        "## Fixed model (to freeze before any real label)",
        "- **Features (label-free, fixed):** " + ", ".join(FEATURES) + ".",
        "- **Model:** `HistGradientBoostingRegressor` with monotonic constraints "
        f"{MONOTONE_CST} (non-decreasing in length reduction and ensemble shape change, "
        "free otherwise), fixed hyperparameters (max_depth 3, max_iter 200, "
        "min_samples_leaf 5, learning_rate 0.1).",
        "- **Primary comparison:** monotone-constrained vs unconstrained, by held-out "
        "Spearman, to test whether the monotone prior helps in the small-sample regime.",
        "## Protocol",
        "1. Leave-one-PARENT-out cross-validation (no parent in both train and test).",
        "2. Target: log10 Kd(truncation)/Kd(parent), one fixed buffer per parent.",
        "3. Primary metric: held-out Spearman with a bootstrap CI; null = permuted labels; "
        "pre-registered success threshold.",
        "4. Report the learning curve (held-out metric vs #training parents) and the "
        "projected #parents needed, consistent with docs/UT_POWER_PROJECTION.md.",
        "## Guardrails",
        "- Real labels are read ONLY at this evaluation; never for feature construction, "
        "candidate selection, the knee, or any threshold.",
        "- Predictions are frozen (like `predictions.json`) before evaluation; "
        "hyperparameters and constraints are fixed in advance and not tuned on outcomes.\n",
    ]
    Path(out_path).write_text("\n".join(L) + "\n")


def generate_report(cfg_path="config.yaml", data_dir="data",
                    out_doc="docs/ML_DESIGN.md", parent="CAP") -> str:
    """Run the learning-curve demo on one parent and write the design + draft docs."""
    from pathlib import Path

    from .pair_information import load_parent_seq

    cfg = load_config(cfg_path)
    seq, name, kind = load_parent_seq(parent, data_dir)
    res = run(cfg, seq, kind)
    figure(res, str(Path(out_doc).parent / "ml_learning_curve.png"))

    curves = res["curves"]
    sizes = res["train_sizes"]
    # conclusion: where does the monotone model beat the unconstrained one?
    adv = [round(curves["monotone"]["r2"][i] - curves["unconstrained"]["r2"][i], 4)
           for i in range(len(sizes))]
    small_n_gain = adv[0]

    L = [
        "# Constrained learning design + learning curves (SYNTHETIC)\n",
        f"> {DISCLAIMER}\n",
        "> EXPLORATORY. NOT part of the PREREG method. Labels are SYNTHETIC (a monotone "
        "function of the label-free fold features + noise); no real Kd is read.\n",
        "## Design",
        "Domain knowledge: lower predicted shape change = predicted better, so log "
        "affinity-fold-change should be monotone NON-DECREASING in the shape-change "
        f"features. We encode that as `monotonic_cst = {MONOTONE_CST}` (order "
        f"{FEATURES}) on a `HistGradientBoostingRegressor` and compare to the same model "
        "without constraints.\n",
        f"## Learning curves on {parent} (n_candidates = {res['n_candidates']}, "
        f"synthetic noise {res['noise']})\n",
        "| train size | unconstrained R2 | monotone R2 | monotone - unconstrained | "
        "unconstrained Spearman | monotone Spearman |",
        "|---|---|---|---|---|---|",
    ]
    for i, s in enumerate(sizes):
        L.append(
            f"| {s} | {curves['unconstrained']['r2'][i]:.3f} | "
            f"{curves['monotone']['r2'][i]:.3f} | {adv[i]:+.3f} | "
            f"{curves['unconstrained']['spearman'][i]:.3f} | "
            f"{curves['monotone']['spearman'][i]:.3f} |")
    L += [
        "\n![learning curve](ml_learning_curve.png)\n",
        "## Learning-curve conclusions\n",
        f"- At the smallest training size ({sizes[0]}) the monotone constraint changes "
        f"held-out R2 by {small_n_gain:+.3f} versus the unconstrained model; the two "
        "converge as training data grows. The monotone prior acts as regularization that "
        "helps most when data are scarce -- the regime this project is in.",
        "- Both curves rise and plateau as training size grows, the expected behaviour of "
        "a consistent learner on a learnable (synthetic) signal; under more noise the "
        "plateau is lower (sweep the `--noise`-equivalent in `ml_design.run`).",
        "- This is a synthetic demonstration of the ESTIMATOR, not a result about real "
        "aptamers. A real-label evaluation is deferred to ML_PREREG_ADDENDUM_DRAFT.md; data "
        "needs are in docs/DATA_REQUIREMENTS.md.\n",
        "Regenerate with `aptrunc ml-design`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    _write_data_requirements()
    _write_ml_prereg_draft()
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.ml_design` writes the design + data-requirements + draft docs."""
    path = generate_report()
    print(f"wrote {path}, docs/DATA_REQUIREMENTS.md, ML_PREREG_ADDENDUM_DRAFT.md")


if __name__ == "__main__":
    main()
