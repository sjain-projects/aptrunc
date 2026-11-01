"""Phase D3 (EXPLORATORY): an affinity-fold-change predictor on SYNTHETIC labels.

> EXPLORATORY. NOT part of the PREREG method. No real Kd / affinity value is read. The
> labels here are SYNTHETIC, generated from a known function of the label-free fold
> features plus noise, so we can show the FITTING MACHINERY recovers a known relationship.
> This is not evidence that the features predict real affinity.

The features are label-free (folding only): length reduction, ensemble and MFE predicted
shape change, and their gap, for each terminal candidate (reused from the pipeline). A
future real-label evaluation would be pre-registered first; the draft protocol is written
to ``PREREG_ADDENDUM_DRAFT.md`` by :func:`write_addendum_draft`. Direction (CONTEXT): lower
predicted shape change = predicted better; the synthetic truth below encodes "more shape
change / more removed = worse affinity (higher log fold-change)".
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import pipeline
from .config import load_config

FEATURES = ["length_reduction", "D_ensemble", "D_mfe", "ens_mfe_gap"]
# synthetic ground-truth standardized coefficients (the relationship to recover)
SYNTH_BETA = np.array([0.5, 1.0, 0.0, 0.0])
SYNTH_INTERCEPT = 0.0
DISCLAIMER = ("Synthetic-data results show the method works under stated assumptions. They "
              "are not evidence about real aptamers.")


def feature_table(cfg, seq, kind) -> pd.DataFrame:
    """Label-free fold features for every terminal candidate (no affinity read)."""
    cfg.folding.kind_default = kind
    _pf, cand = pipeline.score_all_candidates(cfg, seq)
    df = cand[["start", "end", "length", "length_reduction",
               "D_ensemble", "D_mfe"]].copy()
    df["ens_mfe_gap"] = (df["D_ensemble"] - df["D_mfe"]).abs()
    return df.reset_index(drop=True)


def _standardize(X, mean=None, std=None):
    mean = X.mean(axis=0) if mean is None else mean
    std = X.std(axis=0) if std is None else std
    std = np.where(std == 0, 1.0, std)
    return (X - mean) / std, mean, std


def make_synthetic_labels(X, beta=SYNTH_BETA, intercept=SYNTH_INTERCEPT, noise=1.0,
                          seed=20261031):
    """Synthetic log affinity-fold-change = standardized-X @ beta + intercept + noise.
    SYNTHETIC only; no real Kd."""
    Xs, _, _ = _standardize(np.asarray(X, float))
    rng = np.random.default_rng(seed)
    return Xs @ np.asarray(beta, float) + intercept + noise * rng.standard_normal(len(X))


def _ols(X, y):
    """Least squares with intercept. Returns (intercept, coef)."""
    A = np.column_stack([np.ones(len(X)), X])
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(sol[0]), sol[1:]


def fit_evaluate(X, y, seed=20261031, test_frac=0.3) -> dict:
    """Fit OLS on standardized features (train split) and evaluate on the test split.
    Returns R2 (train/test), test Spearman, and how well the standardized coefficients
    recover the synthetic truth direction."""
    from scipy import stats

    X = np.asarray(X, float)
    y = np.asarray(y, float)
    n = len(X)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_test = max(1, int(round(test_frac * n)))
    te, tr = perm[:n_test], perm[n_test:]

    Xtr_s, mean, std = _standardize(X[tr])
    Xte_s, _, _ = _standardize(X[te], mean, std)
    intercept, coef = _ols(Xtr_s, y[tr])

    def _r2(Xs, yy):
        pred = intercept + Xs @ coef
        ss_res = float(((yy - pred) ** 2).sum())
        ss_tot = float(((yy - yy.mean()) ** 2).sum())
        return 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan"), pred

    r2_tr, _ = _r2(Xtr_s, y[tr])
    r2_te, pred_te = _r2(Xte_s, y[te])
    sp = float(stats.spearmanr(pred_te, y[te]).statistic) if n_test > 2 else float("nan")
    recov = float(np.corrcoef(coef, SYNTH_BETA)[0, 1]) if np.std(coef) > 0 else 0.0
    return {
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "r2_train": round(r2_tr, 4),
        "r2_test": round(r2_te, 4),
        "spearman_test": round(sp, 4),
        "coef_recovery_corr": round(recov, 4),
        "fitted_coef": [round(float(c), 4) for c in coef],
    }


def demo(cfg, seq, kind, noises=(0.25, 1.0, 4.0), seed=20261031) -> dict:
    """Recovery of the synthetic relationship as noise grows (same features each time)."""
    df = feature_table(cfg, seq, kind)
    X = df[FEATURES].to_numpy(float)
    out = {"n_candidates": int(len(df)), "features": FEATURES,
           "synthetic_beta": [float(b) for b in SYNTH_BETA], "by_noise": {}}
    for nz in noises:
        y = make_synthetic_labels(X, noise=nz, seed=seed)
        out["by_noise"][f"{nz:g}"] = fit_evaluate(X, y, seed=seed)
    return out


def write_addendum_draft(out_path="PREREG_ADDENDUM_DRAFT.md") -> str:
    """Write the DRAFT pre-registration addendum for a future real-label evaluation."""
    from pathlib import Path

    L = [
        "# PREREG ADDENDUM — DRAFT (affinity-fold-change predictor)\n",
        "> **DRAFT. NOT FROZEN. NOT part of the current pre-registration.** It proposes how "
        "an affinity-fold-change predictor WOULD be pre-registered and evaluated against "
        "real labels in the future. The current code (`src/aptrunc/affinity_fold.py`) only "
        "demonstrates the fitting machinery on SYNTHETIC labels and reads no real Kd.\n",
        f"> {DISCLAIMER}\n",
        "## Motivation",
        "The project ranks truncations by predicted shape change. A natural question is "
        "whether a simple model over label-free fold features can predict the affinity "
        "FOLD-CHANGE Kd(truncation)/Kd(parent). Fitting such a model on real labels must be "
        "pre-registered so it cannot leak into selection or be tuned on outcomes.\n",
        "## Proposed protocol (to be frozen BEFORE touching any real label)",
        "1. **Features (label-free, fixed):** length reduction, ensemble predicted shape "
        "change, MFE predicted shape change, and the ensemble-MFE gap, computed by "
        "`affinity_fold.feature_table`. No feature may use an affinity value.",
        "2. **Target:** log10 Kd(truncation)/Kd(parent), measured under one fixed buffer "
        "per parent (see docs/WETLAB_PROTOCOL.md). Censored values follow the PREREG rule.",
        "3. **Model:** ordinary least squares on standardized features (and, as a "
        "pre-registered secondary, the monotone-constrained model of docs/ML_DESIGN.md).",
        "4. **Split:** leave-one-PARENT-out cross-validation, so no parent appears in both "
        "train and test. Report per-parent held-out R2 and Spearman.",
        "5. **Primary metric + success criterion:** held-out Spearman between predicted and "
        "observed log fold-change, with a pre-registered threshold and a bootstrap CI; the "
        "null is permuted labels.",
        "6. **Guardrails:** real labels are read ONLY at this evaluation step; they never "
        "feed candidate selection, ranking, the knee, or any threshold. Predictions are "
        "frozen (as in `predictions.json`) before the evaluation is run.\n",
        "## Current status",
        "Only the synthetic-label recovery demo is implemented (docs/AFFINITY_FOLD.md): it "
        "confirms the estimator recovers a KNOWN synthetic relationship at low noise and "
        "degrades at high noise. No real aptamer label has been used.\n",
    ]
    Path(out_path).write_text("\n".join(L) + "\n")
    return str(out_path)


def generate_report(cfg_path="config.yaml", data_dir="data",
                    out_doc="docs/AFFINITY_FOLD.md", parents=("CAP", "BP60")) -> str:
    """Synthetic-recovery demo for a couple of parents; write the doc + addendum draft."""
    from pathlib import Path

    from .pair_information import load_parent_seq

    rows = []
    for pid in parents:
        cfg = load_config(cfg_path)
        seq, name, kind = load_parent_seq(pid, data_dir)
        d = demo(cfg, seq, kind)
        d["parent_id"] = pid
        rows.append(d)

    noises = list(rows[0]["by_noise"].keys())
    L = [
        "# Exploratory affinity-fold-change predictor (SYNTHETIC labels)\n",
        f"> {DISCLAIMER}\n",
        "> EXPLORATORY. NOT part of the PREREG method. The labels are SYNTHETIC "
        "(a known linear function of the label-free fold features plus Gaussian noise); no "
        "real Kd is read. This shows the fitting machinery recovers a known relationship, "
        "not that the features predict real affinity.\n",
        "## Setup",
        f"Features (label-free): {', '.join(FEATURES)}. Synthetic truth (standardized "
        f"coefficients): {dict(zip(FEATURES, SYNTH_BETA.tolist()))}. We generate synthetic "
        "log fold-change = standardized-X @ beta + noise, fit OLS on a 70% train split, and "
        "evaluate on the 30% held-out split. A future REAL-label evaluation is deferred to "
        "the draft `PREREG_ADDENDUM_DRAFT.md`.\n",
        "## Synthetic recovery (held-out) as noise grows\n",
    ]
    for r in rows:
        L.append(f"### {r['parent_id']} (n_candidates = {r['n_candidates']})\n")
        L.append("| noise (SD) | test R2 | test Spearman | coef recovery corr |")
        L.append("|---|---|---|---|")
        for nz in noises:
            e = r["by_noise"][nz]
            L.append(f"| {nz} | {e['r2_test']:.3f} | {e['spearman_test']:.3f} | "
                     f"{e['coef_recovery_corr']:.3f} |")
        L.append("")
    L += [
        "## Reading\n",
        "- At low noise the held-out R2 and Spearman are high and the fitted coefficients "
        "recover the synthetic truth direction (coef recovery corr near 1); at high noise "
        "both collapse. That is the expected behaviour of a correct estimator and says "
        "nothing about real aptamers.",
        "- The features are label-free, so this predictor could in principle be evaluated "
        "against real fold-changes LATER, but only under the pre-registered protocol in "
        "`PREREG_ADDENDUM_DRAFT.md`, never feeding selection or tuning.\n",
        "Regenerate with `aptrunc affinity-fold --all`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    write_addendum_draft()
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.affinity_fold` writes docs/AFFINITY_FOLD.md + the addendum draft."""
    path = generate_report()
    print(f"wrote {path} and PREREG_ADDENDUM_DRAFT.md")


if __name__ == "__main__":
    main()
