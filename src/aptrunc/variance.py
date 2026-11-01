"""Phase D2: variance decomposition of the disruption score (label-free).

Where does the variation in the ensemble disruption score D come from? For a parent we
score every terminal candidate at several folding temperatures, giving a complete
candidate x temperature table of D values, and split its total sum of squares exactly into
three parts (a balanced two-way ANOVA with one observation per cell):

    SS_total = SS_candidate + SS_temperature + SS_interaction

  * SS_candidate   -- real differences BETWEEN candidates (the signal the ranking uses);
  * SS_temperature -- the main effect of the folding temperature (a nuisance: it shifts
                      every candidate's D together);
  * SS_interaction -- candidate x temperature, i.e. how much the candidate ORDERING itself
                      changes with temperature (this is what erodes the consensus overlap
                      in docs/CONSENSUS.md).

Reuses the C3 scoring path; reads NO outcome label / affinity value.
"""

from __future__ import annotations

import numpy as np

from . import consensus
from .config import load_config


def score_matrix(cfg, seq, kind, temps=consensus.CONSENSUS_TEMPERATURES):
    """Candidate x temperature matrix of ensemble disruption D (rows align by candidate)."""
    cols = []
    for t in temps:
        cand, _ens = consensus._score_at(cfg, seq, kind, t)
        cols.append(cand["D_ensemble"].to_numpy(float))
    return np.column_stack(cols)  # (n_candidates, n_temps)


def two_way_decomposition(M) -> dict:
    """Exact balanced two-way SS decomposition of matrix M (rows x cols, one obs/cell).
    Returns SS and fractions for candidate (rows), condition (cols), interaction."""
    M = np.asarray(M, dtype=float)
    r, c = M.shape
    grand = M.mean()
    row_mean = M.mean(axis=1)          # per candidate (over conditions)
    col_mean = M.mean(axis=0)          # per condition (over candidates)
    alpha = row_mean - grand           # candidate effects
    beta = col_mean - grand            # condition effects
    resid = M - grand - alpha[:, None] - beta[None, :]  # interaction/residual
    ss_total = float(((M - grand) ** 2).sum())
    ss_cand = float(c * (alpha ** 2).sum())
    ss_cond = float(r * (beta ** 2).sum())
    ss_inter = float((resid ** 2).sum())
    denom = ss_total if ss_total > 0 else 1.0
    return {
        "n_candidates": int(r),
        "n_conditions": int(c),
        "ss_total": ss_total,
        "ss_candidate": ss_cand,
        "ss_temperature": ss_cond,
        "ss_interaction": ss_inter,
        "frac_candidate": round(ss_cand / denom, 4),
        "frac_temperature": round(ss_cond / denom, 4),
        "frac_interaction": round(ss_inter / denom, 4),
        "reconstruction_error": round(
            abs(ss_total - (ss_cand + ss_cond + ss_inter)), 10),
    }


def analyze_sequence(seq, kind, cfg, temps=consensus.CONSENSUS_TEMPERATURES) -> dict:
    cfg.folding.kind_default = kind
    M = score_matrix(cfg, seq, kind, temps)
    out = two_way_decomposition(M)
    out["temperatures_C"] = list(temps)
    out["kind"] = kind
    return out


def generate_report(cfg_path="config.yaml", data_dir="data",
                    out_doc="docs/VARIANCE_DECOMPOSITION.md",
                    parents=("CAP", "BP60", "KAN")) -> str:
    """Variance decomposition for each benchmark parent; write the doc."""
    from pathlib import Path

    from .pair_information import load_parent_seq

    rows = []
    for pid in parents:
        cfg = load_config(cfg_path)
        seq, name, kind = load_parent_seq(pid, data_dir)
        r = analyze_sequence(seq, kind, cfg)
        r["parent_id"] = pid
        rows.append(r)

    temps = rows[0]["temperatures_C"]
    L = [
        "# Variance decomposition of the disruption score (label-free)\n",
        "> Label-free diagnostic. This does not show that any scoring method predicts "
        "function.\n",
        "Each terminal candidate is scored at "
        f"{', '.join(f'{t:g}' for t in temps)} C, giving a candidate x temperature table "
        "of ensemble disruption D. Its total sum of squares splits exactly into candidate, "
        "temperature, and interaction parts (balanced two-way ANOVA, one observation per "
        "cell). No parameter was tuned.\n",
        "| parent | kind | #cand x #temp | candidate % | temperature % | interaction % | "
        "reconstruction error |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        L.append(
            f"| {r['parent_id']} | {r['kind']} | {r['n_candidates']}x{r['n_conditions']} | "
            f"{100 * r['frac_candidate']:.1f}% | {100 * r['frac_temperature']:.1f}% | "
            f"{100 * r['frac_interaction']:.1f}% | {r['reconstruction_error']:.1e} |"
        )
    L += [
        "\n## Reading\n",
        "- **candidate %** is the share of D's variation that comes from real differences "
        "between truncations -- the signal the ranking relies on. A high value means the "
        "score separates candidates far more than temperature perturbs it.",
        "- **temperature %** is a main effect: it shifts every candidate's D together and "
        "does not by itself reorder the ranking.",
        "- **interaction %** is the share where the candidate ORDERING changes with "
        "temperature; it is the quantity that erodes the consensus top-5 overlap in "
        "docs/CONSENSUS.md. Small interaction = a temperature-robust ranking.",
        "- The reconstruction error (~0) confirms the split is exact. This describes the "
        "predicted scores only and says nothing about binding.\n",
        "Regenerate with `aptrunc variance --all`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.variance` writes docs/VARIANCE_DECOMPOSITION.md."""
    path = generate_report()
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
