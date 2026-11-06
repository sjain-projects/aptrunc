"""Phase D6 (EXPLORATORY): a Wasserstein "stretch" companion to the disruption score.

> EXPLORATORY. NOT part of the PREREG method. Label-free; no outcome label is read.

The primary score D uses total variation distance (TVD), which treats ANY change in a
position's pairing distribution equally. The 1-Wasserstein (earth-mover) distance instead
charges for HOW FAR pairing mass moves along the sequence -- a "stretch" sensitivity.

Construction (per retained parent position i): lay the pairing distribution on the genomic
line of parent indices. Parent mass = P[i, j] at each partner j (retained OR deleted, whose
index we know) plus the unpaired probability placed at i itself (a "no movement" sentinel).
Candidate mass = its pairing probabilities mapped back to parent indices, plus its unpaired
mass at i; a deleted partner contributes 0, so its mass must MOVE (cost = genomic distance).
On a line the 1-Wasserstein is the L1 distance of the CDFs; we average over retained
positions and normalize by (n-1) so D_wass in [0, 1]. Offered as a distinct lens, compared
to the TVD ranking; it makes no claim about binding.
"""

from __future__ import annotations

import numpy as np

from . import score
from .generate import generate_terminal, retained_indices


def _mass_vectors(parent_fold, cand_fold, ridx, n):
    """Per-retained-position (parent_mass, cand_mass) as (m, n) arrays on parent indices."""
    ridx = np.asarray(ridx)
    m = len(ridx)
    Pp = parent_fold.bpp
    up = np.clip(1.0 - Pp.sum(axis=1), 0.0, None)
    Pc = cand_fold.bpp
    uc = np.clip(1.0 - Pc.sum(axis=1), 0.0, None)

    par = np.zeros((m, n))
    can = np.zeros((m, n))
    for k, i in enumerate(ridx):
        par[k, :] = Pp[i, :]            # pairing mass to every parent index (incl. deleted)
        par[k, i] += up[i]             # unpaired -> self (no movement)
        can[k, ridx] = Pc[k, :]        # candidate pairing mass, mapped to parent indices
        can[k, i] += uc[k]             # candidate unpaired -> self
    return par, can


def position_w1(par, can):
    """1-Wasserstein per row on the integer line = sum_x |CDF_par - CDF_can|."""
    return np.abs(np.cumsum(par, axis=1) - np.cumsum(can, axis=1)).sum(axis=1)


def d_wasserstein(parent_fold, cand_fold, retained_idx, n=None) -> float:
    """Mean per-position 1-Wasserstein, normalized by (n-1) so it lies in [0, 1]."""
    n = n or parent_fold.n
    ridx = np.asarray(retained_idx)
    par, can = _mass_vectors(parent_fold, cand_fold, ridx, n)
    w1 = position_w1(par, can)
    denom = max(1, n - 1)
    return float(w1.mean() / denom)


def scores_all(cfg, seq, kind):
    """Fold the parent and every terminal candidate ONCE; return a DataFrame with both
    D_ensemble (TVD) and D_wasserstein for each candidate."""
    from .fold import fold

    cfg.folding.kind_default = kind
    temp, salt = cfg.folding.temperature_C, cfg.folding.salt_molar
    n = len(seq)
    cand = generate_terminal(n, cfg.candidates.min_length).copy()
    pf = fold(seq, kind, temp, salt)
    d_ens = np.empty(len(cand))
    d_w = np.empty(len(cand))
    starts = cand["start"].to_numpy()
    ends = cand["end"].to_numpy()
    for r in range(len(cand)):
        ridx = retained_indices(int(starts[r]), int(ends[r]))
        sub = "".join(seq[j] for j in ridx)
        cf = fold(sub, kind, temp, salt)
        d_ens[r] = score.score_ensemble(pf, cf, ridx)[1]
        d_w[r] = d_wasserstein(pf, cf, ridx, n)
    cand["D_ensemble"] = d_ens
    cand["D_wasserstein"] = d_w
    return cand


def compare(cfg, seq, kind, diag=None) -> dict:
    """Headline disagreement between the TVD and Wasserstein rankings over all candidates."""
    from .diagnostics import load_diagnostics
    from .disagree import headline_disagreement

    diag = diag or load_diagnostics()
    cand = scores_all(cfg, seq, kind)
    head = headline_disagreement(
        cand["D_ensemble"].to_numpy(), cand["D_wasserstein"].to_numpy(),
        seed=diag.seed, threshold=diag.pair_sample_threshold,
        sample_size=diag.pair_sample_size)
    return {"n_candidates": int(len(cand)),
            "headline_tvd_vs_wasserstein": head["score"],
            "D_wasserstein_min": round(float(cand["D_wasserstein"].min()), 6),
            "D_wasserstein_max": round(float(cand["D_wasserstein"].max()), 6)}


def generate_report(cfg_path="config.yaml", data_dir="data",
                    out_doc="docs/WASSERSTEIN.md", parents=("CAP", "BP60")) -> str:
    """Compare the Wasserstein lens to TVD over all candidates for a couple of parents."""
    from pathlib import Path

    from .config import load_config
    from .pair_information import load_parent_seq

    rows = []
    for pid in parents:
        cfg = load_config(cfg_path)
        seq, name, kind = load_parent_seq(pid, data_dir)
        c = compare(cfg, seq, kind)
        c["parent_id"] = pid
        c["kind"] = kind
        rows.append(c)

    L = [
        "# Wasserstein 'stretch' lens vs the TVD disruption score (label-free)\n",
        "> Label-free diagnostic. This does not show that any scoring method predicts "
        "function.\n",
        "> EXPLORATORY. NOT part of the PREREG method.\n",
        "The primary score D uses total variation distance (TVD): any change to a "
        "position's pairing distribution counts the same. The 1-Wasserstein (earth-mover) "
        "distance instead charges for HOW FAR pairing mass moves along the sequence. "
        "Mass is laid on the genomic line (unpaired at the position itself; a deleted "
        "partner's mass must move, at a cost equal to the genomic distance), and the "
        "per-position 1-Wasserstein is averaged and normalized by (n-1) to lie in [0, 1]. "
        "`headline` is the fraction of candidate pairs the TVD and Wasserstein scores order "
        "differently (0 = identical ranking).\n",
        "| parent | kind | #cand | headline (TVD vs Wasserstein) | D_wass range |",
        "|---|---|---|---|---|",
    ]
    for r in rows:
        L.append(f"| {r['parent_id']} | {r['kind']} | {r['n_candidates']} | "
                 f"{r['headline_tvd_vs_wasserstein']:.3f} | "
                 f"{r['D_wasserstein_min']:.3f}-{r['D_wasserstein_max']:.3f} |")
    L += [
        "\n## Reading\n",
        "- A non-zero headline means the Wasserstein 'stretch' lens ranks truncations "
        "differently from TVD: it penalizes rearrangements that move pairing partners FAR "
        "more than local ones, which TVD cannot see. It is therefore a genuinely distinct "
        "exploratory lens, not a re-scaling of D.",
        "- Like the retention estimator (docs/MATH.md Section 9), this is offered for "
        "context only; it uses no labels and says nothing about binding.\n",
        "Regenerate with `aptrunc wasserstein`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.wasserstein` writes docs/WASSERSTEIN.md."""
    path = generate_report()
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
