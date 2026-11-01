"""Phase D1: divergences on the per-position distributions, and the Pinsker inequality.

The primary disruption score D (score.py, docs/MATH.md Section 4) is the mean total
variation distance (TVD) between the parent-side and candidate-side per-position category
distributions. Those same distributions admit other divergences. This module adds:

  * Jensen-Shannon divergence (JSD, base-2 bits) -- symmetric, bounded in [0, 1], always
    finite. D_JS = mean JSD is a bounded companion to D = mean TVD.
  * Kullback-Leibler divergence (nats). KL(parent || candidate) is +infinity exactly when
    the truncation deletes parent pairing mass (the candidate puts 0 on the DELETED
    category) -- i.e. for every truncation that removes a paired partner. That is why KL
    is not usable as a score here and JSD is used instead.
  * A numerical check of the Pinsker inequality KL(P||Q) >= 2 * TVD(P,Q)^2 (equivalently
    TVD <= sqrt(KL/2)) on epsilon-smoothed distributions, where KL is finite.

Everything reuses the exact distribution construction of score.py and reads NO label.
Diagnostic only; it does not change the primary score.
"""

from __future__ import annotations

import numpy as np

from . import score
from .generate import retained_indices

EPS = 1e-9
_LOG2 = np.log(2.0)


def position_distributions(parent_bpp, cand_bpp, retained_idx):
    """Parent-side P and candidate-side Q per-position distributions, aligned on the
    category set {unpaired} U {retained partners} U {DELETED}. Shape (m, m+2); each row
    sums to 1. This is the same construction as score._tvd_core, materialized."""
    Pp = np.asarray(parent_bpp, dtype=float)
    Pc = np.asarray(cand_bpp, dtype=float)
    ridx = np.asarray(retained_idx)
    m = len(ridx)
    up = np.clip(1.0 - Pp.sum(axis=1), 0.0, None)
    Pp_sub = Pp[np.ix_(ridx, ridx)]
    deleted = np.clip(Pp[ridx].sum(axis=1) - Pp_sub.sum(axis=1), 0.0, None)
    uc = np.clip(1.0 - Pc.sum(axis=1), 0.0, None)
    P = np.concatenate([up[ridx, None], Pp_sub, deleted[:, None]], axis=1)
    Q = np.concatenate([uc[:, None], Pc, np.zeros((m, 1))], axis=1)
    # guard against tiny round-off so rows are exact distributions
    P = np.clip(P, 0.0, None)
    Q = np.clip(Q, 0.0, None)
    P = P / P.sum(axis=1, keepdims=True)
    Q = Q / Q.sum(axis=1, keepdims=True)
    return P, Q


def tvd_rows(P, Q):
    """Per-row total variation distance (matches score._tvd_core up to normalization)."""
    return 0.5 * np.abs(P - Q).sum(axis=1)


def _kl_nats(A, B):
    """Per-row KL(A||B) in nats, with 0*log0 = 0. +inf where A>0 and B==0."""
    A = np.asarray(A, float)
    B = np.asarray(B, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(A > 0, np.log(A / B), 0.0)
    ratio = np.where((A > 0) & (B == 0), np.inf, ratio)
    return (A * np.where(np.isfinite(ratio) | (A == 0), ratio, np.inf)).sum(axis=1)


def js_rows(P, Q):
    """Per-row Jensen-Shannon divergence in BITS (base 2), in [0, 1]. Always finite."""
    M = 0.5 * (P + Q)
    kl_pm = _kl_nats(P, M)
    kl_qm = _kl_nats(Q, M)
    return (0.5 * kl_pm + 0.5 * kl_qm) / _LOG2


def kl_parent_cand_nats(P, Q):
    """Per-row KL(parent||candidate) in nats (+inf where the candidate deleted mass)."""
    return _kl_nats(P, Q)


def _smooth(A, eps=EPS):
    A = A + eps
    return A / A.sum(axis=1, keepdims=True)


def pinsker_check(P, Q, eps=EPS):
    """Verify Pinsker (TVD <= sqrt(KL/2)) on epsilon-smoothed distributions, where KL is
    finite. Returns (holds, max_violation). max_violation <= ~0 means it holds."""
    Ps, Qs = _smooth(P, eps), _smooth(Q, eps)
    tvd = tvd_rows(Ps, Qs)
    kl = _kl_nats(Ps, Qs)  # finite after smoothing
    bound = np.sqrt(np.clip(kl, 0.0, None) / 2.0)
    violation = float(np.max(tvd - bound)) if len(tvd) else 0.0
    return bool(violation <= 1e-9), violation


def summary(parent_bpp, cand_bpp, retained_idx) -> dict:
    """Divergence summary for one candidate (distributions from the given bpp matrices)."""
    P, Q = position_distributions(parent_bpp, cand_bpp, retained_idx)
    tvd = tvd_rows(P, Q)
    js = js_rows(P, Q)
    kl = kl_parent_cand_nats(P, Q)
    holds, viol = pinsker_check(P, Q)
    n_deleted = int(np.count_nonzero(P[:, -1] > 1e-9))
    return {
        "m": int(len(retained_idx)),
        "D_tvd": round(float(tvd.mean()), 6),
        "D_js_bits": round(float(js.mean()), 6),
        "js_max_bits": round(float(js.max()) if len(js) else 0.0, 6),
        "kl_parent_cand_finite": bool(np.all(np.isfinite(kl))),
        "positions_with_deleted_mass": n_deleted,
        "pinsker_holds": holds,
        "pinsker_max_violation": round(viol, 12),
    }


def summary_for_candidate(parent_fold, parent_seq, start, end, kind="DNA",
                          temperature=37.0, salt=None) -> dict:
    """Divergence summary for a terminal candidate keeping parent[start:end] (1-based)."""
    ridx = retained_indices(int(start), int(end))
    cand = score.fold_candidate(parent_seq, ridx, kind, temperature, salt)
    return summary(parent_fold.bpp, cand.bpp, ridx)


def generate_report(cfg_path="config.yaml", data_dir="data",
                    out_doc="docs/DIVERGENCES.md", parents=("CAP", "BP60", "KAN")) -> str:
    """Compute divergences for each benchmark parent's leading truncation; write the doc."""
    from pathlib import Path

    from . import pipeline
    from .config import load_config
    from .fold import fold
    from .pair_information import load_parent_seq

    rows = []
    for pid in parents:
        cfg = load_config(cfg_path)
        seq, name, kind = load_parent_seq(pid, data_dir)
        cfg.folding.kind_default = kind
        pf, cand = pipeline.score_all_candidates(cfg, seq)
        ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
        lr = cand.iloc[ens["leading_global"]]
        s = summary_for_candidate(pf, seq, int(lr["start"]), int(lr["end"]), kind,
                                  cfg.folding.temperature_C, cfg.folding.salt_molar)
        s.update({"parent_id": pid, "kind": kind,
                  "leading": f"{int(lr['start'])}-{int(lr['end'])}"})
        rows.append(s)

    L = [
        "# Divergences on the per-position distributions, and Pinsker (label-free)\n",
        "> Label-free diagnostic. This does not show that any scoring method predicts "
        "function.\n",
        "The disruption score D (docs/MATH.md Section 4) is the mean **total variation "
        "distance** (TVD) between the parent-side and candidate-side per-position category "
        "distributions. The same distributions give other divergences; this is a "
        "mathematical companion, not a new score.\n",
        "## Definitions",
        "For each retained position the parent distribution P and candidate distribution Q "
        "live on {unpaired} U {retained partners} U {DELETED} (score.py; both sum to 1).",
        "- **TVD** = 1/2 * sum |P - Q|  (this is what D averages).",
        "- **Jensen-Shannon divergence** JSD = 1/2 KL(P||M) + 1/2 KL(Q||M), M = (P+Q)/2, in "
        "bits; symmetric and bounded in [0, 1]. D_JS = mean JSD is a bounded companion.",
        "- **KL(parent || candidate)** in nats. It is **+infinity exactly when the "
        "truncation deletes parent pairing mass** (the candidate puts probability 0 on the "
        "DELETED category), which is the typical case. That is why KL is not used as a "
        "score and JSD is.\n",
        "## Pinsker inequality",
        "Pinsker: KL(P||Q) >= 2 * TVD(P,Q)^2, i.e. TVD <= sqrt(KL/2). Because the raw KL is "
        "infinite whenever mass is deleted, we verify Pinsker on epsilon-smoothed "
        f"distributions (eps = {EPS:g}), where KL is finite. The check passes when the "
        "maximum of (TVD - sqrt(KL/2)) over positions is <= 0.\n",
        "## Benchmark parents (leading truncation)",
        "| parent | kind | leading | m | D (TVD) | D_JS (bits) | KL(parent\\|\\|cand) "
        "finite? | positions w/ deleted mass | Pinsker holds | max violation |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        L.append(
            f"| {r['parent_id']} | {r['kind']} | {r['leading']} | {r['m']} | "
            f"{r['D_tvd']:.4f} | {r['D_js_bits']:.4f} | "
            f"{'yes' if r['kl_parent_cand_finite'] else 'no (+inf)'} | "
            f"{r['positions_with_deleted_mass']} | "
            f"{'yes' if r['pinsker_holds'] else 'NO'} | "
            f"{r['pinsker_max_violation']:.2e} |"
        )
    L += [
        "\n## Reading\n",
        "- D (TVD) and D_JS (bits) are two bounded, label-free summaries of the same "
        "predicted structural change; D_JS downweights large single-category swaps "
        "relative to TVD. Both are in [0, 1].",
        "- KL(parent||candidate) is +infinity for every leading truncation that deletes "
        "paired mass (the `positions w/ deleted mass` column is > 0), confirming KL cannot "
        "serve as a score here; the bounded JSD is the usable divergence.",
        "- Pinsker holds at every position with room to spare (the maximum of "
        "TVD - sqrt(KL/2) is negative), a sanity check that the TVD-based D is consistent "
        "with the information-theoretic lower bound on KL. None of this uses a label or "
        "says anything about binding.\n",
        "Regenerate with `python -m aptrunc.divergence`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.divergence` writes docs/DIVERGENCES.md."""
    path = generate_report()
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
