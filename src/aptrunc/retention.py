"""Task 6 (EXPLORATORY; NOT in PREREG): core-structure retention probability.

For a terminal candidate, the *core pairs* are the parent's MFE base pairs that lie
entirely within the retained region, mapped to candidate coordinates. The
core-structure retention probability is

    retention = Z_constrained / Z_unconstrained = exp(-(F_c - F_u)/RT)  in (0, 1],

where Z_constrained is the candidate's partition function with those core pairs ENFORCED
as ViennaRNA hard constraints and Z_unconstrained is the candidate's ordinary partition
function (F = -RT ln Z). It is the Boltzmann probability that the candidate ensemble
contains the entire parent core.

This is an EXPLORATORY second estimator. It is NOT part of the PREREG method and is not
used by any frozen/evaluation path. Direction: higher retention = predicted less
disrupted; for comparison with the disruption scores (lower = better) we use
``D_retention = 1 - retention``.
"""

from __future__ import annotations

import numpy as np
import RNA

from . import disagree
from . import fold as fold_mod
from . import pipeline
from .exact_enum import _fold_compound, enumerate_structures, kT_kcal, to_dotbracket
from .generate import retained_indices

ENFORCE = RNA.CONSTRAINT_CONTEXT_ENFORCE | RNA.CONSTRAINT_CONTEXT_ALL_LOOPS


def core_pairs_candidate_coords(parent_fold, retained_idx):
    """Parent MFE pairs with BOTH ends retained, mapped to 1-based candidate positions
    (each pair once, as (i<j))."""
    ridx = np.asarray(retained_idx)
    pos_of = {int(p): k for k, p in enumerate(ridx)}
    pt = parent_fold.pair_table
    pairs = []
    for p in ridx:
        q = int(pt[int(p)])
        if q > int(p) and q in pos_of:
            pairs.append((pos_of[int(p)] + 1, pos_of[q] + 1))
    return pairs


def _constrained_gfe(sub, kind, temperature, core_pairs_1based):
    fc = _fold_compound(sub, kind, temperature)
    for i, j in core_pairs_1based:
        fc.hc_add_bp(i, j, ENFORCE)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, gfe = fc.pf()
    return float(gfe)


def retention_probability(parent_fold, parent_seq, retained_idx, kind="DNA",
                          temperature=37.0, salt=None) -> float:
    """retention = Z_constrained / Z_unconstrained in (0, 1]. Reuses the cached
    unconstrained candidate fold for Z_unconstrained; only the constrained pf is new."""
    ridx = np.asarray(retained_idx)
    sub = "".join(parent_seq[i] for i in ridx)
    core = core_pairs_candidate_coords(parent_fold, ridx)
    if not core:
        return 1.0  # nothing to retain -> trivially retained
    cf = fold_mod.fold(sub, kind, temperature, salt)  # cached; gfe_u
    gu = cf.ensemble_energy
    gc = _constrained_gfe(sub, kind, temperature, core)
    return float(np.exp(-(gc - gu) / kT_kcal(temperature)))


def retention_from_enumeration(parent_fold, parent_seq, retained_idx, kind="DNA",
                               temperature=37.0) -> float:
    """Independent check: (sum weight of enumerated candidate structures containing ALL
    core pairs) / Z_enum. For short candidates only."""
    ridx = np.asarray(retained_idx)
    sub = "".join(parent_seq[i] for i in ridx)
    core1 = core_pairs_candidate_coords(parent_fold, ridx)
    if not core1:
        return 1.0
    core0 = {(i - 1, j - 1) for i, j in core1}
    fc = _fold_compound(sub, kind, temperature)
    kT = kT_kcal(temperature)
    structs = enumerate_structures(sub, kind)
    es = np.array([fc.eval_structure(to_dotbracket(s, len(sub))) for s in structs])
    w = np.exp(-(es - es.min()) / kT)
    Z = w.sum()
    num = 0.0
    for s, wt in zip(structs, w):
        if core0 <= set(s):
            num += wt
    return float(num / Z)


def score_all_retention(cfg, seq):
    """Candidate table with D_ensemble/D_mfe (pipeline) plus retention and
    D_retention = 1 - retention."""
    pf, cand = pipeline.score_all_candidates(cfg, seq)
    kind = cfg.folding.kind_default
    T = cfg.folding.temperature_C
    salt = cfg.folding.salt_molar
    ret = []
    for r in cand.itertuples():
        ridx = retained_indices(int(r.start), int(r.end))
        ret.append(retention_probability(pf, seq, ridx, kind, T, salt))
    out = cand.copy()
    out["retention"] = ret
    out["D_retention"] = [1.0 - x for x in ret]
    return pf, out


def compare_disagreement(cfg, seq, diag):
    """Headline disagreement of the retention estimator vs ensemble and vs MFE, plus
    ensemble-vs-MFE for reference, using the existing Task-1 tool."""
    _, cand = score_all_retention(cfg, seq)
    de = cand["D_ensemble"].to_numpy()
    dm = cand["D_mfe"].to_numpy()
    dr = cand["D_retention"].to_numpy()

    def h(x, y):
        return disagree.headline_disagreement(
            x, y, seed=diag.seed, threshold=diag.pair_sample_threshold,
            sample_size=diag.pair_sample_size)["score"]

    return {
        "retention_vs_ensemble": h(dr, de),
        "retention_vs_mfe": h(dr, dm),
        "ensemble_vs_mfe": h(de, dm),
        "n_candidates": int(len(cand)),
    }
