"""Task 5: label-free ablation harness behaves correctly. No real labels."""
import numpy as np

from aptrunc import ablations, pipeline, score
from aptrunc.config import load_config
from aptrunc.generate import retained_indices

ROOT_CFG = "config.yaml"
TOY = "AAAAGGGGGAAACCCCCAAAA"


def test_ablation_helpers():
    assert ablations._overlap({1, 2, 3}, {2, 3, 4}) == 2 / 3
    assert ablations._knee_shift((10, 20), (12, 19)) == 3


def test_ablate_sequence_on_toy():
    cfg = load_config(ROOT_CFG)
    res = ablations.ablate_sequence(TOY, "toy", "DNA", cfg)
    axes = {r[0] for r in res["rows"]}
    assert {"normalization", "tie-break", "deleted partners", "boundary window"} <= axes
    for _axis, _variant, ov, shift, _knee in res["rows"]:
        assert 0.0 <= ov <= 1.0
        assert shift >= 0


def test_exclude_deleted_differs_from_lump_somewhere():
    cfg = load_config(ROOT_CFG)
    cfg.folding.kind_default = "DNA"
    pf, cand = pipeline.score_all_candidates(cfg, TOY)
    max_diff = 0.0
    for r in cand.itertuples():
        ridx = retained_indices(int(r.start), int(r.end))
        cf = score.fold_candidate(TOY, ridx)
        _, d_lump = score.score_ensemble(pf, cf, ridx)
        d_excl = ablations._d_excluding_deleted(pf.bpp, cf.bpp, ridx)
        max_diff = max(max_diff, abs(d_lump - d_excl))
    assert max_diff > 1e-6  # the lump-vs-exclude choice matters for >= 1 candidate
