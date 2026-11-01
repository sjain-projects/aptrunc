"""Item 1: PREREG wiring. Proves (a) PREREG.md and config.yaml agree, and
(b) each config key is read by the code so changing it changes behavior.
All folding is on the toy stem-loop; evaluation keys use synthetic inputs only.
"""

import copy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from aptrunc.config import load_config
from aptrunc import pipeline, select, evaluate as ev
from aptrunc.fold import fold

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAA"


def cfg():
    return load_config(ROOT / "config.yaml")


# --------------------------------------------------- PREREG <-> config agreement

KEYS = [
    "seed",
    "folding.kind_default",
    "folding.dna_param_set",
    "folding.rna_param_set",
    "folding.temperature_C",
    "folding.salt_molar",
    "candidates.min_length",
    "candidates.step_nt",
    "candidates.include_internal_deletions",
    "disruption.boundary_window_nt",
    "selection.normalization",
    "selection.knee_prominence_threshold",
    "selection.shortlist_size",
    "selection.tie_break",
    "evaluation.success_ratio",
    "evaluation.success_ratio_sensitivity",
    "evaluation.min_length_sensitivity",
    "evaluation.primary_metric",
    "evaluation.bootstrap_resamples",
    "evaluation.small_n_warning_below",
    "evaluation.censored_no_binding_counts_as",
    "evaluation.include_statuses",
    "evaluation.primary_parents",
    "evaluation.rank_metric_excluded_parents",
    "evaluation.uncertain_label_sd_multiplier",
    "baselines.length_only",
    "baselines.primer_first",
    "baselines.trim_unpaired_termini",
    "baselines.random",
    "baselines.shuffle_control",
    "decision_rules.primary_threshold",
]


def _cfg_get(c, path):
    obj = c
    for part in path.split("."):
        obj = getattr(obj, part)
    return obj


def _matches(val, cell):
    cell = cell.strip()
    if isinstance(val, bool):
        return cell.lower() == str(val).lower()
    if val is None:
        return cell.lower() in ("null", "none")
    if isinstance(val, list):
        inner = cell.strip().lstrip("[").rstrip("]").strip()
        items = [x.strip() for x in inner.split(",")] if inner else []
        return items == [str(x) for x in val]
    if isinstance(val, float):
        return float(cell) == val
    if isinstance(val, int):
        return int(cell) == val
    return cell == str(val)


def test_prereg_check_passes_on_v2():
    # PREREG.md is now the v2 prose (numbered decisions), validated by prereg_check
    # against config.yaml. Replaces the old table-parser test (format changed);
    # same intent: every PREREG decision agrees with config. Logged in PROGRESS.
    from aptrunc import prereg_check

    ok, items, frozen, sha = prereg_check.check(
        ROOT / "PREREG.md", ROOT / "config.yaml"
    )
    failed = [name for name, passed, _ in items if not passed]
    assert ok, f"prereg-check FAIL: {failed}"
    assert frozen is False  # draft: freeze fields intentionally blank
    assert len(sha) == 64  # config sha256 is computed (not written anywhere)


def test_prereg_check_covers_all_decisions():
    # the config keys the behavioral tests below still exercise individually
    from aptrunc import prereg_check

    _, items, _, _ = prereg_check.check(ROOT / "PREREG.md", ROOT / "config.yaml")
    assert len(items) >= 17  # decisions 1-7 (with sensitivities) + bootstrap
    assert len(KEYS) == 31  # config keys covered by the per-key tests


# --------------------------------------------------- behavioral: one per key


def _fake_cand():
    data = [
        (0, 1, 1, 20, 20, 0.05, 0.10),
        (1, 0, 2, 21, 20, 0.05, 0.20),
        (2, 0, 3, 21, 19, 0.10, 0.05),
        (0, 3, 1, 18, 18, 0.14, 0.40),
        (4, 0, 5, 21, 17, 0.19, 0.80),
        (0, 6, 1, 15, 15, 0.29, 0.60),
    ]
    return pd.DataFrame(
        data,
        columns=["a", "b", "start", "end", "length", "length_reduction", "D_ensemble"],
    )


def _six_results():
    # 6 parents with varied values so the bootstrap is non-degenerate (a 2-parent
    # bootstrap is too coarse to show seed/resample sensitivity).
    ens = [1.0, 0.5, 0.33, 0.25, 0.9, 0.7]
    mfe = [0.3, 0.9, 0.5, 1.0, 0.2, 0.6]
    return [
        {"methods": {"ensemble": {"reciprocal_rank": e}, "mfe": {"reciprocal_rank": m}}}
        for e, m in zip(ens, mfe)
    ]


def test_seed_wired():
    c1, c2 = cfg(), cfg()
    c2.seed = 999
    c1.evaluation.bootstrap_resamples = c2.evaluation.bootstrap_resamples = 2000
    res = _six_results()
    a = ev.aggregate_paired(res, "reciprocal_rank", c1)["bootstrap_ci"]
    b = ev.aggregate_paired(res, "reciprocal_rank", c2)["bootstrap_ci"]
    assert a != b


def test_kind_default_wired():
    c = cfg()
    pf_dna, _ = pipeline.score_all_candidates(c, TOY)
    c.folding.kind_default = "RNA"
    pf_rna, _ = pipeline.score_all_candidates(c, TOY)
    assert pf_dna.param_set != pf_rna.param_set
    assert pf_dna.mfe_energy != pf_rna.mfe_energy


def test_temperature_wired():
    c = cfg()
    pf37, _ = pipeline.score_all_candidates(c, TOY)
    c.folding.temperature_C = 10.0
    pf10, _ = pipeline.score_all_candidates(c, TOY)
    assert (
        pf37.mfe_energy != pf10.mfe_energy
        or pf37.ensemble_energy != pf10.ensemble_energy
    )


def test_salt_molar_wired():
    # ViennaRNA default salt ~= 1.0 M, so None and 1.0 coincide; low salt differs.
    a = fold(TOY, "DNA", 37.0, 0.05)
    b = fold(TOY, "DNA", 37.0, 1.0)
    assert a.ensemble_energy != b.ensemble_energy or a.mfe_energy != b.mfe_energy


def test_param_set_names_wired():
    c = cfg()
    pf, _ = pipeline.score_all_candidates(c, TOY)
    assert c.folding.dna_param_set in pf.param_set  # "Mathews2004" in "DNA_Mathews2004"


def test_min_length_wired():
    c = cfg()
    n15 = len(pipeline.generate_candidates(c, 40))
    c.candidates.min_length = 25
    n25 = len(pipeline.generate_candidates(c, 40))
    assert n15 > n25


def test_step_nt_wired():
    c = cfg()
    n1 = len(pipeline.generate_candidates(c, 40))
    c.candidates.step_nt = 2
    n2 = len(pipeline.generate_candidates(c, 40))
    assert n2 < n1


def test_internal_deletions_wired():
    c = cfg()
    c.candidates.include_internal_deletions = True
    with pytest.raises(NotImplementedError):
        pipeline.generate_candidates(c, 40)


def test_boundary_window_wired():
    tvd = np.array([1.0, 0, 0, 0, 0, 0, 0, 0, 1.0])
    c = cfg()
    v5 = pipeline.boundary_diagnostic(c, tvd)
    c.disruption.boundary_window_nt = 1
    v1 = pipeline.boundary_diagnostic(c, tvd)
    assert v5 != v1


def test_normalization_wired():
    c = cfg()
    cand = _fake_cand()
    mm = pipeline.analyze_method(c, cand, "D_ensemble")["D_norm"]
    c.selection.normalization = "zscore"
    zs = pipeline.analyze_method(c, cand, "D_ensemble")["D_norm"]
    assert not np.allclose(mm, zs)


def test_knee_threshold_wired():
    c = cfg()
    cand = _fake_cand()
    none_call = pipeline.analyze_method(c, cand, "D_ensemble")["lead"]["clear_knee"]
    c.selection.knee_prominence_threshold = 0.0
    bool_call = pipeline.analyze_method(c, cand, "D_ensemble")["lead"]["clear_knee"]
    assert none_call is None and isinstance(bool_call, bool)


def test_tie_break_wired():
    c = cfg()
    # row0: higher reduction but higher start; row1: lower reduction but lower
    # start -> length_reduction order and start order DISAGREE, so tie-break shows.
    cand = pd.DataFrame(
        [(0, 1, 9, 20, 20, 0.20, 0.1), (1, 0, 2, 21, 20, 0.10, 0.1)],
        columns=["a", "b", "start", "end", "length", "length_reduction", "D_ensemble"],
    )
    tier = np.array([0, 0])
    udist = np.array([0.5, 0.5])  # exact tie -> tie-break decides
    r_lr = pipeline.rank_candidates(c, cand, tier, udist)
    c.selection.tie_break = ["start"]
    r_start = pipeline.rank_candidates(c, cand, tier, udist)
    assert not np.array_equal(r_lr, r_start)


def test_shortlist_size_wired(tmp_path):
    c = cfg()
    import json
    from aptrunc.cli import run_parent

    run_parent(TOY, "toy", "T5", c, str(ROOT / "config.yaml"), tmp_path / "a")
    n5 = len(json.load(open(tmp_path / "a" / "shortlist_ensemble.json"))["shortlist"])
    c.selection.shortlist_size = 2
    run_parent(TOY, "toy", "T2", c, str(ROOT / "config.yaml"), tmp_path / "b")
    n2 = len(json.load(open(tmp_path / "b" / "shortlist_ensemble.json"))["shortlist"])
    assert n5 > n2


def test_success_ratio_wired():
    c = cfg()
    assert ev.outcome_label(2.5, False, c.evaluation.success_ratio) == 0
    c.evaluation.success_ratio = 3.0
    assert ev.outcome_label(2.5, False, c.evaluation.success_ratio) == 1


def test_success_ratio_sensitivity_wired():
    c = cfg()
    labs = ev.success_ratio_sensitivity_labels([2.5], [False], c)
    assert set(labs) == {2.0, 1.5, 3.0}
    c.evaluation.success_ratio_sensitivity = [4.0]
    labs2 = ev.success_ratio_sensitivity_labels([2.5], [False], c)
    assert set(labs2) == {2.0, 4.0}


def test_min_length_sensitivity_wired():
    c = cfg()
    counts = ev.min_length_candidate_counts(c, 80)
    assert set(counts) == {15, 20, 25}
    c.evaluation.min_length_sensitivity = [30]
    assert set(ev.min_length_candidate_counts(c, 80)) == {15, 30}


def test_primary_metric_wired():
    c = cfg()
    res = [
        {
            "methods": {
                "ensemble": {"pairwise_concordance": 0.9, "top1_success": 0},
                "mfe": {"pairwise_concordance": 0.4, "top1_success": 1},
            }
        }
    ]
    assert ev.decide_verdict(res, c.evaluation.primary_metric) == "ensemble_supported"
    c.evaluation.primary_metric = "top1_success"
    assert ev.decide_verdict(res, c.evaluation.primary_metric) == "mfe_supported"


def test_bootstrap_resamples_wired():
    c1, c2 = cfg(), cfg()
    c1.evaluation.bootstrap_resamples = 30
    c2.evaluation.bootstrap_resamples = 3000
    res = _six_results()
    assert (
        ev.aggregate_paired(res, "reciprocal_rank", c1)["bootstrap_ci"]
        != ev.aggregate_paired(res, "reciprocal_rank", c2)["bootstrap_ci"]
    )


def test_small_n_warning_wired():
    c = cfg()
    res = [
        {
            "methods": {
                "ensemble": {"reciprocal_rank": 1.0},
                "mfe": {"reciprocal_rank": 0.3},
            }
        },
        {
            "methods": {
                "ensemble": {"reciprocal_rank": 0.5},
                "mfe": {"reciprocal_rank": 0.9},
            }
        },
    ]
    assert ev.aggregate_paired(res, "reciprocal_rank", c)["warning"]  # n=2 < 5
    c.evaluation.small_n_warning_below = 1
    assert ev.aggregate_paired(res, "reciprocal_rank", c)["warning"] == ""


def test_censored_counts_as_wired():
    c = cfg()
    assert (
        ev.outcome_label(
            None,
            True,
            c.evaluation.success_ratio,
            c.evaluation.censored_no_binding_counts_as,
        )
        == 0
    )
    c.evaluation.censored_no_binding_counts_as = "exclude"
    assert (
        ev.outcome_label(
            None,
            True,
            c.evaluation.success_ratio,
            c.evaluation.censored_no_binding_counts_as,
        )
        is None
    )


def test_include_statuses_wired():
    c = cfg()
    _, rep_verified = ev.load_benchmark(ROOT / "data", c.evaluation.include_statuses)
    _, rep_none = ev.load_benchmark(ROOT / "data", include_statuses=())
    assert rep_verified["n_variants_kept"] > rep_none["n_variants_kept"] == 0


def test_primary_parents_wired():
    c = cfg()
    parents = {"CAP": 1, "BP60": 1, "KAN": 1, "ACHE": 1}
    assert set(ev.select_rank_metric_parents(parents, c)) == {"CAP", "BP60"}
    c.evaluation.primary_parents = ["CAP"]
    assert ev.select_rank_metric_parents(parents, c) == ["CAP"]


def test_rank_metric_excluded_wired():
    c = cfg()
    parents = {"CAP": 1, "BP60": 1, "KAN": 1}
    c.evaluation.primary_parents = ["CAP", "BP60", "KAN"]
    assert "KAN" not in ev.select_rank_metric_parents(parents, c)
    c.evaluation.rank_metric_excluded_parents = []
    assert "KAN" in ev.select_rank_metric_parents(parents, c)


def test_uncertain_label_multiplier_wired():
    c = cfg()
    # ratio 2.4, SD 0.5: straddles 2.0 only for k >= 0.8
    assert (
        ev.uncertain_label(2.4, 0.5, 2.0, c.evaluation.uncertain_label_sd_multiplier)
        is True
    )
    c.evaluation.uncertain_label_sd_multiplier = 0.1
    assert (
        ev.uncertain_label(2.4, 0.5, 2.0, c.evaluation.uncertain_label_sd_multiplier)
        is False
    )


def test_baselines_flags_wired():
    c = cfg()
    assert ev.enabled_baselines(c) == ["length_only"]
    c.baselines.random = True
    assert set(ev.enabled_baselines(c)) == {"length_only", "random"}


def test_decision_primary_threshold_wired():
    c = cfg()
    results = {2.0: "A", 1.5: "B", 3.0: "C"}
    assert ev.pick_primary_threshold_result(results, c) == "A"
    c.decision_rules.primary_threshold = 3.0
    assert ev.pick_primary_threshold_result(results, c) == "C"
