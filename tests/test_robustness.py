"""Task 5 tests: label-free robustness grid (no tuning, no labels)."""
from pathlib import Path

from aptrunc import robustness
from aptrunc import fold as fold_mod
from aptrunc.config import load_config
from aptrunc.diagnostics import load_diagnostics

ROOT = Path(__file__).resolve().parents[1]
CFG = str(ROOT / "config.yaml")
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
TOY = "AAAAGGGGGAAACCCCCAAAA"


def test_available_dna_param_sets_includes_baseline():
    ps = robustness.available_dna_param_sets()
    assert "DNA_Mathews2004" in ps
    assert all(v.startswith("params_load_DNA_") for v in ps.values())


def test_param_override_changes_and_restores_param_set():
    from aptrunc.fold import fold, clear_cache

    ps = robustness.available_dna_param_sets()
    clear_cache()
    base = fold(TOY, "DNA")
    assert base.param_set == "DNA_Mathews2004"
    if "DNA_Mathews1999" in ps:
        with robustness._param_override("DNA", "DNA_Mathews1999", ps["DNA_Mathews1999"]):
            alt = fold(TOY, "DNA")
        assert alt.param_set == "DNA_Mathews1999"
    # restored afterwards
    clear_cache()
    assert fold(TOY, "DNA").param_set == "DNA_Mathews2004"


def test_analyze_sequence_on_toy_and_restores_params():
    cfg = load_config(CFG)
    diag = load_diagnostics(DIAG)
    before = dict(fold_mod._PARAM_SETTERS)
    out = robustness.analyze_sequence(TOY, "toy", "DNA", cfg, diag)
    assert fold_mod._PARAM_SETTERS["DNA"] == before["DNA"]  # restored
    assert out["baseline"]["knee_loc"]
    assert out["conditions"]
    for c in out["conditions"]:
        assert 0.0 <= c["top5_overlap"] <= 1.0
        assert 0.0 <= c["headline"] <= 1.0
        assert c["knee_shift_nt"] >= 0
    axes = {c["axis"] for c in out["conditions"]}
    assert "temperature" in axes and "param_set" in axes
