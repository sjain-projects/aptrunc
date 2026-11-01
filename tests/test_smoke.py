"""M0 smoke tests: environment and config plumbing only.

Done-criteria for M0 (CONTEXT Section 9): pytest passes a trivial test and
ViennaRNA imports with a real version string.
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_trivial():
    assert 1 + 1 == 2


def test_viennarna_imports():
    import RNA

    assert isinstance(RNA.__version__, str) and RNA.__version__


def test_load_config_defaults():
    from aptrunc.config import load_config

    cfg = load_config(ROOT / "config.yaml")
    # nested schema mirrors the supplied config.yaml sections
    assert cfg.seed == 20261031
    assert cfg.candidates.min_length == 15
    assert cfg.folding.kind_default == "DNA"
    assert cfg.folding.dna_param_set == "Mathews2004"
    assert cfg.evaluation.success_ratio == 2.0
    assert cfg.evaluation.primary_metric == "pairwise_concordance"  # PREREG item F
    assert cfg.evaluation.include_statuses == ["verified"]
    assert cfg.selection.knee_prominence_threshold is None
    assert cfg.baselines.length_only is True  # PREREG item I: length_only ON
    assert cfg.baselines.random is False


def test_config_hash_deterministic():
    from aptrunc.config import config_hash

    h1 = config_hash(ROOT / "config.yaml")
    h2 = config_hash(ROOT / "config.yaml")
    assert h1 == h2
    assert len(h1) == 64


def test_build_manifest_has_versions():
    from aptrunc.manifest import build_manifest

    m = build_manifest(config_hash="abc", seed=1234)
    assert m["packages"]["ViennaRNA"] and m["packages"]["ViennaRNA"] != "not installed"
    assert m["seed"] == 1234
    assert m["python"].startswith("3.")
