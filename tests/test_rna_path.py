"""Task 6: RNA path end-to-end, DNA/RNA never mixed, mixed-alphabet errors fire.

The label-free tools (disagree/screen) and the pipeline must work for RNA using the
RNA_Turner2004 parameters, and DNA and RNA must never share a parameter set.
"""
from pathlib import Path

import pytest

from aptrunc import disagree, pipeline, screen
from aptrunc.cli import validate_sequence
from aptrunc.config import load_config
from aptrunc.diagnostics import load_diagnostics
from aptrunc.fold import clear_cache, fold

ROOT = Path(__file__).resolve().parents[1]
CFG = str(ROOT / "config.yaml")
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
# No T/U, so it folds validly as either DNA or RNA.
TOY = "AAAAGGGGGAAACCCCCAAAA"


def test_rna_uses_turner2004():
    assert fold(TOY, "RNA").param_set == "RNA_Turner2004"


def test_dna_and_rna_never_share_param_set():
    clear_cache()
    dna = fold(TOY, "DNA")
    rna = fold(TOY, "RNA")
    assert dna.param_set == "DNA_Mathews2004"
    assert rna.param_set == "RNA_Turner2004"
    assert dna.param_set != rna.param_set
    assert dna.kind == "DNA" and rna.kind == "RNA"


def test_pipeline_rna_records_rna_param_set():
    cfg = load_config(CFG)
    cfg.folding.kind_default = "RNA"
    pf, cand = pipeline.score_all_candidates(cfg, TOY)
    assert pf.param_set == "RNA_Turner2004"
    assert len(cand) > 0


def test_disagree_rna_path():
    cfg = load_config(CFG)
    cfg.folding.kind_default = "RNA"
    diag = load_diagnostics(DIAG)
    pf, cand, ens, mfe, metrics = disagree.analyze(cfg, TOY, diag)
    assert pf.param_set == "RNA_Turner2004"
    assert 0.0 <= metrics["headline_disagreement"]["score"] <= 1.0


def test_screen_rna_path():
    cfg = load_config(CFG)
    diag = load_diagnostics(DIAG)
    cand = {"id": "R", "kind": "RNA", "sequence": TOY, "variants": [(1, 18), (4, 21)]}
    row = screen.screen_one(cfg, cand, diag)
    assert 0.0 <= row["screening_score"] <= 1.0
    assert row["kind"] == "RNA"


def test_mixed_alphabet_validation_errors():
    with pytest.raises(ValueError):
        validate_sequence("ACGTACGTACGTACGT", "RNA", 15)  # T not allowed under RNA
    with pytest.raises(ValueError):
        validate_sequence("ACGUACGUACGUACGU", "DNA", 15)  # U not allowed under DNA


def test_screen_rejects_mixed_alphabet(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text("id,kind,sequence\nX,RNA,ACGTACGTACGTACGTAC\n")  # T under RNA
    with pytest.raises(ValueError):
        screen.load_candidates(str(p), 15)
