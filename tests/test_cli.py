"""CLI tests (items 2 + M4): end-to-end pipeline on toy sequences (no labels),
input validation, and the `main` entry point. Fast: short sequences only."""

import json
from pathlib import Path

import pytest

from aptrunc.config import load_config
from aptrunc.cli import run_parent, validate_sequence, main

ROOT = Path(__file__).resolve().parents[1]
TOY_DNA = "AAAAGGGGGAAACCCCCAAAA"
TOY_RNA = "AAAAGGGGGAAACCCCCAAAA".replace("T", "U")  # same shape, RNA alphabet


def test_run_parent_toy(tmp_path):
    cfg = load_config(ROOT / "config.yaml")
    out = tmp_path / "TOY"
    summary = run_parent(
        TOY_DNA, "toy stem-loop", "TOY", cfg, str(ROOT / "config.yaml"), out
    )
    assert summary["n_candidates"] > 0
    assert set(summary["methods"]) == {"ensemble", "mfe"}
    for m in ("ensemble", "mfe"):
        for fn in (
            f"{m}_candidates.csv",
            f"{m}_frontier.csv",
            f"shortlist_{m}.json",
            f"frontier_{m}.png",
            f"per_position_{m}.png",
        ):
            p = out / fn
            assert p.exists() and p.stat().st_size > 0, f"missing/empty {fn}"
        obj = json.load(open(out / f"shortlist_{m}.json"))
        assert obj["leading_candidate"]["kind"] in ("knee", "fallback_compromise")
        assert any(c["is_leading"] for c in obj["shortlist"])
    man = json.load(open(out / "manifest.json"))
    assert man["rna_param_set"] == "DNA_Mathews2004"


# ---- input validation (clear errors) ------------------------------------


def test_validate_valid_dna():
    assert validate_sequence("acgtACGT" + "A" * 10, "DNA", 15) == "ACGTACGT" + "A" * 10


def test_validate_valid_rna():
    assert validate_sequence(TOY_RNA, "RNA", 15) == TOY_RNA


def test_validate_illegal_characters():
    with pytest.raises(ValueError, match="illegal characters"):
        validate_sequence("ACGTXACGTACGTACGT", "DNA", 15)


def test_validate_mixed_dna_rna():
    with pytest.raises(ValueError, match="mixed"):
        validate_sequence("ACGUACGUACGUACGUA", "DNA", 15)  # U under DNA
    with pytest.raises(ValueError, match="mixed"):
        validate_sequence("ACGTACGTACGTACGTA", "RNA", 15)  # T under RNA


def test_validate_too_short():
    with pytest.raises(ValueError, match="min_length"):
        validate_sequence("ACGTACGT", "DNA", 15)  # 8 < 15+1


def test_validate_too_long():
    with pytest.raises(ValueError, match="too long"):
        validate_sequence("A" * 301, "DNA", 15)


def test_validate_empty():
    with pytest.raises(ValueError, match="empty"):
        validate_sequence("   ", "DNA", 15)


# ---- main() entry point -------------------------------------------------


def test_main_run_sequence(tmp_path):
    main(
        [
            "run",
            "--sequence",
            TOY_DNA,
            "--kind",
            "DNA",
            "--name",
            "TOYCLI",
            "--out",
            str(tmp_path),
            "--config",
            str(ROOT / "config.yaml"),
            "--quiet",
        ]
    )
    out = tmp_path / "TOYCLI"
    assert (out / "ensemble_candidates.csv").exists()
    assert (out / "shortlist_ensemble.json").exists()
    assert (out / "frontier_ensemble.png").exists()


def test_main_run_rna(tmp_path):
    main(
        [
            "run",
            "--sequence",
            TOY_RNA,
            "--kind",
            "RNA",
            "--name",
            "TOYRNA",
            "--out",
            str(tmp_path),
            "--config",
            str(ROOT / "config.yaml"),
            "--quiet",
        ]
    )
    man = json.load(open(tmp_path / "TOYRNA" / "manifest.json"))
    assert man["rna_param_set"] == "RNA_Turner2004"


def test_main_parent_csv(tmp_path):
    csv_path = tmp_path / "parents_in.csv"
    csv_path.write_text(
        "id,kind,sequence\nTOYA,DNA,{0}\nTOYB,DNA,{0}\n".format(TOY_DNA)
    )
    main(
        [
            "run",
            "--parent-csv",
            str(csv_path),
            "--out",
            str(tmp_path),
            "--config",
            str(ROOT / "config.yaml"),
            "--quiet",
        ]
    )
    assert (tmp_path / "TOYA" / "shortlist_ensemble.json").exists()
    assert (tmp_path / "TOYB" / "shortlist_ensemble.json").exists()


def test_main_sequence_illegal_exits(tmp_path):
    with pytest.raises(ValueError):
        main(
            [
                "run",
                "--sequence",
                "ACGTXACGTACGTACGT",
                "--kind",
                "DNA",
                "--out",
                str(tmp_path),
                "--config",
                str(ROOT / "config.yaml"),
                "--quiet",
            ]
        )
