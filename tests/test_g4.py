"""Phase 1 tests: corrected G-quadruplex check (canonical G3+ tracts + G4Hunter).

The previous heuristic (four G{2,} runs) false-positived on any G-rich sequence; it is
replaced by the canonical motif plus a windowed G4Hunter score, with SOFT flags that never
auto-exclude. Expected labels (from the directive):
  thrombin 15-mer GGTTGGTGTGGTTGG -> "possible G4, unconfirmed" (real two-tetrad G4)
  chloramphenicol parent (no GGG)  -> "no G4 motif"
  synthetic GGGTTGGGTTGGGTTGGG     -> "canonical G4 likely"
  AChE parent (one GGG tract)      -> "no G4 motif"
"""
import csv
from pathlib import Path

from aptrunc import applicability as ap
from aptrunc import fold

ROOT = Path(__file__).resolve().parents[1]
THROMBIN = "GGTTGGTGTGGTTGG"
SYNTH_CANON = "GGGTTGGGTTGGGTTGGG"


def _parent(pid):
    for r in csv.DictReader(open(ROOT / "data" / "parents.csv")):
        if r["parent_id"] == pid:
            return r["sequence"].strip().upper()
    raise KeyError(pid)


def test_thrombin_15mer_is_possible():
    st = ap.g4_status(THROMBIN)
    assert st["status"] == "possible G4, unconfirmed"
    assert st["canonical_motif"] is False          # G2-only (two-tetrad), not G3 tracts
    assert st["g4hunter_winmax"] >= ap.G4HUNTER_THRESHOLD


def test_chloramphenicol_parent_is_none():
    st = ap.g4_status(_parent("CAP"))
    assert st["status"] == "no G4 motif"             # was a false positive before the fix
    assert st["g4hunter_winmax"] < ap.G4HUNTER_THRESHOLD


def test_synthetic_canonical_is_canonical():
    st = ap.g4_status(SYNTH_CANON)
    assert st["status"] == "canonical G4 likely"
    assert st["canonical_motif"] is True


def test_ache_parent_is_none():
    s = _parent("ACHE")
    assert s.count("GGG") >= 1                        # has one GGG tract...
    assert ap.g4_status(s)["status"] == "no G4 motif"  # ...but not four -> none


def test_g4hunter_sign_and_bounds():
    gmean, gwin = ap.g4hunter_score("GGGGGGGGGG")
    cmean, cwin = ap.g4hunter_score("CCCCCCCCCC")
    assert gmean > 0 and cmean < 0                    # G-rich positive, C-rich negative
    assert -4.0 <= cmean <= 4.0 and -4.0 <= gmean <= 4.0


def test_soft_flag_never_excludes_and_severity_mapping():
    thr = ap.load_thresholds(str(ROOT / "configs" / "diagnostics.yaml"))
    # canonical -> UNRELIABLE label (a display flag; ut-screen shows, never drops)
    cres = ap.check(SYNTH_CANON, "DNA", thr)
    assert cres["overall"] == "UNRELIABLE"
    assert any(r["rule"] == "g4_canonical" for r in cres["rules_fired"])
    # possible -> CAUTION (soft)
    tres = ap.check(THROMBIN, "DNA", thr)
    assert any(r["rule"] == "g4_possible" for r in tres["rules_fired"])
    assert tres["overall"] in {"CAUTION", "UNRELIABLE"}  # not forced-excluded


def test_dna_params_assert():
    assert fold.assert_dna_params_loaded() is True


def test_kanamycin_heuristic_none_and_cd_evidence_recorded():
    # the sequence heuristic says "none" for KAN...
    assert ap.g4_status(_parent("KAN"))["status"] == "no G4 motif"
    # ...and the paper's CD experiment (separate, experimental evidence) is recorded in data
    row = next(r for r in csv.DictReader(open(ROOT / "data" / "parents.csv"))
               if r["parent_id"] == "KAN")
    assert "CD" in row["g4_status"]
