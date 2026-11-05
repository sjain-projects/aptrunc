"""Task 2: exactness validation against exhaustive enumeration + property tests +
a ViennaRNA-version/results guard. No outcome labels.
"""
import numpy as np
import pytest
import RNA

from aptrunc import exact_enum as ee
from aptrunc import score
from aptrunc.fold import fold
from aptrunc.generate import retained_indices

# tolerances set comfortably above the measured maxima (see docs/EXACTNESS.md:
# bpp 5.3e-4, G 5.5e-4, MFE 0, D 8.9e-5). Errors are ViennaRNA dekacal rounding.
BPP_TOL = 2e-3
G_TOL = 2e-3
MFE_E_TOL = 1e-6
D_TOL = 1e-3


def test_enumeration_matches_vienna_pf_bpp_mfe():
    m = ee.measure()
    assert m["max_bpp_err"] < BPP_TOL, m["max_bpp_err"]
    assert m["max_G_err"] < G_TOL, m["max_G_err"]
    assert m["max_mfe_energy_err"] < MFE_E_TOL, m["max_mfe_energy_err"]
    for r in m["rows"]:
        assert r["mfe_structure_match"], (r["seq"], r["enum_mfe"], r["vienna_mfe"])


def test_D_from_vienna_equals_D_from_enumeration():
    m = ee.measure()
    assert m["max_d_err"] < D_TOL, m["max_d_err"]
    for r in m["d_rows"]:
        assert r["d_ensemble_err"] < D_TOL


def test_enumeration_rna_and_dna_both_covered():
    kinds = {k for _, k in ee.REPORT_SEQS}
    assert "DNA" in kinds and "RNA" in kinds


# -- ViennaRNA version / results guard: fails loudly if a version shifts results --
EXPECTED = {  # recorded under ViennaRNA 2.7.2
    "TOY_mfe": -4.8,
    "TOY_ens": -5.0246,
    "D_4_4_ens": 0.206168,
    "D_4_4_mfe": 0.0,
    "D_7_0_ens": 0.412214,
    "D_7_0_mfe": 0.5,
}
TOY = "AAAAGGGGGAAACCCCCAAAA"


def test_vienna_version_results_guard():
    msg = (f"ViennaRNA {RNA.__version__} changed core results beyond tolerance "
           "(values were recorded under 2.7.2). Re-validate before trusting outputs.")
    pf = fold(TOY, "DNA")
    assert abs(pf.mfe_energy - EXPECTED["TOY_mfe"]) < 1e-3, msg
    assert abs(pf.ensemble_energy - EXPECTED["TOY_ens"]) < 5e-3, msg
    n = len(TOY)
    for a, b, ek, mk in [(4, 4, "D_4_4_ens", "D_4_4_mfe"), (7, 0, "D_7_0_ens", "D_7_0_mfe")]:
        ridx = retained_indices(a + 1, n - b)
        r = score.score_candidate(pf, TOY, ridx)
        assert abs(r["D_ensemble"] - EXPECTED[ek]) < 1e-3, msg
        assert abs(r["D_mfe"] - EXPECTED[mk]) < 1e-9, msg


# ------------------------- property-based invariants -------------------------
hyp = pytest.importorskip("hypothesis")
from hypothesis import HealthCheck, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402


@settings(max_examples=25, deadline=None,
          suppress_health_check=[HealthCheck.too_slow, HealthCheck.filter_too_much])
@given(st.data())
def test_invariants_property(data):
    """P1 D in [0,1], TVD in [0,1]; P2 D(parent,parent)=0; P4 MFE D = k/m."""
    kind = data.draw(st.sampled_from(["DNA", "RNA"]))
    alpha = "ACGT" if kind == "DNA" else "ACGU"
    seq = data.draw(st.text(alphabet=list(alpha), min_size=16, max_size=32))
    n = len(seq)
    pf = fold(seq, kind)

    # P2: parent vs itself is exactly 0
    full = np.arange(n)
    _, d0e = score.score_ensemble(pf, pf, full)
    _, d0m = score.score_mfe(pf, pf, full)
    assert abs(d0e) < 1e-12 and abs(d0m) < 1e-12

    # a random valid terminal candidate
    a = data.draw(st.integers(min_value=0, max_value=n - 15))
    b = data.draw(st.integers(min_value=0, max_value=n - 15 - a))
    if a == 0 and b == 0:
        a = 1
    ridx = retained_indices(a + 1, n - b)
    m = len(ridx)
    r = score.score_candidate(pf, seq, ridx, kind)

    assert -1e-12 <= r["D_ensemble"] <= 1 + 1e-9  # P1
    assert -1e-12 <= r["D_mfe"] <= 1 + 1e-9
    tv = r["tvd_ensemble"]
    assert (tv >= -1e-12).all() and (tv <= 1 + 1e-9).all()
    k = r["D_mfe"] * m  # P4: MFE D is k/m for integer k
    assert abs(k - round(k)) < 1e-9


# The property test explores the FULL random short-sequence space, where ViennaRNA's
# default dangles=2 partition function is a known approximation: it is not a clean
# sum-over-structures model (only dangles=0/1 are), so its ensemble free energy G and
# base-pair probabilities differ from exhaustive enumeration by more than the fixed
# REPORT_SEQS battery suggests. Measured over 1500 random seqs (n 8-14, DNA+RNA, seed
# 20261101): max bpp err 6.9e-3, max G err 1.4e-2 -- see docs/EXACTNESS.md. The MFE
# energy/structure, by contrast, is a single-structure quantity and matches EXACTLY.
# So we bound the PF quantities generously (still catches sign flips / wrong structure
# space, which are O(0.1-1)) and assert the MFE exactly.
PROP_BPP_TOL = 2e-2
PROP_G_TOL = 3e-2


@settings(max_examples=12, deadline=None,
          suppress_health_check=[HealthCheck.too_slow, HealthCheck.filter_too_much])
@given(st.data())
def test_small_sequences_match_enumeration_property(data):
    """On short sequences (n <= 14): the MFE structure/energy match the exact ensemble
    exactly; the dangles=2 partition-function G/bpp agree within the known artifact."""
    kind = data.draw(st.sampled_from(["DNA", "RNA"]))
    alpha = "ACGT" if kind == "DNA" else "ACGU"
    seq = data.draw(st.text(alphabet=list(alpha), min_size=8, max_size=14))
    r = ee.compare_to_vienna(seq, kind)
    assert r["mfe_energy_err"] < MFE_E_TOL, (seq, kind, r["mfe_energy_err"])
    assert r["mfe_structure_match"], (seq, kind, r["enum_mfe"], r["vienna_mfe"])
    assert r["bpp_max_err"] < PROP_BPP_TOL, (seq, kind, r["bpp_max_err"])
    assert r["G_err"] < PROP_G_TOL, (seq, kind, r["G_err"])
