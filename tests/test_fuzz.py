"""Item 8: fuzz and edge-case tests. Random sequences, shortest candidates,
one-end-only cuts, ties, constant-disruption sets, tiny frontiers, lowercase,
ambiguous bases, and length extremes. Any real bug found is fixed in the code
and noted in PROGRESS.md."""
import numpy as np
import pytest

from aptrunc.config import load_config
from aptrunc import pipeline, select, score
from aptrunc.cli import run_parent, validate_sequence
from aptrunc.fold import fold
from aptrunc.generate import generate_terminal, retained_indices, count_terminal_candidates
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(20261031)


def _cfg():
    return load_config(ROOT / "config.yaml")


def test_fuzz_random_sequences_run(tmp_path):
    cfg = _cfg()
    for i in range(6):
        n = int(RNG.integers(18, 31))
        seq = "".join(RNG.choice(list("ACGT"), n))
        out = tmp_path / f"R{i}"
        summary = run_parent(seq, f"rand{i}", f"R{i}", cfg, str(ROOT / "config.yaml"), out)
        assert summary["n_candidates"] == count_terminal_candidates(n, cfg.candidates.min_length)
        assert (out / "shortlist_ensemble.json").exists()


def test_shortest_candidate_scores(tmp_path):
    cfg = _cfg()
    seq = "".join(RNG.choice(list("ACGT"), 20))
    pf = fold(seq, "DNA")
    # length == min_length candidate (shortest allowed)
    ridx = retained_indices(1, cfg.candidates.min_length)
    r = score.score_candidate(pf, seq, ridx)
    assert 0.0 <= r["D_ensemble"] <= 1.0 and 0.0 <= r["D_mfe"] <= 1.0


def test_one_end_only_cuts():
    seq = "".join(RNG.choice(list("ACGT"), 30))
    pf = fold(seq, "DNA")
    for (a, b) in [(5, 0), (0, 5)]:
        ridx = retained_indices(a + 1, 30 - b)
        r = score.score_candidate(pf, seq, ridx)
        assert 0.0 <= r["D_ensemble"] <= 1.0


def test_constant_disruption_set():
    # all D equal -> min-max normalization must not divide by zero; frontier/knee
    # must not crash; knee should be "no knee" (degenerate).
    L = np.linspace(0.1, 0.9, 8)
    D = np.full(8, 0.3)
    Ls, Dn = select.normalize_axes(L, D, "minmax")
    assert np.allclose(Dn, 0.0)
    mask = select.pareto_mask(Ls, Dn)
    lead = select.choose_leading(Ls[mask], Dn[mask])
    assert lead["leading_kind"] in ("knee", "fallback_compromise")


def test_tied_points_frontier():
    L = np.array([0.5, 0.5, 0.5])
    D = np.array([0.2, 0.2, 0.2])
    mask = select.pareto_mask(L, D)
    assert mask.all()  # identical points are mutually non-dominated


def test_frontier_under_three_points():
    info = select.knee_max_chord(np.array([0.0, 1.0]), np.array([0.0, 1.0]))
    assert not info["has_knee"] and "< 3" in info["reason"]


def test_lowercase_input_runs(tmp_path):
    cfg = _cfg()
    seq = "aaaagggggaaacccccaaaa"
    run_parent(validate_sequence(seq, "DNA", cfg.candidates.min_length),
               "toy", "LC", cfg, str(ROOT / "config.yaml"), tmp_path / "LC")
    assert (tmp_path / "LC" / "ensemble_candidates.csv").exists()


def test_ambiguous_bases_rejected():
    with pytest.raises(ValueError, match="illegal characters"):
        validate_sequence("ACGTNACGTACGTACGT", "DNA", 15)   # N ambiguous


def test_length_extremes():
    with pytest.raises(ValueError):
        validate_sequence("ACGT", "DNA", 15)                 # too short
    with pytest.raises(ValueError):
        validate_sequence("A" * 301, "DNA", 15)              # too long
    assert len(validate_sequence("A" * 300, "DNA", 15)) == 300   # 300 is allowed


def test_generate_at_min_length_boundary():
    # when n == min_length + 1, exactly the single-nt trims exist (a=1,b=0),(a=0,b=1)
    df = generate_terminal(16, 15)
    assert len(df) == count_terminal_candidates(16, 15) == 2
    assert set(map(tuple, df[["a", "b"]].to_numpy())) == {(1, 0), (0, 1)}
