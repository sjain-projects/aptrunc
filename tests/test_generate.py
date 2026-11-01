"""M1 tests for candidate generation (CONTEXT 5.2)."""

import csv
from pathlib import Path

import numpy as np
import pytest

from aptrunc.generate import (
    count_terminal_candidates,
    generate_terminal,
    retained_indices,
    to_zero_based,
)

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    "n,ml", [(80, 15), (98, 15), (60, 15), (60, 20), (60, 25), (30, 15)]
)
def test_count_matches_closed_form(n, ml):
    df = generate_terminal(n, ml)
    assert len(df) == count_terminal_candidates(n, ml)


def test_known_counts():
    # (m+1)(m+2)/2 - 1 with m = n - min_length
    assert count_terminal_candidates(98, 15) == 3569  # m=83 -> 84*85/2 - 1
    assert count_terminal_candidates(80, 15) == 2210  # m=65 -> 66*67/2 - 1
    assert count_terminal_candidates(60, 15) == 1080  # m=45 -> 46*47/2 - 1


def test_no_candidate_shorter_than_min_length():
    df = generate_terminal(80, 15)
    assert (df["length"] >= 15).all()


def test_parent_excluded():
    df = generate_terminal(80, 15)
    assert not ((df["a"] == 0) & (df["b"] == 0)).any()


def test_boundaries_inside_parent():
    n = 80
    df = generate_terminal(n, 15)
    assert (df["start"] >= 1).all()
    assert (df["end"] <= n).all()
    assert (df["start"] <= df["end"]).all()
    # length relation holds everywhere
    assert (df["length"] == n - df["a"] - df["b"]).all()
    assert (df["start"] == df["a"] + 1).all()
    assert (df["end"] == n - df["b"]).all()


def test_example_a5_b5_n80():
    # CONTEXT 5.2: a=5, b=5 on N=80 -> start=6, end=75, length=70
    df = generate_terminal(80, 15)
    row = df[(df["a"] == 5) & (df["b"] == 5)]
    assert len(row) == 1
    assert int(row["start"].iloc[0]) == 6
    assert int(row["end"].iloc[0]) == 75
    assert int(row["length"].iloc[0]) == 70


def test_to_zero_based_offbyone():
    assert to_zero_based(1, 1) == (0, 1)  # first nt only
    assert to_zero_based(6, 80) == (5, 80)  # 75 nt
    assert to_zero_based(31, 50) == (30, 50)  # 20 nt
    lo, hi = to_zero_based(6, 75)
    assert hi - lo == 70


def test_to_zero_based_validation():
    with pytest.raises(ValueError):
        to_zero_based(0, 10)  # 1-based start must be >= 1
    with pytest.raises(ValueError):
        to_zero_based(10, 5)  # end before start


def test_retained_indices():
    idx = retained_indices(6, 80)
    assert idx[0] == 5 and idx[-1] == 79 and len(idx) == 75
    assert np.array_equal(idx, np.arange(5, 80))


def test_slice_matches_real_variant():
    # Reading verified data to confirm to_zero_based matches the published
    # convention (CONTEXT 6): CAP_seq2 is parent nt 6-80. (Reading only; no
    # outcome labels / evaluation here.)
    parents = {
        r["parent_id"]: r for r in csv.DictReader(open(ROOT / "data/parents.csv"))
    }
    cap = parents["CAP"]["sequence"]
    variants = list(csv.DictReader(open(ROOT / "data/variants.csv")))
    v2 = next(v for v in variants if v["variant_id"] == "CAP_seq2")
    lo, hi = to_zero_based(int(v2["start"]), int(v2["end"]))
    assert cap[lo:hi] == v2["sequence"]
