"""Task 7: data-provenance test — every row in data/ has a DOI and a verification note.

Reads only provenance columns via a usecols allow-list that EXCLUDES the Kd/ratio/outcome
columns (kd_value, kd_sd, ratio_vs_parent, censored_no_binding). The "verification note" is
taken from `notes` when present, else the data model's `status` field (verified / ... ),
which is a provenance flag, not a binding outcome. See PROGRESS "Decisions".
"""
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DOI = re.compile(r"10\.\d{4,}/\S+")  # standard DOI pattern

# allow-list per file (never the Kd/ratio/outcome columns)
PARENT_COLS = ["parent_id", "source_doi", "notes", "status"]
VARIANT_COLS = ["variant_id", "source_doi", "notes", "status"]


def _check(path, cols, idc):
    df = pd.read_csv(path, usecols=cols)
    for _, row in df.iterrows():
        rid = str(row[idc])
        doi = str(row.get("source_doi", "") or "").strip()
        assert DOI.search(doi), f"{rid}: missing/!DOI source_doi {doi!r}"
        note = str(row.get("notes", "") or "").strip()
        status = str(row.get("status", "") or "").strip()
        assert note or status, f"{rid}: no verification note (notes/status both empty)"


def test_parents_have_doi_and_note():
    _check(ROOT / "data" / "parents.csv", PARENT_COLS, "parent_id")


def test_variants_have_doi_and_note():
    _check(ROOT / "data" / "variants.csv", VARIANT_COLS, "variant_id")


def test_provenance_excludes_outcome_columns(monkeypatch):
    # guard: the provenance loader must never request Kd/ratio/outcome columns
    forbidden = {"kd_value", "kd_sd", "ratio_vs_parent", "censored_no_binding"}
    real = pd.read_csv
    seen = []

    def spy(path, *a, **k):
        seen.append(k.get("usecols"))
        return real(path, *a, **k)

    monkeypatch.setattr(pd, "read_csv", spy)
    _check(ROOT / "data" / "parents.csv", PARENT_COLS, "parent_id")
    _check(ROOT / "data" / "variants.csv", VARIANT_COLS, "variant_id")
    for uc in seen:
        assert uc is not None and not (set(uc) & forbidden)
