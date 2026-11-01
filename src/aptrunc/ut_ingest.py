"""Phase A1: UTexas Aptamer Database ingestion (label-blind).

Reads the UTexas workbook (CC BY 3.0 US, Zenodo 10.5281/zenodo.8264921), verifies its
md5, normalizes columns, parses sequences, and writes a TRACKED, label-blind clean CSV
(`data/ut/ut_aptamers_clean.csv`) that carries NO affinity values or affinity text --
only `has_numeric_kd` (bool) and a `censoring` qualifier (<, >, ~) extracted from the
original text. The affinity values themselves go to a SEALED file
(`data/ut/sealed/ut_affinity_sealed.csv`, gitignored) behind a loader gated on
`is_prereg_frozen`.

HARD LIMIT 1: affinity values are never used for selection/screening/ranking/fitting;
ingestion records only existence + censoring qualifier. The curator free-text fields
(post-SELEX modifications, additional information) ARE kept in the clean CSV because
Route-B mining needs them; they are curator notes, not the structured affinity columns.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import pandas as pd

WORKBOOK_MD5 = "39e4838d14d7837be021f24daa87021d"
WORKBOOK_PATH = "data/ut/raw/UTexas Aptamer Database dataset_Sept2023.xlsx"
SHEET = "Dataset"
CLEAN_PATH = "data/ut/ut_aptamers_clean.csv"
SEALED_PATH = "data/ut/sealed/ut_affinity_sealed.csv"
REPORT_PATH = "data/ut/ut_ingest_report.md"
APTADB_SCHEMA_PATH = "docs/APTADB_SCHEMA.md"

# 0-based column indices in the Dataset sheet (verified against the Sept 2023 workbook).
C_YEAR, C_PUBMED, C_DOI = 0, 1, 3
C_TYPE, C_NAME, C_TARGET, C_SEQ, C_LEN = 5, 6, 7, 8, 9
C_AFFINITY, C_KD = 11, 12
C_BUFFER, C_SALT, C_PH = 15, 16, 18
C_POSTSELEX, C_ADDINFO = 21, 22
C_SERIAL, C_PARENT_SERIAL = 23, 24

CLEAN_COLUMNS = [
    "row_id", "serial", "parent_serial", "year", "type", "kind", "name", "target", "doi",
    "pubmed_link", "sequence", "seq_len_reported", "seq_len_parsed", "length_mismatch",
    "has_modified_chars", "is_mineable", "has_numeric_kd", "censoring", "buffer",
    "divalent_salt", "pH", "post_selex", "additional_info",
]


def file_md5(path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_md5(path=WORKBOOK_PATH, expected=WORKBOOK_MD5) -> str:
    """Return the md5 of the workbook, raising loudly on mismatch or absence."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"UTexas workbook not found at {path}")
    got = file_md5(p)
    if got != expected:
        raise ValueError(
            f"UTexas workbook md5 mismatch: got {got}, expected {expected}. "
            "Refusing to ingest a different file."
        )
    return got


def parse_sequence(raw):
    """Normalize a raw sequence cell -> (parsed_uppercase, has_modified, is_empty).

    Strips 5'/3' end labels (with optional hyphen and straight/curly/back quotes), all
    whitespace, and stray quotes, then uppercases. `has_modified` is True if any
    non-ACGTU character remains (modified/ambiguous base) -> excluded from mining.
    """
    if raw is None:
        return "", False, True
    s = str(raw).strip()
    if s == "" or s.lower() == "none":
        return "", False, True
    s = re.sub(r"\s+", "", s)
    s = re.sub(r"^5['’`]?-?", "", s)  # leading 5' label
    s = re.sub(r"-?3['’`]?$", "", s)  # trailing 3' label
    s = re.sub(r"['’`]", "", s)       # any leftover quotes
    s = s.upper()
    if s == "":
        return "", False, True
    has_mod = bool(re.search(r"[^ACGTU]", s))
    return s, has_mod, False


def censoring_flag(aff_text) -> str:
    """Return the censoring qualifier (<, >, ~) present in the affinity text, else ''.
    ≈ is normalized to ~. Records only the qualifier, never the value."""
    if aff_text is None:
        return ""
    s = str(aff_text)
    for ch in ("<", ">", "~", "≈"):
        if ch in s:
            return "~" if ch == "≈" else ch
    return ""


def nucleic_kind(type_str) -> str:
    """Coarse DNA/RNA class for folding (keeps DNA and RNA separate). Any type whose
    name contains 'DNA' folds as DNA; everything else as RNA."""
    t = (str(type_str) or "").upper()
    return "DNA" if "DNA" in t else "RNA"


def _as_int(x):
    try:
        return int(float(str(x).strip()))
    except (ValueError, TypeError):
        return None


def _is_number(x):
    if x is None:
        return False
    try:
        float(str(x).replace(",", "").strip())
        return str(x).strip() != ""
    except (ValueError, TypeError):
        return False


def _clean_text(x):
    if x is None:
        return ""
    return re.sub(r"\s+", " ", str(x)).strip()


def ingest(workbook_path=WORKBOOK_PATH, clean_path=CLEAN_PATH, sealed_path=SEALED_PATH,
           report_path=REPORT_PATH, aptadb_dir=None):
    """Ingest the workbook; write the label-blind clean CSV, the sealed affinity file,
    and an aggregate report. Returns a summary dict (counts only, no affinities)."""
    import openpyxl

    verify_md5(workbook_path)
    wb = openpyxl.load_workbook(workbook_path, read_only=True, data_only=True)
    ws = wb[SHEET]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    data = rows[1:]

    clean_rows = []
    sealed_rows = []
    excluded = []  # (serial, type, reason)
    for i, r in enumerate(data):
        serial = _clean_text(r[C_SERIAL])
        type_str = _clean_text(r[C_TYPE])
        seq, has_mod, is_empty = parse_sequence(r[C_SEQ])
        len_reported = _as_int(r[C_LEN])
        len_parsed = len(seq) if not is_empty else 0
        mismatch = bool(
            (not is_empty) and len_reported is not None and len_reported != len_parsed
        )
        is_mineable = (not is_empty) and (not has_mod)
        has_kd = _is_number(r[C_KD])
        cens = censoring_flag(r[C_AFFINITY])
        if is_empty:
            excluded.append((serial, type_str, "empty sequence"))
        elif has_mod:
            excluded.append((serial, type_str, "non-ACGTU (modified/ambiguous) characters"))

        clean_rows.append({
            "row_id": i,
            "serial": serial,
            "parent_serial": _clean_text(r[C_PARENT_SERIAL]),
            "year": _clean_text(r[C_YEAR]),
            "type": type_str,
            "kind": nucleic_kind(type_str),
            "name": _clean_text(r[C_NAME]),
            "target": _clean_text(r[C_TARGET]),
            "doi": _clean_text(r[C_DOI]),
            "pubmed_link": _clean_text(r[C_PUBMED]),
            "sequence": seq,
            "seq_len_reported": len_reported if len_reported is not None else "",
            "seq_len_parsed": len_parsed,
            "length_mismatch": mismatch,
            "has_modified_chars": has_mod,
            "is_mineable": is_mineable,
            "has_numeric_kd": has_kd,
            "censoring": cens,
            "buffer": _clean_text(r[C_BUFFER]),
            "divalent_salt": _clean_text(r[C_SALT]),
            "pH": _clean_text(r[C_PH]),
            "post_selex": _clean_text(r[C_POSTSELEX]),
            "additional_info": _clean_text(r[C_ADDINFO]),
        })
        # sealed: the actual affinity value/text, never written to a tracked file
        sealed_rows.append({
            "serial": serial,
            "kd_nM": r[C_KD] if has_kd else "",
            "affinity_text": _clean_text(r[C_AFFINITY]),
        })

    clean = pd.DataFrame(clean_rows, columns=CLEAN_COLUMNS)
    Path(clean_path).parent.mkdir(parents=True, exist_ok=True)
    clean.to_csv(clean_path, index=False)

    sealed = pd.DataFrame(sealed_rows, columns=["serial", "kd_nM", "affinity_text"])
    Path(sealed_path).parent.mkdir(parents=True, exist_ok=True)
    sealed.to_csv(sealed_path, index=False)

    type_counts = clean["type"].value_counts().to_dict()
    summary = {
        "total_rows": len(clean),
        "mineable": int(clean["is_mineable"].sum()),
        "empty_sequences": int((clean["seq_len_parsed"] == 0).sum()),
        "modified_excluded": int(clean["has_modified_chars"].sum()),
        "length_mismatches": int(clean["length_mismatch"].sum()),
        "has_numeric_kd": int(clean["has_numeric_kd"].sum()),
        "censored": int((clean["censoring"] != "").sum()),
        "type_counts": type_counts,
        "md5_ok": True,
    }
    _write_report(report_path, summary, excluded)
    if aptadb_dir:
        write_aptadb_schema(aptadb_dir)
    return summary


def _write_report(report_path, summary, excluded):
    L = ["# UTexas ingestion report (label-blind)\n"]
    L.append("> Aggregate counts only. No affinity values. UTexas Aptamer Database, "
             "CC BY 3.0 US, Zenodo DOI 10.5281/zenodo.8264921.\n")
    L.append(f"- Total rows: {summary['total_rows']}")
    L.append(f"- Mineable (non-empty, ACGTU-only): {summary['mineable']}")
    L.append(f"- Empty sequences: {summary['empty_sequences']}")
    L.append(f"- Excluded for modified/non-ACGTU characters: {summary['modified_excluded']}")
    L.append(f"- Reported-vs-parsed length mismatches: {summary['length_mismatches']}")
    L.append(f"- Rows with a numeric Kd (existence only): {summary['has_numeric_kd']}")
    L.append(f"- Rows whose affinity text carries a censoring qualifier (<,>,~): "
             f"{summary['censored']}\n")
    L.append("## Rows by nucleic-acid type")
    for t, c in sorted(summary["type_counts"].items(), key=lambda kv: -kv[1]):
        L.append(f"- {t or '(blank)'}: {c}")
    L.append("\n## Excluded rows (serial, type, reason)")
    if excluded:
        for serial, t, reason in excluded:
            L.append(f"- {serial or '(no serial)'} [{t or '(blank)'}]: {reason}")
    else:
        L.append("- none")
    Path(report_path).parent.mkdir(parents=True, exist_ok=True)
    Path(report_path).write_text("\n".join(L) + "\n")


def write_aptadb_schema(aptadb_dir, out_path=APTADB_SCHEMA_PATH):
    """Write docs/APTADB_SCHEMA.md with FILE and COLUMN names + row counts only.
    No AptaDB rows, sequences, or affinity values are ever written (HARD LIMIT 2)."""
    import glob

    files = sorted(glob.glob(str(Path(aptadb_dir) / "*.csv")))
    L = ["# AptaDB schema (file + column names only)\n"]
    L.append("> AptaDB is **All rights reserved**; its files live only in `data/private/` "
             "(gitignored). This doc records schema and aggregate row counts only -- no "
             "rows, sequences, or affinity values (HARD LIMIT 2).\n")
    for f in files:
        name = Path(f).name
        for enc in ("utf-8", "latin-1", "cp1252"):
            try:
                cols = list(pd.read_csv(f, nrows=0, encoding=enc).columns)
                with open(f, encoding=enc) as fh:
                    n = sum(1 for _ in fh) - 1
                break
            except (UnicodeDecodeError, Exception):
                cols, n = None, None
        L.append(f"## {name} ({n} rows)")
        L.append("Columns: " + ", ".join(f"`{c}`" for c in cols) + "\n")
    Path(out_path).write_text("\n".join(L) + "\n")
    return out_path


def load_sealed_affinities(sealed_path=SEALED_PATH, prereg_path="PREREG.md",
                           config_path="config.yaml"):
    """GATED loader for the sealed UTexas affinity values. Refuses unless PREREG is
    frozen (HARD LIMIT 1). Never called by any screening/mining/learning path."""
    from .evaluate import is_prereg_frozen

    if not is_prereg_frozen(prereg_path, config_path=config_path):
        raise RuntimeError(
            "UTexas affinity values are sealed until PREREG.md is frozen "
            "(is_prereg_frozen is False). Screening/mining/learning never read them."
        )
    return pd.read_csv(sealed_path)
