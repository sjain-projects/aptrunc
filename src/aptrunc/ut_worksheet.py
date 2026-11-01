"""Phase A4: a staging worksheet for proposing NEW parents (label-blind).

`data/parents.csv`, `data/variants.csv`, `config.yaml` and `PREREG.md` are frozen (HARD
LIMIT 3), so new parents must not be written there by the tool. Instead:

  * `aptrunc ut-worksheet` writes a worksheet CSV to `data/staging/`, pre-seeded from the
    top screenable UTexas leads (parent sequence + child coordinates, which we already have
    label-blind), with blank columns for the curator to complete.
  * `aptrunc ut-check-worksheet` validates a filled worksheet BEFORE a human deliberately
    promotes it into the frozen files: columns, alphabet, coordinate ranges, duplicate
    parent ids, and a hard refusal of any affinity/Kd column (HARD LIMIT 1).

The worksheet carries sequences and coordinates only; it NEVER carries an affinity value.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd

WORKSHEET_COLUMNS = [
    "parent_id", "name", "kind", "parent_sequence", "source_doi",
    "variant_id", "start", "end", "notes",
]
REQUIRED_TO_FILL = ["parent_id", "name", "kind", "parent_sequence", "start", "end"]
AFFINITY_TOKENS = ("kd", "affinity", "ic50", "ec50", "dissoc")
DEFAULT_OUT = "data/staging/new_parents_worksheet.csv"
CLEAN_PATH = "data/ut/ut_aptamers_clean.csv"
LEADS_PATH = "data/ut/ut_leads.csv"


def seed_rows(clean_path=CLEAN_PATH, leads_path=LEADS_PATH, top=5):
    """Pre-seed worksheet rows from the top screenable UTexas parents (by child count).
    Parent sequence + child coordinates are filled; curator fields are left blank."""
    clean = pd.read_csv(clean_path, dtype=str, keep_default_na=False)
    leads = pd.read_csv(leads_path, dtype=str, keep_default_na=False)
    seq_by = dict(zip(clean["row_id"], clean["sequence"]))
    kind_by = dict(zip(clean["row_id"], clean["kind"]))
    doi_by = dict(zip(clean["row_id"], clean["doi"]))

    a = leads[(leads["route"].isin(["A", "AB"])) & (leads["start"].astype(str) != "")]
    groups = {}
    for r in a.itertuples():
        groups.setdefault(str(r.parent_row_id_substr), []).append(r)
    # rank parents by number of distinct child coordinates, then by row_id (deterministic)
    ranked = sorted(groups.items(),
                    key=lambda kv: (-len(kv[1]), int(kv[0]) if kv[0].isdigit() else 0))

    rows = []
    for prid, kids in ranked[:top]:
        pseq = seq_by.get(prid, "")
        kind = kind_by.get(prid, "DNA")
        doi = doi_by.get(prid, "")
        seen = set()
        for k in sorted(kids, key=lambda k: (int(k.start), int(k.end))):
            coord = (int(k.start), int(k.end))
            if coord in seen:
                continue
            seen.add(coord)
            rows.append({
                "parent_id": "",            # curator names it (must be unique)
                "name": "",
                "kind": kind,
                "parent_sequence": pseq,
                "source_doi": doi,
                "variant_id": "",
                "start": coord[0],
                "end": coord[1],
                "notes": f"seeded from UTexas row_id={prid}",
            })
    return rows


def write_worksheet(out_path=DEFAULT_OUT, clean_path=CLEAN_PATH, leads_path=LEADS_PATH,
                    top=5) -> dict:
    """Write a staging worksheet to data/staging/ (seeded from UTexas leads)."""
    rows = seed_rows(clean_path, leads_path, top)
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=WORKSHEET_COLUMNS)
        w.writeheader()
        w.writerows(rows)
    return {"out": str(out), "seeded_rows": len(rows),
            "distinct_parents_seeded": len({r["parent_sequence"] for r in rows})}


def _existing_parent_ids(parents_path) -> set:
    p = Path(parents_path)
    if not p.exists():
        return set()
    return {r["parent_id"].upper() for r in csv.DictReader(open(p))}


def check_worksheet(path, parents_path="data/parents.csv", min_length=15) -> dict:
    """Validate a filled worksheet. Returns {ok, n_rows, errors, warnings}. Rejects any
    affinity/Kd column outright (HARD LIMIT 1)."""
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    errors, warnings = [], []

    bad_cols = [c for c in df.columns
                if any(tok in c.lower() for tok in AFFINITY_TOKENS)]
    if bad_cols:
        errors.append(f"forbidden affinity column(s) present: {bad_cols} "
                      "(the worksheet must be label-blind)")
    missing = [c for c in REQUIRED_TO_FILL if c not in df.columns]
    if missing:
        errors.append(f"missing required column(s): {missing}")
        return {"ok": False, "n_rows": int(len(df)), "errors": errors,
                "warnings": warnings}

    existing = _existing_parent_ids(parents_path)
    seen_ids = {}
    for i, r in enumerate(df.itertuples(), 1):
        pid = str(r.parent_id).strip()
        name = str(r.name).strip()
        kind = str(r.kind).strip().upper()
        seq = str(r.parent_sequence).strip().upper()
        where = f"row {i}"
        if not pid:
            errors.append(f"{where}: empty parent_id")
        else:
            if pid.upper() in existing:
                errors.append(f"{where}: parent_id {pid!r} already in {parents_path} "
                              "(frozen; choose a new id and promote manually)")
            seen_ids.setdefault(pid.upper(), []).append(i)
        if not name:
            warnings.append(f"{where}: empty name")
        if kind not in ("DNA", "RNA"):
            errors.append(f"{where}: kind must be DNA or RNA, got {kind!r}")
            allowed = set()
        else:
            allowed = set("ACGT") if kind == "DNA" else set("ACGU")
        if not seq:
            errors.append(f"{where}: empty parent_sequence")
        elif allowed and set(seq) - allowed:
            bad = "".join(sorted(set(seq) - allowed))
            errors.append(f"{where}: parent_sequence has illegal {kind} chars {bad!r} "
                          "(mixed DNA/RNA or non-ACGT/U)")
        # coordinates
        try:
            s, e = int(r.start), int(r.end)
            if not (1 <= s <= e <= len(seq)):
                errors.append(f"{where}: need 1 <= start <= end <= len(sequence)"
                              f" (start={s}, end={e}, len={len(seq)})")
            elif (e - s + 1) < min_length:
                errors.append(f"{where}: kept length {e - s + 1} < min_length "
                              f"{min_length}")
        except (ValueError, TypeError):
            errors.append(f"{where}: start/end must be integers "
                          f"(got {r.start!r}, {r.end!r})")

    for pid, rowlist in seen_ids.items():
        # same parent id may legitimately repeat across its variant rows; flag only if
        # the parent_sequence differs between rows sharing an id
        seqs = {str(df.iloc[i - 1]["parent_sequence"]).strip().upper() for i in rowlist}
        if len(seqs) > 1:
            errors.append(f"parent_id {pid!r} has differing parent_sequence across "
                          f"rows {rowlist}")

    return {"ok": not errors, "n_rows": int(len(df)), "errors": errors,
            "warnings": warnings}


def main(argv=None):
    """`python -m aptrunc.ut_worksheet` writes the seeded staging worksheet."""
    summary = write_worksheet()
    print(summary)


if __name__ == "__main__":
    main()
