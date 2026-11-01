"""Item 12: data validator (`aptrunc validate-data`).

Checks each VERIFIED terminal row for slice match, known units, status in the
allowed set, DOI present, and ratio_vs_parent consistent with Kd/Kd_parent. Reads
only; never edits data (H2). Also lists the documented caveats. This validates the
data file's internal consistency; it does not rank candidates or use outcomes to
produce a result.
"""
from __future__ import annotations

import csv
from pathlib import Path

ALLOWED_STATUS = {
    "verified", "sequence_in_figure_only", "TODO_paste_from_paper", "unverified",
    "BLOCKED_variant_sequences_in_supplement",
}
ALLOWED_UNITS = {"uM", "nM", "pM", "mM", "M"}

CAVEATS = [
    "BP60: the paper's Section 3.1 text prints a different sequence than Table 1; "
    "Table 1 is used (every truncation is an exact subsequence of it). Flag to authors.",
    "KAN m8: the paper's '22x' loss is relative to a ~100 nM background construct, "
    "not the parent; ratio vs the same-paper parent Kd is 4.63 (encoded in data).",
    "CAP: Kd values are best-of-replicates with no error bars (kd_sd = not_reported).",
]


def validate(data_dir="data"):
    """Return (ok, rows, caveats). rows = list of (check, ok, detail)."""
    data_dir = Path(data_dir)
    parents = {r["parent_id"]: r for r in csv.DictReader(open(data_dir / "parents.csv"))}
    variants = list(csv.DictReader(open(data_dir / "variants.csv")))
    rows = []

    def add(check, ok, detail=""):
        rows.append((check, bool(ok), detail))

    for pid, p in parents.items():
        add(f"parent {pid} status", p["status"] in ALLOWED_STATUS
            or p["status"].startswith("BLOCKED"), p["status"])
        add(f"parent {pid} DOI", bool(p["source_doi"].strip()), p["source_doi"])
        add(f"parent {pid} units", p["kd_unit"] in ALLOWED_UNITS, p["kd_unit"])
        add(f"parent {pid} length", int(p["length"]) == len(p["sequence"].strip()),
            f'{p["length"]} vs {len(p["sequence"].strip())}')

    for v in variants:
        vid = v["variant_id"]
        add(f"{vid} status", v["status"] in ALLOWED_STATUS, v["status"])
        add(f"{vid} DOI", bool(v["source_doi"].strip()), v["source_doi"])
        if v["status"] != "verified" or v["variant_type"] != "terminal":
            continue
        pseq = parents[v["parent_id"]]["sequence"].strip().upper()
        s, e = int(v["start"]), int(v["end"])
        add(f"{vid} slice", pseq[s - 1:e] == v["sequence"].strip().upper(),
            f"parent[{s}-{e}]")
        add(f"{vid} units", v["kd_unit"] in ALLOWED_UNITS, v["kd_unit"])
        if v.get("censored_no_binding", "").lower() == "true" or not v["kd_value"]:
            continue
        pkd = float(parents[v["parent_id"]]["kd_value"])
        ratio = float(v["kd_value"]) / pkd
        stated = float(v["ratio_vs_parent"]) if v["ratio_vs_parent"] else None
        add(f"{vid} ratio=Kd/Kd_parent", stated is not None
            and abs(stated - ratio) <= 1e-2 * max(1.0, ratio),
            f"stated {stated} vs computed {ratio:.4f}")

    ok = all(r[1] for r in rows)
    return ok, rows, CAVEATS


def print_report(data_dir="data") -> int:
    ok, rows, caveats = validate(data_dir)
    n_ok = sum(1 for r in rows if r[1])
    print(f"data validation: {n_ok}/{len(rows)} checks passed")
    for check, passed, detail in rows:
        if not passed:
            print(f"  FAIL  {check}: {detail}")
    print("\nDocumented caveats (not errors):")
    for c in caveats:
        print(f"  - {c}")
    print("\nRESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1
