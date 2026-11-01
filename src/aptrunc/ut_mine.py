"""Phase A2: mine truncation LEADS from the label-blind UTexas clean CSV.

Two routes, both label-blind (coordinates/flags only; never affinity values):

Route A (substring): within a (DOI, nucleic-acid type) group, a shorter mineable
sequence (>= 12 nt) that is an exact contiguous substring of a longer one is a lead;
record all match positions and the cut type (3'-only / 5'-only / both-ends). The
explicit "Parent sequence serial number" field is reported SEPARATELY. Each lead is
tagged `unambiguous_leaf` = exactly one containing sequence AND not itself a parent of a
shorter sequence.

Route B (curator flags): rows whose "Post-selex modifications to the aptamer" text
matches case-insensitive `truncat|minimal|minimum|shorten`, grouped by DOI, with the
flagged-row count, whether a numeric affinity EXISTS (existence only), and whether a
plausible substring parent is in the database.

Leads are keyed on `row_id` (a stable 0-based workbook row index) because the UTexas
`Serial Number` column is not unique (45 serials repeat; 407 are blank).

Regression note (PROGRESS "Decisions"): Route B reproduces 146 flagged rows / 82 papers /
13 papers with >= 3 exactly. Route A's literal substring rule yields 50 child sequences /
39 groups; the `unambiguous_leaf` subset yields 34 (headline match; both-ends = 23) with a
different per-type/per-cut split than the underspecified stated breakdown -- reported
transparently, not tuned.
"""

from __future__ import annotations

import collections
import re
from pathlib import Path

import pandas as pd

MIN_LEN = 12
ROUTE_B_KEYWORDS = re.compile(r"truncat|minimal|minimum|shorten", re.IGNORECASE)
LEADS_PATH = "data/ut/ut_leads.csv"
CLEAN_PATH = "data/ut/ut_aptamers_clean.csv"


def _cut_type(pos: int, clen: int, plen: int) -> str:
    """Child at parent[pos:pos+clen]. Prefix -> parent extends 3' -> '3'-only';
    suffix -> parent extends 5' -> '5'-only'; interior -> 'both-ends'."""
    if pos == 0:
        return "3'-only"
    if pos + clen == plen:
        return "5'-only"
    return "both-ends"


def _mineable(clean: pd.DataFrame) -> pd.DataFrame:
    return clean[(clean["is_mineable"] == "True") & (clean["doi"].astype(str) != "")]


def child_groups(clean: pd.DataFrame):
    """Set of (doi, type, seq) that have a longer containing sequence in their group."""
    out = set()
    for (doi, typ), g in _mineable(clean).groupby(["doi", "type"]):
        seqs = sorted({r.sequence for r in g.itertuples()})
        for cs in seqs:
            if len(cs) >= MIN_LEN and any(len(s) > len(cs) and cs in s for s in seqs):
                out.add((doi, typ, cs))
    return out


def route_a(clean: pd.DataFrame):
    """Substring leads (one per child sequence per (DOI,type) group)."""
    leads = []
    for (doi, typ), g in _mineable(clean).groupby(["doi", "type"]):
        rows = list(g.itertuples())
        seqs = sorted({r.sequence for r in rows})
        rep = {}
        for r in sorted(rows, key=lambda r: int(r.row_id)):
            rep.setdefault(r.sequence, r)
        for cs in seqs:
            if len(cs) < MIN_LEN:
                continue
            parents = [s for s in seqs if len(s) > len(cs) and cs in s]
            if not parents:
                continue
            is_parent = any(len(s) < len(cs) and s in cs for s in seqs)
            longest = max(parents, key=len)
            positions = []
            k = longest.find(cs)
            while k >= 0:
                positions.append(k)
                k = longest.find(cs, k + 1)
            pos0 = positions[0]
            leads.append({
                "route": "A", "row_id": int(rep[cs].row_id), "serial": rep[cs].serial,
                "doi": doi, "type": typ, "kind": rep[cs].kind, "child_len": len(cs),
                "parent_row_id_substr": int(rep[longest].row_id),
                "parent_serial_substr": rep[longest].serial, "parent_len": len(longest),
                "start": pos0 + 1, "end": pos0 + len(cs),
                "cut_type": _cut_type(pos0, len(cs), len(longest)),
                "n_parents": len(parents),
                "match_positions": ";".join(str(p + 1) for p in positions),
                "unambiguous_leaf": (len(parents) == 1 and not is_parent),
                "has_numeric_kd": rep[cs].has_numeric_kd,
            })
    return leads


def route_a_parent_serial(clean: pd.DataFrame):
    """The explicit 'Parent sequence serial number' leads, reported separately."""
    serial_to_seq = {}
    for r in clean.itertuples():
        serial_to_seq.setdefault(str(r.serial), r.sequence)
    out = []
    for r in clean[clean["parent_serial"].astype(str) != ""].itertuples():
        ps = str(r.parent_serial).strip()
        out.append({"row_id": int(r.row_id), "serial": r.serial, "parent_serial": ps,
                    "doi": r.doi, "type": r.type,
                    "parent_in_db": bool(serial_to_seq.get(ps, ""))})
    return out


def route_b(clean: pd.DataFrame):
    """Curator-flag leads (post-SELEX keyword match). Returns (leads, stats)."""
    flagged = clean[clean["post_selex"].astype(str).apply(
        lambda t: bool(ROUTE_B_KEYWORDS.search(t)))]
    childset = child_groups(clean)
    leads = []
    for r in flagged.itertuples():
        has_parent = (r.doi, r.type, r.sequence) in childset
        leads.append({
            "route": "B", "row_id": int(r.row_id), "serial": r.serial, "doi": r.doi,
            "type": r.type, "kind": r.kind, "flagged_curator": True,
            "has_numeric_kd": r.has_numeric_kd,
            "parent_in_db": True if has_parent else "parent not in database",
        })
    papers = flagged[flagged["doi"].astype(str) != ""]["doi"].nunique()
    per_doi = flagged[flagged["doi"].astype(str) != ""].groupby("doi").size()
    # the additional-information field is reported separately (not part of the 146)
    ai = clean[clean["additional_info"].astype(str).apply(
        lambda t: bool(ROUTE_B_KEYWORDS.search(t)))]
    stats = {
        "flagged_rows": int(len(flagged)),
        "papers": int(papers),
        "papers_ge3": int((per_doi >= 3).sum()),
        "additional_info_matches": int(len(ai)),
    }
    return leads, stats


def merge_leads(a_leads, b_leads):
    """Deduplicate by row_id into one label-blind lead table (route(s), coords, flags)."""
    a_by = {ld["row_id"]: ld for ld in a_leads}
    b_by = {ld["row_id"]: ld for ld in b_leads}
    all_ids = sorted(set(a_by) | set(b_by))
    rows = []
    for rid in all_ids:
        a = a_by.get(rid)
        b = b_by.get(rid)
        base = a or b
        route = "AB" if (a and b) else ("A" if a else "B")
        flagged = b is not None
        if a:
            parent_in_db = True
            needs_reading = False
        else:
            parent_in_db = b["parent_in_db"]
            needs_reading = parent_in_db != True
        rows.append({
            "row_id": rid, "serial": base["serial"], "route": route,
            "doi": base["doi"], "type": base["type"], "kind": base["kind"],
            "start": a["start"] if a else "", "end": a["end"] if a else "",
            "cut_type": a["cut_type"] if a else "",
            "child_len": a["child_len"] if a else "",
            "parent_len": a["parent_len"] if a else "",
            "parent_serial_substr": a["parent_serial_substr"] if a else "",
            "parent_row_id_substr": a["parent_row_id_substr"] if a else "",
            "n_parents": a["n_parents"] if a else "",
            "match_positions": a["match_positions"] if a else "",
            "unambiguous_leaf": a["unambiguous_leaf"] if a else "",
            "flagged_curator": flagged,
            "has_numeric_kd": base["has_numeric_kd"],
            "parent_in_db": parent_in_db,
            "needs_paper_reading": needs_reading,
        })
    cols = ["row_id", "serial", "route", "doi", "type", "kind", "start", "end",
            "cut_type", "child_len", "parent_len", "parent_serial_substr",
            "parent_row_id_substr", "n_parents", "match_positions", "unambiguous_leaf",
            "flagged_curator", "has_numeric_kd", "parent_in_db", "needs_paper_reading"]
    return pd.DataFrame(rows, columns=cols)


def mine(clean_path=CLEAN_PATH, leads_path=LEADS_PATH):
    """Run both routes, write the merged label-blind lead table, return a summary."""
    clean = pd.read_csv(clean_path, dtype=str, keep_default_na=False)
    a = route_a(clean)
    a_ps = route_a_parent_serial(clean)
    b, b_stats = route_b(clean)
    merged = merge_leads(a, b)
    Path(leads_path).parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(leads_path, index=False)

    leaf = [ld for ld in a if ld["unambiguous_leaf"]]
    summary = {
        "route_a": {
            "child_sequences": len(a),
            "parent_groups": len({ld["parent_row_id_substr"] for ld in a}),
            "by_type": dict(collections.Counter(ld["type"] for ld in a)),
            "by_cut": dict(collections.Counter(ld["cut_type"] for ld in a)),
            "unambiguous_leaf": {
                "n": len(leaf),
                "parent_groups": len({ld["parent_row_id_substr"] for ld in leaf}),
                "by_type": dict(collections.Counter(ld["type"] for ld in leaf)),
                "by_cut": dict(collections.Counter(ld["cut_type"] for ld in leaf)),
            },
            "explicit_parent_serial_rows": len(a_ps),
        },
        "route_b": b_stats,
        "merged_leads": int(len(merged)),
        "leads_with_coordinates": int((merged["start"].astype(str) != "").sum()),
        "needs_paper_reading": int((merged["needs_paper_reading"]).sum()),
    }
    return summary
