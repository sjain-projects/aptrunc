"""Phase A3: screen UTexas leads by COORDINATES ONLY, and reconcile with AptaDB.

Screening criterion (declared here and in docs BEFORE running on real leads):
  rank screenable parents by (1) the number of measured-variant PAIRS the ensemble and
  MFE scores order differently (the pair-information count, coordinates only), then (2) the
  number of measured variants. Curator flags and parent-in-database are HUMAN-PRIORITY
  signals only -- never part of the score. A high rank means more potential INFORMATION,
  not better binding.

Reconciliation: match UTexas and AptaDB by exact normalized sequence and by PMID; report
length/type/sequence discrepancies. Aggregates go to docs/DATABASE_RECONCILIATION.md;
per-lead detail (which may touch AptaDB) goes only to data/private/ (gitignored). Leads
that disagree across databases are marked "needs paper check".

No affinity values or outcome labels are read anywhere here.
"""

from __future__ import annotations

import glob
import re
from pathlib import Path

import pandas as pd

from . import applicability, pair_information
from .config import load_config
from .fold import fold

SCREEN_CRITERION = (
    "differently-ordered measured-variant pairs (ensemble vs MFE), then variant count; "
    "coordinates only; curator flags and parent-in-database are not scored"
)
LEADS_PATH = "data/ut/ut_leads.csv"
CLEAN_PATH = "data/ut/ut_aptamers_clean.csv"
UT_LEADS_DOC = "docs/UT_LEADS.md"
RECON_DOC = "docs/DATABASE_RECONCILIATION.md"
RECON_DETAIL_PRIVATE = "data/private/ut_aptadb_reconciliation_detail.csv"
DISCLAIMER = ("Computer predictions of folding. They do not show that a shortened aptamer "
              "binds its target.")


def _norm_seq(s: str) -> str:
    s = re.sub(r"\s+", "", str(s)).upper()
    s = re.sub(r"^5['’`]?-?", "", s)
    s = re.sub(r"-?3['’`]?$", "", s)
    return re.sub(r"['’`]", "", s)


def _pmid(link: str):
    m = re.search(r"/(\d{4,})/?\s*$", str(link)) or re.search(r"(\d{6,})", str(link))
    return m.group(1) if m else None


def screen_parents(clean: pd.DataFrame, leads: pd.DataFrame, cfg, diag_path):
    """Score each screenable parent (a Route-A parent with >=1 child) by coordinates only."""
    seq_by = dict(zip(clean["row_id"].astype(int), clean["sequence"]))
    kind_by = dict(zip(clean["row_id"].astype(int), clean["kind"]))
    serial_by = dict(zip(clean["row_id"].astype(int), clean["serial"]))
    doi_by = dict(zip(clean["row_id"].astype(int), clean["doi"]))
    type_by = dict(zip(clean["row_id"].astype(int), clean["type"]))
    thresholds = applicability.load_thresholds(diag_path)

    a = leads[(leads["route"].isin(["A", "AB"])) & (leads["start"].astype(str) != "")]
    groups = {}
    for r in a.itertuples():
        groups.setdefault(int(r.parent_row_id_substr), []).append(r)

    rows = []
    for pid, kids in groups.items():
        pseq = seq_by.get(pid, "")
        kind = kind_by.get(pid, "DNA")
        if not pseq:
            continue
        coords = pd.DataFrame(
            [{"variant_id": str(k.row_id), "start": int(k.start), "end": int(k.end)}
             for k in kids]
        ).drop_duplicates(subset=["start", "end"]).reset_index(drop=True)
        cfg.folding.kind_default = kind
        vdf = pair_information.variant_scores(
            pseq, coords, kind, cfg.folding.temperature_C, cfg.folding.salt_molar
        )
        pairs = pair_information.differently_ordered_pairs(vdf)
        agree = pair_information.ensemble_mfe_agreement(vdf)
        pf = fold(pseq, kind, cfg.folding.temperature_C, cfg.folding.salt_molar)
        appl = applicability.check(pseq, kind, thresholds, pf=pf)
        flagged = any(str(k.flagged_curator) == "True" for k in kids)
        rows.append({
            "parent_row_id": pid,
            "parent_serial": serial_by.get(pid, ""),
            "doi": doi_by.get(pid, ""),
            "type": type_by.get(pid, ""),
            "kind": kind,
            "parent_len": len(pseq),
            "n_variants": len(coords),
            "n_differently_ordered": pairs["n_differently_ordered"],
            "n_pairs": pairs["n_pairs"],
            "frac_differently_ordered": pairs["fraction_differently_ordered"],
            "ens_mfe_spearman": agree["spearman"],
            "applicability": appl["overall"],
            "applicability_rules": ";".join(r["rule"] for r in appl["rules_fired"]),
            "curator_flagged": flagged,          # human priority only
            "needs_paper_check": False,          # set during reconciliation
        })
    return rank_rows(rows)


def rank_rows(rows):
    """Apply the fixed screening criterion: differently-ordered pairs desc, then variant
    count desc, then parent_row_id asc (deterministic). Curator flags / parent-in-database
    are intentionally NOT in the key."""
    rows.sort(key=lambda r: (-r["n_differently_ordered"], -r["n_variants"],
                             int(r["parent_row_id"])))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    return rows


def reconcile(clean: pd.DataFrame, aptadb_dir="data/private/aptadb"):
    """Cross-database reconciliation. Returns (aggregates dict, private detail DataFrame)."""
    ut = clean[clean["sequence"].astype(str) != ""].copy()
    ut["norm"] = ut["sequence"].map(_norm_seq)
    ut["pmid"] = ut["pubmed_link"].map(_pmid)

    apt_seqs, apt_len, apt_pmids = {}, {}, set()
    files = {Path(f).name: f for f in glob.glob(str(Path(aptadb_dir) / "*.csv"))}
    if "aptamer.csv" in files:
        a = pd.read_csv(files["aptamer.csv"], encoding="latin-1", dtype=str,
                        keep_default_na=False)
        for r in a.itertuples():
            ns = _norm_seq(getattr(r, "Sequence", "") or "")
            if ns:
                apt_seqs.setdefault(ns, getattr(r, "Apta_index", ""))
                try:
                    apt_len[ns] = int(float(getattr(r, "Length", "") or 0)) or apt_len.get(ns)
                except (ValueError, TypeError):
                    pass
    if "interaction.csv" in files:
        it = pd.read_csv(files["interaction.csv"], encoding="latin-1", dtype=str,
                         keep_default_na=False)
        if "Sequence" in it.columns:
            for s in it["Sequence"]:
                ns = _norm_seq(s)
                if ns:
                    apt_seqs.setdefault(ns, "")
        pmid_col = next((c for c in it.columns if "pubmed" in c.lower()), None)
        if pmid_col:
            for v in it[pmid_col]:
                m = re.search(r"(\d{6,})", str(v))
                if m:
                    apt_pmids.add(m.group(1))

    detail = []
    seq_match = pmid_match = length_disc = 0
    for r in ut.itertuples():
        in_apt = r.norm in apt_seqs
        pmid_in = (r.pmid in apt_pmids) if r.pmid else False
        disc = ""
        if in_apt:
            seq_match += 1
            try:
                utlen = int(r.seq_len_parsed)
            except (ValueError, TypeError):
                utlen = len(r.norm)
            al = apt_len.get(r.norm)
            if al and al != utlen:
                length_disc += 1
                disc = f"length UT={utlen} AptaDB={al}"
        if pmid_in:
            pmid_match += 1
        if in_apt or pmid_in:
            detail.append({"row_id": r.row_id, "serial": r.serial,
                           "seq_match": in_apt, "pmid_match": pmid_in,
                           "discrepancy": disc})
    agg = {
        "ut_sequences": int(len(ut)),
        "aptadb_sequences": int(len(apt_seqs)),
        "aptadb_pmids": int(len(apt_pmids)),
        "exact_sequence_matches": int(seq_match),
        "pmid_matches": int(pmid_match),
        "length_discrepancies": int(length_disc),
    }
    return agg, pd.DataFrame(detail)


def _write_ut_leads_doc(ranked, needs_reading_count, out_doc):
    L = [f"# UTexas screened leads (label-blind)\n",
         f"> {DISCLAIMER}\n",
         "A high rank means **more potential information** (the ensemble and MFE scores "
         "order the measured truncations differently), **not better binding**. Ranking "
         f"criterion (fixed before running): {SCREEN_CRITERION}.\n",
         f"Screenable parents (a parent with >=1 in-database substring child): "
         f"**{len(ranked)}**. Leads needing paper reading (curator-flagged, no in-database "
         f"parent): **{needs_reading_count}**.\n",
         "| rank | parent_serial | DOI | type | parent_len | #variants | "
         "diff-ordered pairs | frac | ens~MFE Spearman | applicability | curator-flagged |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in ranked:
        sp = "n/a" if r["ens_mfe_spearman"] is None else f"{r['ens_mfe_spearman']:.2f}"
        L.append(
            f"| {r['rank']} | {r['parent_serial']} | {r['doi']} | {r['type']} | "
            f"{r['parent_len']} | {r['n_variants']} | {r['n_differently_ordered']}/"
            f"{r['n_pairs']} | {r['frac_differently_ordered']:.2f} | {sp} | "
            f"{r['applicability']} | {r['curator_flagged']} |"
        )
    L.append("\nCurator flags and parent-in-database are shown for human prioritization "
             "only; they are NOT part of the rank. Leads marked `needs_paper_check` had a "
             "cross-database discrepancy (see docs/DATABASE_RECONCILIATION.md).\n")
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")


def _write_recon_doc(agg, out_doc):
    L = [f"# UTexas <-> AptaDB reconciliation (aggregates only)\n",
         "> AptaDB is all-rights-reserved; only aggregate counts appear here. Per-lead "
         "detail is written to `data/private/` (gitignored). No sequences or affinity "
         "values from AptaDB are reproduced.\n",
         f"- UTexas sequences (non-empty): {agg['ut_sequences']}",
         f"- AptaDB distinct normalized sequences: {agg['aptadb_sequences']}",
         f"- AptaDB distinct PMIDs: {agg['aptadb_pmids']}",
         f"- Exact normalized-sequence matches (UTexas rows found in AptaDB): "
         f"{agg['exact_sequence_matches']}",
         f"- PMID matches (UTexas rows whose PMID appears in AptaDB): {agg['pmid_matches']}",
         f"- Length discrepancies among sequence matches: {agg['length_discrepancies']} "
         "(these leads are marked `needs paper check`).\n"]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")


def screen(clean_path=CLEAN_PATH, leads_path=LEADS_PATH,
           diag_path="configs/diagnostics.yaml", aptadb_dir="data/private/aptadb",
           cfg_path="config.yaml", out_doc=UT_LEADS_DOC, recon_doc=RECON_DOC):
    """Run coordinate-only screening + reconciliation; write the docs; return a summary."""
    clean = pd.read_csv(clean_path, dtype=str, keep_default_na=False)
    leads = pd.read_csv(leads_path, dtype=str, keep_default_na=False)
    cfg = load_config(cfg_path)
    ranked = screen_parents(clean, leads, cfg, diag_path)

    agg, detail = {}, pd.DataFrame()
    if Path(aptadb_dir).exists():
        agg, detail = reconcile(clean, aptadb_dir)
        if len(detail):
            Path(RECON_DETAIL_PRIVATE).parent.mkdir(parents=True, exist_ok=True)
            detail.to_csv(RECON_DETAIL_PRIVATE, index=False)  # gitignored
        disc_rowids = set(detail[detail["discrepancy"].astype(str) != ""]["row_id"].astype(str)) \
            if len(detail) else set()
        for r in ranked:
            if str(r["parent_row_id"]) in disc_rowids:
                r["needs_paper_check"] = True
        _write_recon_doc(agg, recon_doc)

    needs_reading = int((leads["needs_paper_reading"] == "True").sum())
    _write_ut_leads_doc(ranked, needs_reading, out_doc)

    top = [{"rank": r["rank"], "doi": r["doi"], "parent_serial": r["parent_serial"],
            "n_differently_ordered": r["n_differently_ordered"],
            "n_variants": r["n_variants"], "applicability": r["applicability"]}
           for r in ranked[:15]]
    return {
        "screenable_parents": len(ranked),
        "needs_paper_reading": needs_reading,
        "reconciliation": agg,
        "top_leads": top,
        "criterion": SCREEN_CRITERION,
    }
