"""Task 3: candidate-parent screening tool (label-free).

`aptrunc screen --candidates candidates.csv` ranks candidate parents by how much
the ensemble and MFE predicted-disruption scores DISAGREE about their truncations.
The goal is to pick, BEFORE any labels are seen, parents at coordinates where the
two scores could actually separate -- the fix for the near-zero power documented in
docs/PAIR_INFORMATION.md.

Screening criterion (fixed in advance; see ``RULE_TEXT``):
  * if measured-variant coordinates are given, the score is the FRACTION of measured
    variant pairs the two scores order differently (Task 2);
  * otherwise it is the headline disagreement over all enumerated candidates (Task 1).
Higher = ranked earlier; ties broken by id. Both are disagreement fractions in [0, 1],
so candidates with and without variants are comparable. The integer count of
differently-ordered pairs is also reported.

This uses NO outcome labels. It does NOT guarantee that a highly-ranked parent will be
informative about function; it only selects coordinates where the two scores could
disagree.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from . import disagree, pair_information, viz  # noqa: E402
from .cli import validate_sequence  # noqa: E402
from .config import load_config  # noqa: E402
from .diagnostics import DiagnosticsCfg, load_diagnostics  # noqa: E402

DISCLAIMER = (
    "Label-free diagnostic. This does not show that any scoring method predicts "
    "function."
)

RULE_TEXT = (
    "Rank candidate parents by ensemble-vs-MFE disagreement. When measured-variant "
    "coordinates are provided, the screening score is the fraction of measured "
    "variant pairs the two scores order differently; otherwise it is the headline "
    "disagreement over all enumerated candidates. Higher is ranked earlier; ties "
    "are broken by id. This rule must be fixed and recorded BEFORE anyone looks at "
    "labels for a new parent."
)

REQUIRED_COLS = {"id", "kind", "sequence"}
_RANK_COLS = [
    "rank", "id", "kind", "n", "n_candidates", "screening_score", "screening_basis",
    "has_variants", "n_variants", "n_differently_ordered",
    "fraction_differently_ordered", "headline_disagreement", "spearman", "kendall",
    "pareto_jaccard", "top5_overlap", "top10_overlap", "top20_overlap",
]


def parse_variants_spec(spec):
    """Parse 'start-end;start-end' into a list of (start, end) 1-based pairs, or
    None if empty. Raises ValueError on a malformed entry."""
    spec = (spec or "").strip()
    if not spec:
        return None
    out = []
    for part in spec.split(";"):
        part = part.strip()
        if not part:
            continue
        if part.count("-") != 1:
            raise ValueError(f"bad variant spec {part!r}; expected 'start-end'")
        a, b = part.split("-")
        try:
            start, end = int(a), int(b)
        except ValueError:
            raise ValueError(f"bad variant spec {part!r}; start/end must be integers")
        if start < 1 or end < start:
            raise ValueError(f"bad variant coordinates {part!r} (need 1 <= start <= end)")
        out.append((start, end))
    return out or None


def load_candidates(path, min_length: int):
    """Read and validate the candidates CSV. Returns a list of dicts
    {id, kind, sequence, variants}. Raises ValueError on invalid input."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError("candidates CSV is empty")
    cols = {c.strip() for c in rows[0].keys() if c}
    missing = REQUIRED_COLS - cols
    if missing:
        raise ValueError(f"candidates CSV missing columns: {sorted(missing)}")

    out = []
    seen_ids = set()
    for r in rows:
        cid = (r.get("id") or "").strip()
        kind = (r.get("kind") or "").strip().upper()
        seq = (r.get("sequence") or "").strip().upper()
        if not cid:
            raise ValueError("a candidate row has an empty id")
        if cid in seen_ids:
            raise ValueError(f"duplicate candidate id {cid!r}")
        seen_ids.add(cid)
        if kind not in ("DNA", "RNA"):
            raise ValueError(f"{cid}: kind must be DNA or RNA (got {kind!r})")
        seq = validate_sequence(seq, kind, min_length)  # alphabet/length checks
        variants = parse_variants_spec(r.get("measured_variants", ""))
        if variants:
            for start, end in variants:
                if end > len(seq):
                    raise ValueError(
                        f"{cid}: variant {start}-{end} exceeds sequence length {len(seq)}"
                    )
        out.append({"id": cid, "kind": kind, "sequence": seq, "variants": variants})
    return out


def screen_one(cfg, cand: dict, diag: DiagnosticsCfg) -> dict:
    """Compute the Task-1 metrics (and, if variants are given, the Task-2
    differently-ordered-pair count) for one candidate parent, plus the screening
    score and basis."""
    seq, kind = cand["sequence"], cand["kind"]
    cfg.folding.kind_default = kind
    _, _, _, _, metrics = disagree.analyze(cfg, seq, diag)
    headline = metrics["headline_disagreement"]["score"]
    row = {
        "id": cand["id"],
        "kind": kind,
        "n": len(seq),
        "n_candidates": metrics["headline_disagreement"]["n_candidates"],
        "headline_disagreement": headline,
        "spearman": metrics["rank_correlation"]["spearman"],
        "kendall": metrics["rank_correlation"]["kendall"],
        "pareto_jaccard": metrics["pareto_frontier_jaccard"]["jaccard"],
        "top5_overlap": metrics["topk_overlap"]["5"]["overlap_fraction"],
        "top10_overlap": metrics["topk_overlap"]["10"]["overlap_fraction"],
        "top20_overlap": metrics["topk_overlap"]["20"]["overlap_fraction"],
    }
    variants = cand.get("variants")
    if variants:
        coords = pd.DataFrame(variants, columns=["start", "end"])
        coords.insert(0, "variant_id", [f"v{i + 1}" for i in range(len(coords))])
        vdf = pair_information.variant_scores(
            seq, coords, kind, cfg.folding.temperature_C, cfg.folding.salt_molar
        )
        pairs = pair_information.differently_ordered_pairs(vdf)
        row.update(
            {
                "has_variants": True,
                "n_variants": pairs["n_variants"],
                "n_differently_ordered": pairs["n_differently_ordered"],
                "fraction_differently_ordered": pairs["fraction_differently_ordered"],
                "screening_basis": "differently_ordered_pairs",
                "screening_score": pairs["fraction_differently_ordered"],
            }
        )
    else:
        row.update(
            {
                "has_variants": False,
                "n_variants": 0,
                "n_differently_ordered": None,
                "fraction_differently_ordered": None,
                "screening_basis": "headline_disagreement",
                "screening_score": headline,
            }
        )
    return row


def rank_results(results: list) -> list:
    """Sort by screening score descending, ties broken by id ascending, and add a
    1-based ``rank``. Pure (no folding) so it is directly unit-tested."""
    ordered = sorted(results, key=lambda r: (-float(r["screening_score"]), str(r["id"])))
    for i, r in enumerate(ordered, 1):
        r["rank"] = i
    return ordered


def run_screen(cfg, candidates_path, out, diag: DiagnosticsCfg = None, progress=False):
    """Screen every candidate in the CSV, write the ranked CSV + figure + JSON,
    and return the ranked list."""
    diag = diag or load_diagnostics()
    cands = load_candidates(candidates_path, cfg.candidates.min_length)
    results = [screen_one(cfg, c, diag) for c in cands]
    ranked = rank_results(results)

    outdir = Path(out)
    outdir.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(ranked)
    df = df[[c for c in _RANK_COLS if c in df.columns]]
    df.to_csv(outdir / "screen_ranking.csv", index=False)

    fig = viz.screen_ranking_fig(ranked)
    fig.savefig(outdir / "screen_ranking.png", dpi=120)
    plt.close(fig)

    (outdir / "screen.json").write_text(
        json.dumps(
            {"disclaimer": DISCLAIMER, "rule": RULE_TEXT, "ranked": ranked}, indent=2
        )
    )
    return ranked


def generate_report(
    cfg_path: str = "config.yaml",
    diagnostics_path: str = "configs/diagnostics.yaml",
    example: str = "examples/candidates_example.csv",
    out_doc: str = "docs/PARENT_SELECTION.md",
) -> str:
    """Write docs/PARENT_SELECTION.md: the rule, caveats, and the example ranking."""
    cfg = load_config(cfg_path)
    diag = load_diagnostics(diagnostics_path)
    cands = load_candidates(example, cfg.candidates.min_length)
    ranked = rank_results([screen_one(cfg, c, diag) for c in cands])

    lines = []
    lines.append(
        "# Selecting new benchmark parents by ensemble-vs-MFE disagreement "
        "(label-free)\n"
    )
    lines.append(f"> {DISCLAIMER}\n")
    lines.append(
        "## The screening rule (fix and record this BEFORE seeing any labels)\n"
    )
    lines.append(RULE_TEXT + "\n")
    lines.append(
        "Why this rule: at the measured coordinates, only variant pairs the ensemble "
        "and MFE scores order DIFFERENTLY can move the ensemble-minus-MFE pairwise "
        "concordance (see `docs/PAIR_INFORMATION.md`). A parent whose coordinates "
        "produce many differently-ordered pairs gives the study room to separate the "
        "two methods; a parent where the two scores agree everywhere cannot, whatever "
        "its labels turn out to be.\n"
    )
    lines.append("## How to run\n")
    lines.append(
        "```\naptrunc screen --candidates examples/candidates_example.csv "
        "--out results/screen\n```\n"
    )
    lines.append(
        "The candidates CSV has columns `id, kind, sequence` and an optional "
        "`measured_variants` column of `start-end;start-end` 1-based coordinate "
        "pairs. Output: a ranked `screen_ranking.csv` and a `screen_ranking.png`.\n"
    )
    lines.append(
        "## Example ranking (the 3 synthetic parents in "
        "examples/candidates_example.csv)\n"
    )
    lines.append(
        "| rank | id | basis | screening score | #variants | differently-ordered | "
        "headline |"
    )
    lines.append("|---|---|---|---|---|---|---|")
    for r in ranked:
        if r["n_differently_ordered"] is None:
            dj = "-"
        else:
            npairs = r["n_variants"] * (r["n_variants"] - 1) // 2
            dj = f"{r['n_differently_ordered']}/{npairs}"
        lines.append(
            f"| {r['rank']} | {r['id']} | {r['screening_basis']} | "
            f"{r['screening_score']:.4f} | {r['n_variants']} | {dj} | "
            f"{r['headline_disagreement']:.4f} |"
        )
    lines.append("")
    lines.append(
        "These parents are synthetic (not real aptamers); the table only shows that "
        "the tool runs and produces a ranking.\n"
    )
    lines.append("## Caveats\n")
    lines.append(
        "- **Fix the rule before labels.** Record the screening criterion, the "
        "candidate list, and the resulting ranking BEFORE anyone looks at Kd for a "
        "new parent. Choosing parents after seeing labels would reintroduce the bias "
        "this is meant to avoid.\n"
        "- **Label-free, not a guarantee.** Screening on disagreement is label-free, "
        "but it does NOT guarantee a highly-ranked parent will be informative about "
        "function. It only finds coordinates where the two scores could disagree; "
        "whether that disagreement tracks binding is the open question a real "
        "evaluation would address.\n"
        "- Disagreement is a property of the two SCORES, not of biology.\n"
    )
    lines.append(
        'Regenerate with `python -c "from aptrunc import screen; '
        'screen.generate_report()"`.\n'
    )

    out = Path(out_doc)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines))
    return str(out)


def main(argv=None):
    """`python -m aptrunc.screen --candidates path [--out dir]`."""
    import argparse

    ap = argparse.ArgumentParser(prog="aptrunc-screen")
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--config", default="config.yaml")
    ap.add_argument("--diagnostics", default="configs/diagnostics.yaml")
    ap.add_argument("--out", default="results/screen")
    ap.add_argument("--min-length", type=int)
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    if args.min_length is not None:
        cfg.candidates.min_length = args.min_length
    diag = load_diagnostics(args.diagnostics)
    ranked = run_screen(cfg, args.candidates, args.out, diag)
    print(json.dumps({"out": args.out, "n": len(ranked)}, indent=2))


if __name__ == "__main__":
    main()
