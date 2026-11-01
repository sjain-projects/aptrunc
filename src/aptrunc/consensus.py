"""Phase C3: consensus ranking across folding temperatures (label-free).

The default pipeline ranks truncations at one folding temperature (37 C). A single
condition can be fragile: a candidate that looks best at 37 C may not at 25 C. This
module re-scores the SAME terminal candidates at several temperatures and ranks them by a
CONSENSUS (mean rank across conditions), then reports how much the consensus shortlist
agrees with the single-condition (37 C) shortlist. It reuses the existing
fold/score/select pipeline unchanged and reads NO outcome label / affinity value.

Candidate generation is identical across temperatures (same sequence, same min_length),
so the candidate tables align row-for-row and ranks can be averaged by index.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import pipeline
from .config import load_config

DISCLAIMER = ("Computer predictions of folding. They do not show that a shortened "
              "aptamer binds its target.")
CONSENSUS_TEMPERATURES = (25.0, 30.0, 37.0, 42.0)
SINGLE_CONDITION_TEMP = 37.0


def _score_at(cfg, seq, kind, temp):
    """Score all candidates at one temperature; return (cand_df, ensemble_analysis).
    Saves/restores the cfg folding fields so the caller's cfg is unchanged."""
    k0, t0 = cfg.folding.kind_default, cfg.folding.temperature_C
    cfg.folding.kind_default = kind
    cfg.folding.temperature_C = float(temp)
    try:
        _pf, cand = pipeline.score_all_candidates(cfg, seq)
        ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    finally:
        cfg.folding.kind_default, cfg.folding.temperature_C = k0, t0
    return cand, ens


def _dedup_top(order, starts, ends, size):
    """Top-``size`` candidate indices in ``order``, de-duplicated within 1 nt at both
    ends (same display rule as pipeline.build_shortlist)."""
    picked = []
    for gi in order:
        s, e = int(starts[gi]), int(ends[gi])
        if any(abs(s - int(starts[p])) <= 1 and abs(e - int(ends[p])) <= 1
               for p in picked):
            continue
        picked.append(int(gi))
        if len(picked) >= size:
            break
    return picked


def consensus(cfg, seq, kind, temps=CONSENSUS_TEMPERATURES, shortlist_size=None):
    """Consensus ranking across temperatures. Returns (summary dict, per-candidate df)."""
    from scipy import stats

    temps = list(temps)
    size = shortlist_size or cfg.selection.shortlist_size
    per = {t: _score_at(cfg, seq, kind, t) for t in temps}
    base_cand, base_ens = per[SINGLE_CONDITION_TEMP]
    starts = base_cand["start"].to_numpy()
    ends = base_cand["end"].to_numpy()

    ranks_m = np.stack([per[t][1]["ranks"] for t in temps], axis=1)   # (N, T)
    dnorm_m = np.stack([per[t][1]["D_norm"] for t in temps], axis=1)  # (N, T)
    mean_rank = ranks_m.mean(axis=1)
    mean_dnorm = dnorm_m.mean(axis=1)

    # consensus order: mean rank asc, then mean normalized D asc, then (a, b)
    cons_order = np.lexsort((base_cand["b"].to_numpy(), base_cand["a"].to_numpy(),
                             mean_dnorm, mean_rank))
    cons_rank = np.empty(len(cons_order), int)
    cons_rank[cons_order] = np.arange(1, len(cons_order) + 1)

    # per-candidate count of how many conditions rank it in that condition's top-`size`
    in_top = np.zeros(len(base_cand), int)
    for ti, t in enumerate(temps):
        top_idx = set(np.argsort(ranks_m[:, ti])[:size].tolist())
        for gi in top_idx:
            in_top[gi] += 1

    cons_picks = _dedup_top(cons_order, starts, ends, size)
    single_short = pipeline.build_shortlist(cfg, base_cand, "D_ensemble", base_ens)[:size]
    single_keys = {(d["start"], d["end"]) for d in single_short}
    cons_keys = {(int(starts[gi]), int(ends[gi])) for gi in cons_picks}
    overlap = len(cons_keys & single_keys) / max(1, len(single_keys))

    def _loc(gi):
        r = base_cand.iloc[gi]
        return {"start": int(r["start"]), "end": int(r["end"]), "length": int(r["length"])}

    leading_single = int(base_ens["leading_global"])
    leading_cons = int(cons_order[0])
    # Spearman of consensus mean rank vs the single-condition rank (over all candidates)
    sp = float(stats.spearmanr(mean_rank, base_ens["ranks"]).statistic)

    # per-temperature leading candidate (knee/fallback) — stability of the single pick
    per_temp_leading = {
        f"{t:g}C": _loc(int(per[t][1]["leading_global"])) for t in temps
    }

    df = base_cand[["a", "b", "start", "end", "length", "length_reduction"]].copy()
    for ti, t in enumerate(temps):
        df[f"D_norm_{t:g}C"] = np.round(dnorm_m[:, ti], 6)
    df["mean_rank"] = np.round(mean_rank, 3)
    df["consensus_rank"] = cons_rank
    df["in_top_conditions"] = in_top
    df = df.sort_values("consensus_rank").reset_index(drop=True)

    summary = {
        "disclaimer": DISCLAIMER,
        "kind": kind,
        "n": len(seq),
        "temperatures_C": temps,
        "single_condition_C": SINGLE_CONDITION_TEMP,
        "shortlist_size": size,
        "consensus_shortlist": [
            {**_loc(gi), "mean_rank": round(float(mean_rank[gi]), 3),
             "mean_D_norm": round(float(mean_dnorm[gi]), 6),
             "in_top_conditions": int(in_top[gi])}
            for gi in cons_picks
        ],
        "single_condition_shortlist": [
            {"start": d["start"], "end": d["end"], "length": d["length"]}
            for d in single_short
        ],
        "shortlist_overlap_fraction": round(overlap, 3),
        "spearman_consensus_vs_single": round(sp, 4),
        "leading_single_condition": _loc(leading_single),
        "leading_consensus": _loc(leading_cons),
        "leading_agrees": _loc(leading_single) == _loc(leading_cons),
        "per_temperature_leading": per_temp_leading,
    }
    return summary, df


def run_consensus(seq, name, pid, cfg, outdir, temps=CONSENSUS_TEMPERATURES) -> dict:
    """Compute the consensus for one parent and write consensus.json + CSV to outdir."""
    summary, df = consensus(cfg, seq, cfg.folding.kind_default, temps)
    summary["parent_id"] = pid
    summary["name"] = name
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    df.to_csv(outdir / "consensus_candidates.csv", index=False)
    (outdir / "consensus.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def generate_report(cfg_path="config.yaml", data_dir="data",
                    out_doc="docs/CONSENSUS.md", parents=("CAP", "BP60", "KAN")) -> str:
    """Run consensus for the benchmark parents and write docs/CONSENSUS.md."""
    from .pair_information import load_parent_seq

    rows = []
    for pid in parents:
        cfg = load_config(cfg_path)
        seq, name, kind = load_parent_seq(pid, data_dir)
        cfg.folding.kind_default = kind
        summary, _df = consensus(cfg, seq, kind)
        summary["parent_id"] = pid
        summary["name"] = name
        rows.append(summary)

    temps = rows[0]["temperatures_C"]
    L = [
        "# Consensus ranking across folding temperatures (label-free)\n",
        f"> {DISCLAIMER}\n",
        "The default pipeline ranks truncations at one temperature "
        f"({SINGLE_CONDITION_TEMP:g} C). Here the same candidates are re-scored at "
        f"{', '.join(f'{t:g}' for t in temps)} C and ranked by a **consensus** (mean rank "
        "across temperatures). `overlap` is the fraction of the single-condition top-"
        f"{rows[0]['shortlist_size']} shortlist that the consensus keeps; `Spearman` "
        "compares the consensus order to the single-condition order over ALL candidates. "
        "No temperature was tuned; this only reports stability of the predicted "
        "shape-change ranking.\n",
        "| parent | kind | n | single-cond leading | consensus leading | agree? | "
        "overlap | Spearman |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        ls = r["leading_single_condition"]
        lc = r["leading_consensus"]
        L.append(
            f"| {r['parent_id']} | {r['kind']} | {r['n']} | "
            f"{ls['start']}-{ls['end']} | {lc['start']}-{lc['end']} | "
            f"{'yes' if r['leading_agrees'] else 'no'} | "
            f"{r['shortlist_overlap_fraction']:.2f} | "
            f"{r['spearman_consensus_vs_single']:.3f} |"
        )
    L.append("\n## Per-temperature leading candidate (stability of the single pick)\n")
    for r in rows:
        cells = "; ".join(f"{t}: {loc['start']}-{loc['end']}"
                          for t, loc in r["per_temperature_leading"].items())
        L.append(f"- **{r['parent_id']}**: {cells}")
    L.append("")
    L.append("## Honest reading\n")
    L.append(
        "- A high overlap and a leading candidate that AGREES between the consensus and "
        "the single condition mean the recommendation is stable to temperature; a low "
        "overlap or a disagreeing leader is a caveat on any single-temperature result.\n"
        "- The consensus is a robustness aid, not a better predictor: it still uses only "
        "predicted secondary structure and says nothing about binding.\n"
    )
    L.append("Regenerate with `python -m aptrunc.consensus` or "
             "`aptrunc run --parent <ID> --consensus`.\n")
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.consensus` writes docs/CONSENSUS.md."""
    path = generate_report()
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
