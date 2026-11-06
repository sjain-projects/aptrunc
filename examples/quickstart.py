"""aptrunc quickstart: the Python API on the toy stem-loop (no labels).

This mirrors the CLI (`aptrunc run` / `aptrunc disagree` / `aptrunc screen`) using the
library directly, so you can see exactly which functions each command calls. Everything
here is a structural PREDICTION and uses no binding labels.

Run from anywhere:
    .venv/bin/python examples/quickstart.py
"""

from pathlib import Path

from aptrunc import disagree, pipeline, screen
from aptrunc.config import load_config
from aptrunc.diagnostics import load_diagnostics

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAA"  # a small DNA stem-loop (data/toy)


def main():
    cfg = load_config(ROOT / "config.yaml")
    cfg.folding.kind_default = "DNA"  # DNA and RNA are never mixed
    diag = load_diagnostics(str(ROOT / "configs" / "diagnostics.yaml"))

    # 1) Score every terminal truncation by BOTH methods (same call as `aptrunc run`).
    parent_fold, cand = pipeline.score_all_candidates(cfg, TOY)
    print(
        f"scored {len(cand)} candidates of a {len(TOY)}-nt parent "
        f"(folded with {parent_fold.param_set})"
    )

    # 2) Rank + shortlist by the ensemble score (lower predicted disruption = better).
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    shortlist = pipeline.build_shortlist(cfg, cand, "D_ensemble", ens)
    lead = ens["lead"]
    print(
        "leading candidate:",
        "knee" if lead["has_knee"] else "fallback (not a detected knee)",
        "| prominence",
        round(lead["prominence"], 3),
    )
    print(
        "top shortlist (start-end, length):",
        [(r["start"], r["end"], r["length"]) for r in shortlist[:3]],
    )

    # 3) Headline ensemble-vs-MFE disagreement (same definition as `aptrunc disagree`).
    head = disagree.headline_disagreement(
        cand["D_ensemble"].to_numpy(),
        cand["D_mfe"].to_numpy(),
        seed=diag.seed,
        threshold=diag.pair_sample_threshold,
        sample_size=diag.pair_sample_size,
    )
    print(
        f"headline disagreement = {head['score']:.3f} "
        "(0 = identical ranking, 1 = fully reversed)"
    )

    # 4) Screen two candidate parents the way `aptrunc screen` does (label-free):
    #    with measured-variant coordinates it ranks on differently-ordered variant
    #    pairs; without them it falls back to the headline disagreement.
    cands = [
        {"id": "toy_with_variants", "kind": "DNA", "sequence": TOY,
         "variants": [(1, 18), (4, 21)]},
        {"id": "toy_no_variants", "kind": "DNA", "sequence": TOY, "variants": None},
    ]
    ranked = screen.rank_results([screen.screen_one(cfg, c, diag) for c in cands])
    for r in ranked:
        print(
            f"screen rank {r['rank']}: {r['id']} "
            f"score={r['screening_score']:.3f} ({r['screening_basis']})"
        )

    print("\nDone. This is a structural prediction and shows no binding.")


if __name__ == "__main__":
    main()
