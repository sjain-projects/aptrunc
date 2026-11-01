"""Phase C4: predicted melting midpoint (Tm) from a folding temperature sweep.

A LABEL-FREE structural diagnostic. We fold a sequence across a temperature sweep
(reusing the existing ``fold`` seam, which caches per temperature) and track its
"foldedness" theta(T) = 1 - mean(P_unpaired) = the expected fraction of nucleotides that
are base-paired. The **predicted melting midpoint** is the temperature where theta crosses
the midpoint between its low- and high-temperature plateaus. This is a property of the
predicted secondary-structure ensemble only; it is NOT a measured melting temperature and
says nothing about binding.

Direction note: this is independent of the disruption score. It is offered as context
(how thermally stable the predicted fold is, and how a truncation shifts that), not as a
ranking signal.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .config import load_config
from .fold import fold
from .generate import retained_indices

DISCLAIMER = ("Computer predictions of folding. They do not show that a shortened "
              "aptamer binds its target. The predicted melting midpoint is a property of "
              "the predicted structure, not a measured melting temperature.")
# sweep: 10..90 C in 5 C steps (ViennaRNA accepts arbitrary temperatures)
DEFAULT_SWEEP = tuple(float(t) for t in range(10, 91, 5))
WEAK_TRANSITION = 0.05  # amplitude below this => no clear melting midpoint


def foldedness(pf) -> float:
    """Expected fraction of nucleotides base-paired = 1 - mean(P_unpaired), in [0, 1]."""
    return float(1.0 - pf.p_unpaired.mean())


def melting_curve(seq, kind="DNA", temps=DEFAULT_SWEEP, salt=None) -> list:
    """List of {temperature_C, foldedness} over the sweep (ascending temperature)."""
    return [
        {"temperature_C": float(t),
         "foldedness": round(foldedness(fold(seq, kind, float(t), salt)), 6)}
        for t in sorted(temps)
    ]


def predicted_tm(curve) -> dict:
    """Predicted melting midpoint from a curve. Tm = the (interpolated) temperature where
    foldedness first drops below (theta_min + theta_max)/2. Returns Tm (or None), the
    plateau values, and the transition amplitude."""
    temps = [c["temperature_C"] for c in curve]
    theta = [c["foldedness"] for c in curve]
    theta_hi = theta[0]          # low temperature => most folded
    theta_lo = theta[-1]         # high temperature => least folded
    amp = theta_hi - theta_lo
    mid = (theta_hi + theta_lo) / 2.0
    tm = None
    if amp >= WEAK_TRANSITION:
        for i in range(1, len(theta)):
            if theta[i] <= mid <= theta[i - 1] and theta[i - 1] != theta[i]:
                frac = (theta[i - 1] - mid) / (theta[i - 1] - theta[i])
                tm = temps[i - 1] + frac * (temps[i] - temps[i - 1])
                break
    return {
        "predicted_tm_C": None if tm is None else round(float(tm), 2),
        "foldedness_low_temp": round(theta_hi, 4),
        "foldedness_high_temp": round(theta_lo, 4),
        "transition_amplitude": round(amp, 4),
        "clear_transition": bool(amp >= WEAK_TRANSITION and tm is not None),
    }


def analyze(seq, kind="DNA", temps=DEFAULT_SWEEP, salt=None) -> dict:
    """Melting curve + predicted midpoint for one sequence."""
    curve = melting_curve(seq, kind, temps, salt)
    return {"kind": kind, "n": len(seq), "curve": curve, **predicted_tm(curve)}


def analyze_parent_and_leading(seq, kind, cfg, temps=DEFAULT_SWEEP) -> dict:
    """Predicted melting midpoint of the parent and of its leading (ensemble) truncation,
    with the shift. Reuses the pipeline to pick the leading candidate (no labels)."""
    from . import pipeline

    cfg.folding.kind_default = kind
    salt = cfg.folding.salt_molar
    parent = analyze(seq, kind, temps, salt)

    _pf, cand = pipeline.score_all_candidates(cfg, seq)
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    lr = cand.iloc[ens["leading_global"]]
    ridx = retained_indices(int(lr["start"]), int(lr["end"]))
    sub = "".join(seq[j] for j in ridx)
    leading = analyze(sub, kind, temps, salt)
    leading["location"] = {"start": int(lr["start"]), "end": int(lr["end"]),
                           "length": int(lr["length"])}

    shift = None
    if parent["predicted_tm_C"] is not None and leading["predicted_tm_C"] is not None:
        shift = round(leading["predicted_tm_C"] - parent["predicted_tm_C"], 2)
    return {"parent": parent, "leading": leading, "tm_shift_C": shift}


def figure(results: dict, path) -> str:
    """Melting curves (foldedness vs temperature) for each parent, Tm marked."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for pid, r in results.items():
        c = r["parent"]["curve"]
        xs = [p["temperature_C"] for p in c]
        ys = [p["foldedness"] for p in c]
        line, = ax.plot(xs, ys, "o-", ms=3, label=pid)
        tm = r["parent"]["predicted_tm_C"]
        if tm is not None:
            ax.axvline(tm, color=line.get_color(), ls="--", lw=1)
    ax.set_xlabel("folding temperature (C)", fontsize=11)
    ax.set_ylabel("predicted foldedness (fraction paired)", fontsize=11)
    ax.set_ylim(0, 1.02)
    ax.set_title("Predicted melting curves (dashed = predicted melting midpoint)\n"
                 "predicted structure only; not a measured melting temperature",
                 fontsize=10)
    ax.legend(fontsize=9)
    fig.tight_layout()
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    fig.savefig(str(Path(path).with_suffix(".svg")), bbox_inches="tight")
    plt.close(fig)
    return str(path)


def generate_report(cfg_path="config.yaml", data_dir="data",
                    out_doc="docs/MELTING.md", parents=("CAP", "BP60", "KAN")) -> str:
    """Predicted melting midpoint for the benchmark parents + their leading truncation."""
    from .pair_information import load_parent_seq

    results = {}
    for pid in parents:
        cfg = load_config(cfg_path)
        seq, name, kind = load_parent_seq(pid, data_dir)
        r = analyze_parent_and_leading(seq, kind, cfg)
        r["name"] = name
        results[pid] = r

    figure(results, str(Path(out_doc).parent / "melting_curves.png"))

    L = [
        "# Predicted melting midpoint (Tm) of the folded structure (label-free)\n",
        f"> {DISCLAIMER}\n",
        "Folding each sequence across a 10-90 C sweep, we track foldedness "
        "(the expected fraction of base-paired nucleotides) and read the **predicted "
        "melting midpoint** where foldedness crosses halfway between its low- and "
        "high-temperature plateaus. This is context on predicted thermal stability; it is "
        "NOT a measured Tm and is not used to rank truncations.\n",
        "![melting curves](melting_curves.png)\n",
        "| parent | kind | n | parent Tm (predicted) | leading trunc | leading Tm | "
        "Tm shift | parent transition amp |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for pid, r in results.items():
        p, lead = r["parent"], r["leading"]
        ptm = "n/a" if p["predicted_tm_C"] is None else f"{p['predicted_tm_C']:.1f} C"
        ltm = "n/a" if lead["predicted_tm_C"] is None else f"{lead['predicted_tm_C']:.1f} C"
        loc = lead["location"]
        shift = "n/a" if r["tm_shift_C"] is None else f"{r['tm_shift_C']:+.1f} C"
        L.append(
            f"| {pid} | {p['kind']} | {p['n']} | {ptm} | "
            f"{loc['start']}-{loc['end']} (len {loc['length']}) | {ltm} | {shift} | "
            f"{p['transition_amplitude']:.3f} |"
        )
    L += [
        "\n## Honest reading\n",
        "- A positive Tm shift means the leading truncation is predicted to be MORE "
        "thermally stable than the parent; a negative shift, less. A small transition "
        "amplitude means the predicted fold barely melts over the sweep, so the midpoint "
        "is ill-defined (reported as n/a).",
        "- This is a prediction about secondary structure, not a measurement and not "
        "evidence about binding. CAP and BP60 also carry a G-quadruplex applicability flag "
        "(docs/APPLICABILITY.md): the canonical model may not capture their real fold, so "
        "their predicted melting midpoints should be read with that caveat.\n",
        "Regenerate with `aptrunc melting --all`.\n",
    ]
    Path(out_doc).parent.mkdir(parents=True, exist_ok=True)
    Path(out_doc).write_text("\n".join(L) + "\n")
    return str(out_doc)


def main(argv=None):
    """`python -m aptrunc.melting` writes docs/MELTING.md + docs/melting_curves.png."""
    path = generate_report()
    print(f"wrote {path} and docs/melting_curves.png")


if __name__ == "__main__":
    main()
