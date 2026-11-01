"""Projected power of the PREREG decision rule as a function of the number of parents.

This is a SYNTHETIC projection. It reuses the real CAP/BP60 measured-variant
coordinates and their folded ensemble/MFE disruption scores (via
``powerstudy_rule.precompute``) but plants SYNTHETIC labels only. No real Kd / outcome
label is ever read. It answers one question:

    If a future evaluation had k parents that resemble CAP/BP60 and carry a planted
    ensemble-truth signal at a given noise level, how often would the exact PREREG rule
    return ``ensemble_supported``?

The rule is applied unchanged (imported from ``powerstudy_rule``): declare
``ensemble_supported`` only when every per-parent point difference (ensemble-minus-MFE
pair concordance) is > 0 AND the pooled variant-bootstrap 95% CI lower bound is > 0.

k parents are built by sampling parent TEMPLATES with replacement from {CAP, BP60}, so
the projection inherits the near-collinearity of the two scores on those coordinates.
That collinearity is exactly why the power stays low; the projection makes the scaling
explicit. Results feed the iGEM package figure (Phase B0) and docs/UT_POWER_PROJECTION.md
(Phase A5).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import yaml

from . import powerstudy_rule as psr

TEMPLATES = ("CAP", "BP60")
DEFAULT_KS = (2, 3, 4, 6, 8, 12, 16, 24, 32)
DEFAULT_NOISES = (0.0, 1.0, 2.0)
DEFAULT_SCENARIO = "ensemble_truth"
DEFAULT_N_SIMS = 400
DEFAULT_N_BOOT = 400
DEFAULT_SEED = 20261031

DISCLAIMER = (
    "Synthetic-data results show the method works under stated assumptions. They are "
    "not evidence about real aptamers."
)


def load_settings(diagnostics_path: str = "configs/diagnostics.yaml") -> dict:
    """Read the optional ``power_projection`` block from the diagnostics YAML.
    Missing file or block -> baked-in defaults. Nothing here reads a label."""
    out = {
        "ks": list(DEFAULT_KS),
        "noises": list(DEFAULT_NOISES),
        "scenario": DEFAULT_SCENARIO,
        "n_sims": DEFAULT_N_SIMS,
        "n_boot": DEFAULT_N_BOOT,
        "seed": DEFAULT_SEED,
    }
    p = Path(diagnostics_path)
    if p.exists():
        raw = yaml.safe_load(p.read_text()) or {}
        blk = raw.get("power_projection", {}) or {}
        if "seed" in raw:
            out["seed"] = int(raw["seed"])
        for key in ("n_sims", "n_boot", "seed"):
            if key in blk:
                out[key] = int(blk[key])
        if "scenario" in blk:
            out["scenario"] = str(blk["scenario"])
        if "parents" in blk:
            out["ks"] = [int(x) for x in blk["parents"]]
        if "noises" in blk:
            out["noises"] = [float(x) for x in blk["noises"]]
    if out["scenario"] not in psr.SCENARIOS:
        raise ValueError(f"power_projection scenario must be one of {psr.SCENARIOS}")
    if not out["ks"] or any(k < 2 for k in out["ks"]):
        raise ValueError("power_projection parents must all be >= 2")
    return out


def _template_bank(cfg, data_dir):
    """Precompute, per template, the fixed 37C (ens, mfe, length_frac) and M matrices."""
    data = psr.precompute(cfg, data_dir)
    bank = {}
    corrs = {}
    for pid in TEMPLATES:
        ens, mfe, lfrac, _lengths = data[pid]["by_temp"][37.0]
        bank[pid] = {
            "ens": ens,
            "mfe": mfe,
            "lfrac": lfrac,
            "n": data[pid]["n"],
            "M_ens": psr._M(ens),
            "M_mfe": psr._M(mfe),
        }
        corrs[pid] = float(np.corrcoef(ens, mfe)[0, 1])
    return bank, corrs


def _rate_for_cell(bank, k, scenario, noise, n_sims, n_boot, rng):
    """Projected ensemble_supported rate for k parents at one noise level."""
    pids = list(bank)
    hits = 0
    for _ in range(n_sims):
        chosen = rng.choice(len(pids), size=k)  # templates, with replacement
        parents, dp = [], []
        for ci in chosen:
            t = bank[pids[ci]]
            lab = psr._plant(scenario, t["ens"], t["mfe"], t["lfrac"], noise, rng)
            parents.append(
                {"lab": lab, "n": t["n"], "M_ens": t["M_ens"], "M_mfe": t["M_mfe"]}
            )
            dp.append(psr._point_dp(lab, t["M_ens"], t["M_mfe"]))
        (lo, _hi), _disc = psr._pooled_boot_ci(parents, n_boot, rng)
        if all(d > 0 for d in dp) and np.isfinite(lo) and lo > 0:
            hits += 1
    return hits / n_sims


def project(
    cfg,
    data_dir,
    ks=DEFAULT_KS,
    noises=DEFAULT_NOISES,
    scenario=DEFAULT_SCENARIO,
    n_sims=DEFAULT_N_SIMS,
    n_boot=DEFAULT_N_BOOT,
    seed=DEFAULT_SEED,
):
    """Project ensemble_supported rate over a grid of (#parents, noise).

    Returns a JSON-serializable dict. Deterministic given ``seed`` (one rng drives
    template choice, label planting and the bootstrap, consumed in a fixed order).
    """
    if not list(ks) or any(int(k) < 2 for k in ks):
        raise ValueError("number of parents (ks) must all be >= 2")
    if scenario not in psr.SCENARIOS:
        raise ValueError(f"scenario must be one of {psr.SCENARIOS}")
    bank, corrs = _template_bank(cfg, data_dir)
    rng = np.random.default_rng(seed)
    power = {}
    for noise in noises:
        row = {}
        for k in ks:
            row[str(int(k))] = round(
                _rate_for_cell(bank, int(k), scenario, float(noise),
                               n_sims, n_boot, rng),
                4,
            )
        power[_noise_key(noise)] = row
    return {
        "scenario": scenario,
        "templates": list(TEMPLATES),
        "n_fail_per_parent": psr.N_FAIL,
        "n_sims": int(n_sims),
        "n_boot": int(n_boot),
        "seed": int(seed),
        "ks": [int(k) for k in ks],
        "noises": [float(x) for x in noises],
        "correlations": {k: round(v, 3) for k, v in corrs.items()},
        "power": power,
        "disclaimer": DISCLAIMER,
    }


def _noise_key(noise) -> str:
    return f"noise_{float(noise):g}"


def write_json(result: dict, path) -> str:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(result, indent=2) + "\n")
    return str(path)


def figure(result: dict, path) -> str:
    """Power-projection curve: ensemble_supported rate vs number of parents, one line
    per noise level. Returns the path written."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ks = result["ks"]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for noise in result["noises"]:
        ys = [result["power"][_noise_key(noise)][str(int(k))] for k in ks]
        ax.plot(ks, ys, "o-", label=f"noise {noise:g} SD")
    ax.axhline(0.8, ls="--", c="gray", lw=1, label="0.80 target")
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("number of parents in the evaluation", fontsize=11)
    ax.set_ylabel("projected rate of ensemble_supported", fontsize=11)
    ax.set_title(
        "Projected power of the PREREG rule vs number of parents\n"
        "(synthetic labels on CAP/BP60-like parents; not evidence about real aptamers)",
        fontsize=10,
    )
    ax.legend(fontsize=8)
    fig.tight_layout()
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    svg = str(Path(path).with_suffix(".svg"))
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)
    return str(path)


def write_doc(result: dict, doc_path, fig_rel="ut_power_projection.png") -> str:
    """docs/UT_POWER_PROJECTION.md: the projection table + a plain-language reading."""
    ks = result["ks"]
    lines = [
        "# Projected power by number of parents (synthetic)\n",
        f"> {result['disclaimer']}\n",
        "> Generated by `python -m aptrunc.power_projection`. Seeded, reproducible. "
        f"{result['n_sims']} simulations/cell, {result['n_boot']} bootstrap "
        "resamples/sim. SYNTHETIC labels planted on the REAL CAP/BP60 coordinates; "
        "no real Kd is used.\n",
        "## What this projects",
        "Each simulation builds k parents by sampling templates with replacement from "
        f"{result['templates']} (Pearson r between the ensemble and MFE disruption "
        f"scores: CAP = {result['correlations']['CAP']:.3f}, "
        f"BP60 = {result['correlations']['BP60']:.3f}), plants a "
        f"**{result['scenario']}** signal with "
        f"{result['n_fail_per_parent']} failures per parent at the stated noise, then "
        "applies the exact PREREG rule (every per-parent point difference > 0 AND the "
        "pooled variant-bootstrap 95% CI lower bound > 0). The cell value is the "
        "fraction of simulations that return `ensemble_supported`.\n",
        "## Projected ensemble_supported rate\n",
        "| #parents | " + " | ".join(f"noise {n:g}" for n in result["noises"]) + " |",
        "|---|" + "---|" * len(result["noises"]),
    ]
    for k in ks:
        cells = " | ".join(
            f"{result['power'][_noise_key(n)][str(int(k))]:.3f}"
            for n in result["noises"]
        )
        lines.append(f"| {k} | {cells} |")
    lines += [
        f"\n![power projection]({fig_rel})\n",
        "## Plain-language reading",
        "- The two scores are nearly collinear on the CAP/BP60 measured coordinates, so "
        "each added parent of this kind carries little NEW information to separate "
        "ensemble from MFE. The rule also requires EVERY parent to point the same way, "
        "which gets harder, not easier, as parents are added when the per-parent signal "
        "is noisy.",
        "- The practical reading: raising power is less about adding more CAP/BP60-like "
        "parents and more about choosing parents where the two scores genuinely "
        "DISAGREE (high ensemble-vs-MFE disagreement, see docs/DISAGREEMENT.md and the "
        "screened UTexas leads in docs/UT_LEADS.md).",
        "- This is a property of the data and the rule, not a result about real binding. "
        "No real labels were used.",
    ]
    Path(doc_path).parent.mkdir(parents=True, exist_ok=True)
    Path(doc_path).write_text("\n".join(lines) + "\n")
    return str(doc_path)


def main(argv=None):
    """`python -m aptrunc.power_projection` -> docs/UT_POWER_PROJECTION.md + figure."""
    from .config import load_config

    root = Path(__file__).resolve().parents[2]
    cfg = load_config(root / "config.yaml")
    s = load_settings(root / "configs" / "diagnostics.yaml")
    result = project(
        cfg, root / "data", ks=s["ks"], noises=s["noises"], scenario=s["scenario"],
        n_sims=s["n_sims"], n_boot=s["n_boot"], seed=s["seed"],
    )
    docs = root / "docs"
    write_json(result, docs / "ut_power_projection.json")
    figure(result, docs / "ut_power_projection.png")
    write_doc(result, docs / "UT_POWER_PROJECTION.md")
    print("wrote docs/UT_POWER_PROJECTION.md, .png, .json")


if __name__ == "__main__":
    main()
