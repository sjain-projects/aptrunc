"""Task 5: SYNTHETIC dry-run evaluation report in the real layout.

Plants synthetic labels on the REAL CAP/BP60 coordinates (no real Kd), runs the
full PREREG v2 rules (preregeval), and renders the exact report layout the real
evaluation would use: per-parent table, pooled result with variant-level CI (and
a secondary pair-level CI), the decision label, the robustness label, the
length_only comparison, the within-parent-noise sentence (#5), the excluded-variant
list, and the PREREG limitations block -- with a SYNTHETIC banner on every section.
"""
from __future__ import annotations

import html
from pathlib import Path

import numpy as np

from . import preregeval as pe
from . import powerstudy_rule as pr

BANNER = "SYNTHETIC DRY RUN, NOT REAL RESULTS"
INTERVALS_SENTENCE = (
    "These intervals reflect within-parent noise only; with 2 parents they do NOT "
    "show the result generalizes to other aptamers.")
LIMITATIONS = [
    "n = 2 primary parents; low power; 'no detectable difference' is a likely outcome.",
    "Published truncation series were designed using Mfold/MFE-style intuition "
    "(selection bias toward MFE).",
    "Secondary structure only; 'predicted disruption' wording, not measured structure.",
    "Kd error bars (and BP34's very large one) are not used in labeling.",
]
SETTINGS = [("primary", 37.0, 15), ("min_length=20", 37.0, 20),
            ("min_length=25", 37.0, 25), ("temperature=25C", 25.0, 15)]


def _scores_at(data, labels, pid, temp, ml):
    ens, mfe, lfrac, lengths = data[pid]["by_temp"][temp]
    mask = lengths >= ml
    coords = data[pid]["coords"]
    excluded = [(coords[k][0], f"length {int(lengths[k])} < min_length {ml}")
                for k in range(len(mask)) if not mask[k]]
    return pe.ParentScores(
        pid=pid, labels=np.array(labels[pid])[mask],
        scores={"ensemble": ens[mask], "mfe": mfe[mask], "length_only": lfrac[mask]},
        excluded=excluded,
        included_ids=[coords[k][0] for k in range(len(mask)) if mask[k]])


def build_dryrun(cfg, data_dir, seed=20261031, scenario="ensemble_truth", noise=1.0):
    data = pr.precompute(cfg, data_dir)
    rng = np.random.default_rng(seed)
    labels = {}
    for pid, P in data.items():
        ens, mfe, lfrac, _ = P["by_temp"][37.0]
        labels[pid] = pr._plant(scenario, ens, mfe, lfrac, noise, rng).tolist()

    prim = [_scores_at(data, labels, pid, 37.0, 15) for pid in data]
    nboot = cfg.evaluation.bootstrap_resamples_sim
    per = {ps.pid: pe.parent_concordances(ps) for ps in prim}
    dp = {pid: per[pid]["ensemble"] - per[pid]["mfe"] for pid in per}
    ci_var = pe.bootstrap_pooled_diff(prim, "ensemble", "mfe", nboot, cfg.seed, "variant")
    ci_pair = pe.bootstrap_pooled_diff(prim, "ensemble", "mfe", nboot, cfg.seed, "pair")
    label, _ = pe.decide(prim, (ci_var[0], ci_var[1]))

    pooled_primary = pe.pooled_pairweighted_diff(prim, "ensemble", "mfe")
    sens = []
    for name, t, ml in SETTINGS[1:]:
        ps = [_scores_at(data, labels, pid, t, ml) for pid in data]
        sens.append((name, pe.pooled_pairweighted_diff(ps, "ensemble", "mfe")))
    robust, flip = pe.robustness_label(pooled_primary, [v for _, v in sens],
                                       nonnull=(label != "no_detectable_difference"))
    ci_len = pe.bootstrap_pooled_diff(prim, "ensemble", "length_only", nboot, cfg.seed, "variant")
    len_verdict = pe.length_only_verdict(prim, (ci_len[0], ci_len[1]))

    return {"prim": prim, "per": per, "dp": dp, "ci_var": ci_var, "ci_pair": ci_pair,
            "label": label, "pooled_primary": pooled_primary, "sens": sens,
            "robust": robust, "flip": flip, "len_verdict": len_verdict,
            "scenario": scenario, "noise": noise, "seed": seed, "nboot": nboot}


def render_html(res) -> str:
    def banner():
        return f"<div class='syn'>{BANNER}</div>"

    per_rows = "".join(
        f"<tr><td>{ps.pid}</td><td>{res['per'][ps.pid]['ensemble']:.3f}</td>"
        f"<td>{res['per'][ps.pid]['mfe']:.3f}</td>"
        f"<td>{res['per'][ps.pid]['length_only']:.3f}</td>"
        f"<td>{res['dp'][ps.pid]:+.3f}</td>"
        f"<td>{int((ps.labels == 1).sum())}/{int((ps.labels == 0).sum())}</td></tr>"
        for ps in res["prim"])
    excl = []
    for ps in res["prim"]:
        for vid, reason in ps.excluded:
            excl.append(f"<li>{html.escape(ps.pid)} {html.escape(vid)}: {html.escape(reason)}</li>")
    excl_html = "<ul>" + ("".join(excl) if excl else "<li>none at primary settings</li>") + "</ul>"
    sens_rows = "".join(f"<tr><td>{html.escape(n)}</td><td>{v:+.3f}</td></tr>"
                        for n, v in res["sens"])
    lim = "".join(f"<li>{html.escape(x)}</li>" for x in LIMITATIONS)
    cv, cp = res["ci_var"], res["ci_pair"]

    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"/>
<title>{BANNER}</title><style>
 body{{font-family:system-ui,Arial;max-width:900px;margin:1.3rem auto;padding:0 1rem}}
 .syn{{background:#d9534f;color:#fff;font-weight:bold;text-align:center;padding:.4rem;margin:.8rem 0;border-radius:4px}}
 table{{border-collapse:collapse;margin:.4rem 0}} th,td{{border:1px solid #ccc;padding:.25rem .6rem;text-align:center}}
 h2{{margin-top:1.4rem}} .note{{background:#fff8e1;border-left:4px solid #f0ad4e;padding:.5rem .8rem}}
</style></head><body>
{banner()}
<h1>aptrunc evaluation (DRY RUN) — PREREG v2 rules</h1>
<p>SYNTHETIC labels on real CAP/BP60 coordinates (no real Kd). scenario=
{html.escape(res['scenario'])}, noise={res['noise']}, seed={res['seed']},
bootstrap={res['nboot']} (synthetic). Primary metric: pairwise concordance
(lower predicted disruption = predicted better retention).</p>
{banner()}
<h2>Per-parent concordance</h2>
<table><tr><th>parent</th><th>ensemble</th><th>MFE</th><th>length_only</th>
<th>d_p (ens-MFE)</th><th>succ/fail</th></tr>{per_rows}</table>
<h2>Pooled result and decision</h2>
<p>Pooled pair-weighted ensemble-MFE concordance difference =
<b>{res['pooled_primary']:+.3f}</b>. Variant-level 95% CI =
[{cv[0]:.3f}, {cv[1]:.3f}] (discard rate {cv[2]:.3f}). Secondary pair-level 95% CI
= [{cp[0]:.3f}, {cp[1]:.3f}].</p>
<p>Decision (PREREG #6): <b>{html.escape(res['label'])}</b>.
Robustness: <b>{html.escape(str(res['robust']))}</b>
{('(sign flips across sensitivities)' if res['flip'] else '')}.</p>
<div class="note">{INTERVALS_SENTENCE}</div>
<h2>Ensemble vs length_only (#7)</h2>
<p><b>{html.escape(res['len_verdict'])}</b></p>
<h2>Sensitivity (pooled ensemble-MFE diff per setting)</h2>
<table><tr><th>setting</th><th>pooled diff</th></tr>
<tr><td>primary</td><td>{res['pooled_primary']:+.3f}</td></tr>{sens_rows}</table>
<h2>Excluded variants</h2>
{excl_html}
{banner()}
<h2>PREREG limitations</h2><ul>{lim}</ul>
{banner()}
</body></html>"""
