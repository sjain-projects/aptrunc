"""Self-contained HTML report (item 4) + used by the Streamlit app (item 3).

No external network dependencies: every image is embedded as base64. Wording is
hedged per CONTEXT.md Section 8 ("predicted disruption"; does not demonstrate
binding; a predicted structure is a possibility, not a certainty).
"""
from __future__ import annotations

import html

from . import pipeline, viz, score
from .manifest import build_manifest
from .config import config_hash
from .generate import retained_indices
from .fold import fold

LIMITATIONS = [
    "The tool reports PREDICTED disruption of the folded structural ensemble. A "
    "predicted structure is a possibility, not a certainty (Gao, Yang & Rivas 2023, "
    "IUBMB Life 75(6):471-492). It does not demonstrate binding.",
    "Retrospective, small-n case study. Published truncations in the benchmark were "
    "designed with MFE-family tools (Mfold / NUPACK), which biases a retrospective "
    "comparison toward the MFE baseline.",
    "The tool models the free (unbound) state; ligand-induced folding is not captured.",
    "Binding-critical nucleotides can lie in primer regions; a structure-only score "
    "has no target information to protect them.",
    "Based on the literature reviewed to date, no identified method uses thermodynamic "
    "ensemble structural information to guide truncation of an already-confirmed binder "
    "directly from sequence alone, without target-specific experimental calibration.",
]


def _shortlist_table(rows) -> str:
    head = ("<tr><th>rank</th><th>parent start-end</th><th>length</th>"
            "<th>length reduction</th><th>D (raw)</th><th>tier</th><th>leading</th></tr>")
    body = []
    for r in rows:
        body.append(
            f"<tr><td>{r['rank']}</td><td>{r['start']}-{r['end']}</td>"
            f"<td>{r['length']}</td><td>{r['length_reduction']:.3f}</td>"
            f"<td>{r['D_raw']:.4f}</td><td>{r['tier']}</td>"
            f"<td>{'yes' if r['is_leading'] else ''}</td></tr>")
    return "<table>" + head + "".join(body) + "</table>"


def _img(b64, alt) -> str:
    return f'<img alt="{html.escape(alt)}" src="data:image/png;base64,{b64}"/>'


def build_html_report(parent_id, name, seq, cfg, cfg_path=None) -> str:
    kind = cfg.folding.kind_default
    temp = cfg.folding.temperature_C
    salt = cfg.folding.salt_molar
    pf, cand = pipeline.score_all_candidates(cfg, seq)

    arc_b64 = viz.fig_to_base64(viz.arc_fig(pf.pair_table, seq,
                                            f"{name} — parent MFE structure (arc diagram)"))

    blocks = []
    for method, col in [("ensemble", "D_ensemble"), ("mfe", "D_mfe")]:
        a = pipeline.analyze_method(cfg, cand, col)
        lg = a["leading_global"]
        frontier_b64 = viz.fig_to_base64(viz.frontier_fig(
            a["L_scaled"], a["D_norm"], a["mask"], lg, a["lead"]["leading_kind"],
            a["lead"]["prominence"], method, name, n=len(seq)))
        lead_ab = (int(cand["a"].iloc[lg]), int(cand["b"].iloc[lg]))
        heat_b64 = viz.fig_to_base64(viz.heatmap_fig(
            cand, col, len(seq), leading=lead_ab, parent_name=name))
        lr = cand.iloc[lg]
        ridx = retained_indices(int(lr["start"]), int(lr["end"]))
        rr = score.score_candidate(pf, seq, ridx, kind, temp, salt)
        tvd = rr["tvd_ensemble"] if method == "ensemble" else score.score_mfe(pf, rr["cand_fold"], ridx)[0]
        pp_b64 = viz.fig_to_base64(viz.per_position_fig(
            ridx + 1, tvd, name, f"{int(lr['start'])}-{int(lr['end'])}", method))
        shortlist = pipeline.build_shortlist(cfg, cand, col, a)
        prom = a["lead"]["prominence"]
        knee = ("knee prominence %.3f" % prom) if a["lead"]["has_knee"] else \
               ("fallback, not a detected knee (prominence %.3f)" % prom)
        blocks.append(
            f"<h2>Method: {method}</h2><p>Leading candidate: parent "
            f"{int(lr['start'])}-{int(lr['end'])} ({knee}).</p>"
            f"{_shortlist_table(shortlist)}"
            f"<div class='figs'>{_img(frontier_b64, 'frontier')}"
            f"{_img(heat_b64, 'heatmap')}</div>"
            f"<div class='figs'>{_img(pp_b64, 'per-position')}</div>")

    man = build_manifest(config_hash(cfg_path) if cfg_path else "n/a", cfg.seed,
                         param_set=pf.param_set)
    pkg = man["packages"]
    params = (f"kind={kind}, param_set={pf.param_set}, temperature_C={temp}, "
              f"salt_molar={salt}, min_length={cfg.candidates.min_length}, "
              f"normalization={cfg.selection.normalization}, seed={cfg.seed}")
    versions = (f"python {man['python']}, ViennaRNA {pkg['ViennaRNA']}, "
                f"numpy {pkg['numpy']}, scipy {pkg['scipy']}; config sha256 "
                f"{man['config_hash'][:16]}")
    lim = "".join(f"<li>{html.escape(x)}</li>" for x in LIMITATIONS)

    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"/>
<title>aptrunc report — {html.escape(name)}</title>
<style>
 body{{font-family:system-ui,Arial,sans-serif;max-width:980px;margin:1.5rem auto;padding:0 1rem;color:#222}}
 h1{{font-size:1.5rem}} h2{{margin-top:2rem;border-top:1px solid #ddd;padding-top:1rem}}
 code{{background:#f4f4f4;padding:.1rem .3rem;word-break:break-all}}
 table{{border-collapse:collapse;margin:.5rem 0}} th,td{{border:1px solid #ccc;padding:.25rem .5rem;font-size:.9rem;text-align:center}}
 .figs img{{max-width:48%;margin:.5rem 1%;border:1px solid #eee}}
 .note{{background:#fff8e1;border-left:4px solid #f0ad4e;padding:.6rem .9rem;margin:1rem 0}}
 footer{{margin-top:2rem;font-size:.85rem;color:#555;border-top:1px solid #ddd;padding-top:1rem}}
</style></head><body>
<h1>aptrunc — predicted truncation disruption: {html.escape(name)} ({html.escape(parent_id)})</h1>
<div class="note"><b>Predictions only.</b> This report shows PREDICTED structural
disruption from secondary-structure thermodynamics. It does not demonstrate binding;
a predicted structure is a possibility, not a certainty.</div>
<p><b>Sequence</b> ({kind}, {len(seq)} nt):</p><p><code>{html.escape(seq)}</code></p>
<p><b>Parent MFE structure</b>: <code>{html.escape(pf.mfe_structure)}</code>
(MFE {pf.mfe_energy:.2f} kcal/mol, ensemble {pf.ensemble_energy:.2f} kcal/mol)</p>
<div class="figs">{_img(arc_b64, 'parent arc diagram')}</div>
{''.join(blocks)}
<h2>Parameters and versions</h2>
<p><code>{html.escape(params)}</code></p><p><code>{html.escape(versions)}</code></p>
<footer><b>Limitations</b><ul>{lim}</ul></footer>
</body></html>"""
