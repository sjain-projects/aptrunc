"""Streamlit app for aptrunc (Task 6). Headless-testable with AppTest.
Run: ./run_demo.sh  (or streamlit run app.py)

The UI calls the SAME code as the CLI (pipeline + dryrun + prereg_check); no
evaluation logic is duplicated here. Wording: "predicted disruption"; does not
demonstrate binding. Real-label evaluation is locked unless PREREG is frozen.
"""

import io
import json
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402
import RNA  # noqa: E402

from aptrunc.config import load_config, config_hash  # noqa: E402
from aptrunc import (  # noqa: E402
    pipeline,
    viz,
    score,
    dryrun,
    prereg_check,
    disagree,
    pair_information,
    screen,
)
from aptrunc.cli import validate_sequence  # noqa: E402
from aptrunc.evaluate import is_prereg_frozen  # noqa: E402
from aptrunc.generate import retained_indices  # noqa: E402
from aptrunc.diagnostics import load_diagnostics  # noqa: E402

ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "config.yaml"
CACHE = str(ROOT / ".fold_cache")
DATA = str(ROOT / "data")
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
EXAMPLE = str(ROOT / "examples" / "candidates_example.csv")
TOY = "AAAAGGGGGAAACCCCCAAAA"
PARENT_CHOICES = ["toy DNA", "toy RNA", "CAP", "BP60", "KAN"]
DISCLAIMER = disagree.DISCLAIMER  # "Label-free diagnostic. ... predicts function."


def resolve_parent(label):
    """Map a UI parent label to (sequence, display name, kind). For the benchmark
    parents this reads ONLY label-free columns (never Kd) via
    pair_information.load_parent_seq."""
    if label == "toy DNA":
        return TOY, "toy stem-loop (DNA)", "DNA"
    if label == "toy RNA":
        return TOY, "toy stem-loop (RNA)", "RNA"
    return pair_information.load_parent_seq(label, DATA)


@st.cache_data(show_spinner=False)
def _compute(seq, kind, min_length, temperature):
    """Same pipeline the CLI uses; cached on inputs + the on-disk fold cache."""
    c = load_config(CONFIG)
    c.folding.kind_default = kind
    c.candidates.min_length = min_length
    c.folding.temperature_C = temperature
    pf, cand = pipeline.score_all_candidates(c, seq, cache_dir=CACHE)
    return pf, cand, c


def _png(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


def _bpp_heatmap(bpp, title):
    fig, ax = plt.subplots(figsize=(5, 4))
    im = ax.imshow(bpp, origin="lower", cmap="magma", vmin=0, vmax=1)
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("position")
    ax.set_ylabel("position")
    fig.colorbar(im, ax=ax, label="base-pair probability")
    fig.tight_layout()
    return fig


def _render_robustness_panel(label):
    """Explore-page Robustness section (Task 5): read the saved docs/robustness.json
    and show a compact table for the chosen benchmark parent. Computed offline by
    `python -m aptrunc.robustness`, so the UI only reads it."""
    if label in ("toy DNA", "toy RNA"):
        return  # the robustness grid is computed for the benchmark parents only
    rob_path = ROOT / "docs" / "robustness.json"
    st.subheader("Robustness (saved results)")
    if not rob_path.exists():
        st.caption(
            "Robustness results not found. Generate with "
            "`python -m aptrunc.robustness`."
        )
        return
    r = json.loads(rob_path.read_text()).get("parents", {}).get(label)
    if not r:
        st.caption(f"No saved robustness results for {label}.")
        return
    b = r["baseline"]
    st.caption(
        f"How stable the shortlist and knee are when folding conditions change "
        f"(not tuned for stability). Baseline {b['setting']}: leading "
        f"{b['knee_loc'][0]}-{b['knee_loc'][1]}, prominence {b['prominence']:.3f}, "
        f"headline {b['headline']:.4f}. top5_overlap = fraction of the baseline top-5 "
        "that survives; knee_shift_nt = how far the leading candidate moves."
    )
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "axis": c["axis"],
                    "setting": c["setting"],
                    "top5_overlap": c["top5_overlap"],
                    "knee_shift_nt": c["knee_shift_nt"],
                    "has_knee": c["has_knee"],
                    "headline": c["headline"],
                }
                for c in r["conditions"]
            ]
        )
    )


st.set_page_config(page_title="aptrunc", layout="wide")
page = st.sidebar.radio(
    "Page",
    [
        "Home",
        "Run",
        "Explore",
        "Disagreement",
        "Screen",
        "Evaluation (dry run)",
        "PREREG status",
    ],
)
st.sidebar.caption(f"ViennaRNA {RNA.__version__}")
st.sidebar.caption("Predictions only; does not demonstrate binding.")


# ----------------------------------------------------------------- Home page
if page == "Home":
    st.title("aptrunc — explore it")
    st.info(DISCLAIMER)
    st.markdown(
        "**What you are looking at.** aptrunc takes one confirmed aptamer and ranks "
        "its terminal truncations by how much they are *predicted* to disrupt the "
        "folded structural ensemble, versus scoring by the single minimum-free-energy "
        "(MFE) structure. Click a preloaded example below to fold it (using the "
        "on-disk cache) and see the ranked shortlist, the ensemble-vs-MFE Pareto "
        "frontier, and the headline disagreement between the two scores. Everything "
        "here is a structural prediction and uses no binding labels."
    )
    cols = st.columns(4)
    demos = [
        ("Toy stem-loop", "toy DNA"),
        ("CAP (chloramphenicol)", "CAP"),
        ("BP60 (bisphenol A)", "BP60"),
        ("KAN (kanamycin)", "KAN"),
    ]
    for col, (lbl, key) in zip(cols, demos):
        if col.button(lbl, help=f"Fold and score {lbl} at 37 C, min length 15."):
            st.session_state["home_sel"] = key
    sel = st.session_state.get("home_sel")
    if not sel:
        st.caption("Click a button above to run a preloaded example (no typing needed).")
    else:
        seq, name, kind = resolve_parent(sel)
        with st.spinner(f"folding + scoring {name} (uses the fold cache)…"):
            pf, cand, cfg = _compute(seq, kind, 15, 37.0)
        diag = load_diagnostics(DIAG)
        head = disagree.headline_disagreement(
            cand["D_ensemble"].to_numpy(),
            cand["D_mfe"].to_numpy(),
            seed=diag.seed,
            threshold=diag.pair_sample_threshold,
            sample_size=diag.pair_sample_size,
        )
        ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
        mfe = pipeline.analyze_method(cfg, cand, "D_mfe")
        shortlist = pipeline.build_shortlist(cfg, cand, "D_ensemble", ens)
        st.subheader(f"{name}  (n={len(seq)}, {kind})")
        m1, m2 = st.columns(2)
        m1.metric("Candidates scored", len(cand))
        m2.metric("Headline ensemble-vs-MFE disagreement", f"{head['score']:.3f}")
        st.caption(
            "Ranked shortlist (ensemble; lower predicted disruption = predicted "
            "better retention)."
        )
        st.dataframe(pd.DataFrame(shortlist))
        c1, c2 = st.columns(2)
        c1.pyplot(
            viz.frontier_fig(
                ens["L_scaled"], ens["D_norm"], ens["mask"], ens["leading_global"],
                ens["lead"]["leading_kind"], ens["lead"]["prominence"], "ensemble",
                name, n=len(seq),
            )
        )
        c2.pyplot(
            viz.frontier_fig(
                mfe["L_scaled"], mfe["D_norm"], mfe["mask"], mfe["leading_global"],
                mfe["lead"]["leading_kind"], mfe["lead"]["prominence"], "mfe",
                name, n=len(seq),
            )
        )


# ----------------------------------------------------------------- Run page
elif page == "Run":
    st.title("aptrunc — predicted aptamer-truncation disruption")
    st.info(
        "Results are PREDICTIONS of structural disruption. A predicted structure "
        "is a possibility, not a certainty; this does not demonstrate binding."
    )

    seq_in = st.text_area(
        "Aptamer sequence (5'->3')",
        value=TOY,
        height=90,
        help="A short DNA/RNA sequence that folds and binds a target.",
    )
    kind = st.selectbox(
        "Alphabet",
        ["DNA", "RNA"],
        index=0,
        help="DNA or RNA; the two are never mixed or pooled.",
    )
    min_length = st.slider(
        "Minimum truncation length",
        5,
        60,
        15,
        help="Shortest candidate kept; truncation = cutting the ends.",
    )
    temperature = st.slider(
        "Folding temperature (C)",
        10.0,
        45.0,
        37.0,
        1.0,
        help="ViennaRNA folding temperature; 37 C is the primary.",
    )
    method = st.selectbox(
        "Scoring method",
        ["ensemble", "mfe"],
        index=0,
        help="ensemble = full base-pair-probability distribution; "
        "MFE = the single minimum-free-energy structure.",
    )
    if st.button("Run"):
        try:
            seq = validate_sequence(seq_in, kind, min_length)
        except ValueError as e:
            st.error(f"Invalid input: {e}")
            st.stop()
        with st.spinner("folding + scoring candidates..."):
            pf, cand, cfg = _compute(seq, kind, min_length, temperature)
        col = "D_ensemble" if method == "ensemble" else "D_mfe"
        a = pipeline.analyze_method(cfg, cand, col)
        shortlist = pipeline.build_shortlist(cfg, cand, col, a)  # SAME as CLI
        lg = a["leading_global"]
        lr = cand.iloc[lg]

        st.subheader("Ranked shortlist")
        st.caption(
            f"leading {int(lr['start'])}-{int(lr['end'])}; knee prominence "
            f"{a['lead']['prominence']:.3f}; "
            f"{'knee' if a['lead']['has_knee'] else 'fallback, not a detected knee'}"
        )
        st.dataframe(pd.DataFrame(shortlist))

        c1, c2 = st.columns(2)
        with c1:
            st.pyplot(
                viz.frontier_fig(
                    a["L_scaled"],
                    a["D_norm"],
                    a["mask"],
                    lg,
                    a["lead"]["leading_kind"],
                    a["lead"]["prominence"],
                    "ensemble",
                    "input",
                    n=len(seq),
                )
            )
        with c2:
            am = pipeline.analyze_method(cfg, cand, "D_mfe")
            st.pyplot(
                viz.frontier_fig(
                    am["L_scaled"],
                    am["D_norm"],
                    am["mask"],
                    am["leading_global"],
                    am["lead"]["leading_kind"],
                    am["lead"]["prominence"],
                    "mfe",
                    "input",
                    n=len(seq),
                )
            )

        st.subheader("Candidate table")
        st.dataframe(
            cand[
                [
                    "a",
                    "b",
                    "start",
                    "end",
                    "length",
                    "length_reduction",
                    "D_ensemble",
                    "D_mfe",
                ]
            ]
        )

        st.subheader("Compare: parent vs leading candidate")
        ridx = retained_indices(int(lr["start"]), int(lr["end"]))
        cf = score.fold_candidate(seq, ridx, kind, temperature, cfg.folding.salt_molar)
        d1, d2 = st.columns(2)
        with d1:
            st.pyplot(_bpp_heatmap(pf.bpp, "parent base-pair probabilities"))
        with d2:
            st.pyplot(
                _bpp_heatmap(cf.bpp, f"candidate {int(lr['start'])}-{int(lr['end'])}")
            )
        rr = score.score_candidate(
            pf, seq, ridx, kind, temperature, cfg.folding.salt_molar
        )
        tvd = (
            rr["tvd_ensemble"]
            if method == "ensemble"
            else score.score_mfe(pf, cf, ridx)[0]
        )
        st.pyplot(
            viz.per_position_fig(
                ridx + 1, tvd, "input", f"{int(lr['start'])}-{int(lr['end'])}", method
            )
        )

        st.subheader("Downloads")
        st.download_button(
            "candidates CSV", cand.to_csv(index=False), "candidates.csv", "text/csv"
        )
        st.download_button(
            "frontier PNG",
            _png(
                viz.frontier_fig(
                    a["L_scaled"],
                    a["D_norm"],
                    a["mask"],
                    lg,
                    a["lead"]["leading_kind"],
                    a["lead"]["prominence"],
                    method,
                    "input",
                    n=len(seq),
                )
            ),
            "frontier.png",
            "image/png",
        )

        st.subheader("Run configuration")
        st.json(
            {
                "kind": kind,
                "param_set": pf.param_set,
                "temperature_C": temperature,
                "min_length": min_length,
                "normalization": cfg.selection.normalization,
                "seed": cfg.seed,
                "ViennaRNA": RNA.__version__,
                "config_sha256": config_hash(CONFIG)[:16],
            }
        )


# ----------------------------------------------------------------- Explore page
elif page == "Explore":
    st.title("Explore")
    st.info(DISCLAIMER)
    label = st.selectbox(
        "Parent",
        PARENT_CHOICES,
        index=0,
        help="A preloaded aptamer (CAP/BP60/KAN) or the toy stem-loop.",
    )
    seq, name, kind = resolve_parent(label)
    n = len(seq)
    temperature = st.slider(
        "Folding temperature (C)",
        20.0,
        45.0,
        37.0,
        1.0,
        help="ViennaRNA folding temperature; 37 C is the primary setting.",
    )
    max_ml = max(6, n - 1)
    min_length = st.slider(
        "Minimum truncation length",
        5,
        max_ml,
        min(15, max_ml),
        help="Shortest candidate kept; truncation = cutting nucleotides off the ends.",
    )
    mode = st.selectbox(
        "Method",
        ["ensemble", "MFE", "both"],
        index=2,
        help="ensemble = full base-pair-probability distribution; "
        "MFE = the single minimum-free-energy structure.",
    )
    with st.spinner(f"folding + scoring {name} (uses the fold cache)…"):
        pf, cand, cfg = _compute(seq, kind, min_length, temperature)
    show_ens = mode in ("ensemble", "both")
    show_mfe = mode in ("MFE", "both")
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    mfe = pipeline.analyze_method(cfg, cand, "D_mfe")

    st.subheader("Pareto frontier (length reduction vs predicted disruption)")
    fcols = st.columns(2 if (show_ens and show_mfe) else 1)
    idx = 0
    if show_ens:
        fcols[idx].pyplot(
            viz.frontier_fig(
                ens["L_scaled"], ens["D_norm"], ens["mask"], ens["leading_global"],
                ens["lead"]["leading_kind"], ens["lead"]["prominence"], "ensemble",
                name, n=n,
            )
        )
        idx += 1
    if show_mfe:
        fcols[idx].pyplot(
            viz.frontier_fig(
                mfe["L_scaled"], mfe["D_norm"], mfe["mask"], mfe["leading_global"],
                mfe["lead"]["leading_kind"], mfe["lead"]["prominence"], "mfe",
                name, n=n,
            )
        )

    primary_method = "ensemble" if show_ens else "mfe"
    primary_col = "D_ensemble" if show_ens else "D_mfe"
    primary_an = ens if show_ens else mfe
    shortlist = pipeline.build_shortlist(cfg, cand, primary_col, primary_an)
    lead = primary_an["lead"]
    st.subheader(f"Ranked shortlist ({primary_method})")
    st.caption(
        f"leading candidate = "
        f"{'knee' if lead['has_knee'] else 'fallback, not a detected knee'}; "
        f"knee prominence {lead['prominence']:.3f}"
    )
    st.dataframe(pd.DataFrame(shortlist))

    st.subheader("Compare a candidate: parent vs candidate base-pair probabilities")
    options = [
        f"{r['start']}-{r['end']} (len {r['length']}, rank {r['rank']})"
        for r in shortlist
    ]
    pick = st.selectbox(
        "Pick a shortlist candidate",
        options,
        help="Shows the parent and candidate base-pair-probability heatmaps and the "
        "per-position predicted disruption, side by side.",
    )
    row = shortlist[options.index(pick)]
    ridx = retained_indices(int(row["start"]), int(row["end"]))
    cf = score.fold_candidate(seq, ridx, kind, temperature, cfg.folding.salt_molar)
    hcols = st.columns(3)
    hcols[0].pyplot(_bpp_heatmap(pf.bpp, "parent base-pair probabilities"))
    hcols[1].pyplot(_bpp_heatmap(cf.bpp, f"candidate {row['start']}-{row['end']}"))
    rr = score.score_candidate(pf, seq, ridx, kind, temperature, cfg.folding.salt_molar)
    tvd = (
        rr["tvd_ensemble"]
        if primary_method == "ensemble"
        else score.score_mfe(pf, cf, ridx)[0]
    )
    hcols[2].pyplot(
        viz.per_position_fig(
            ridx + 1, tvd, name, f"{row['start']}-{row['end']}", primary_method
        )
    )
    # Robustness section (Task 5) is appended below by the robustness panel, if present.
    _robustness_panel = globals().get("_render_robustness_panel")
    if _robustness_panel is not None:
        _robustness_panel(label)


# ------------------------------------------------------------- Disagreement page
elif page == "Disagreement":
    st.title("Ensemble-vs-MFE disagreement")
    st.info(DISCLAIMER)
    label = st.selectbox(
        "Parent",
        PARENT_CHOICES,
        index=0,
        key="dis_parent",
        help="A preloaded aptamer (CAP/BP60/KAN) or the toy stem-loop.",
    )
    seq, name, kind = resolve_parent(label)
    diag = load_diagnostics(DIAG)
    with st.spinner(f"folding + scoring {name} (uses the fold cache)…"):
        pf, cand, cfg = _compute(seq, kind, 15, 37.0)
    ens = pipeline.analyze_method(cfg, cand, "D_ensemble")
    mfe = pipeline.analyze_method(cfg, cand, "D_mfe")
    metrics = disagree.compute_metrics(cfg, cand, ens, mfe, diag)  # SAME as CLI
    head = metrics["headline_disagreement"]
    rc = metrics["rank_correlation"]
    st.metric(
        "Headline disagreement (fraction of candidate pairs ordered differently)",
        f"{head['score']:.4f}",
    )
    st.caption(
        f"{head['n_candidates']} candidates, {head['n_pairs_used']} pairs"
        + (" (sampled)" if head["sampled"] else "")
        + f"; Spearman {rc['spearman']}, Kendall {rc['kendall']}. "
        "0 = identical ranking, 1 = fully reversed."
    )
    st.pyplot(
        viz.disagreement_scatter_fig(
            cand["D_ensemble"].to_numpy(),
            cand["D_mfe"].to_numpy(),
            cand["length_reduction"].to_numpy(),
            name,
            n=len(seq),
            headline=head["score"],
        )
    )
    st.subheader("Top-k overlap (ensemble vs MFE, lowest-disruption sets)")
    tk = metrics["topk_overlap"]
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "k": int(k),
                    "overlap_count": v["overlap_count"],
                    "overlap_fraction": v["overlap_fraction"],
                }
                for k, v in tk.items()
            ]
        )
    )
    st.subheader("Differently-ordered measured-variant pairs (Task 2)")
    if label in ("CAP", "BP60"):
        with st.spinner("scoring measured variants (coordinates only)…"):
            pr_res = pair_information.analyze_parent(label, cfg, DATA)
        p = pr_res["pairs"]
        st.write(
            f"**{p['n_differently_ordered']} of {p['n_pairs']}** measured-variant "
            f"pairs ({p['fraction_differently_ordered']:.3f}) are ordered differently "
            "by ensemble vs MFE. Only these pairs can move the ensemble-minus-MFE "
            "concordance (see docs/PAIR_INFORMATION.md)."
        )
        st.dataframe(
            pr_res["scores"][
                ["variant_id", "start", "end", "length", "fraction_deleted",
                 "D_ensemble", "D_mfe"]
            ]
        )
    else:
        st.caption(
            "The measured-variant pair panel is shown only for the labeled benchmark "
            "parents CAP and BP60 (coordinates only, never Kd)."
        )


# ----------------------------------------------------------------- Screen page
elif page == "Screen":
    st.title("Screen candidate parents")
    st.info(DISCLAIMER)
    st.markdown("**Screening rule.** " + screen.RULE_TEXT)
    up = st.file_uploader(
        "Candidates CSV (columns: id, kind, sequence, optional measured_variants)",
        type=["csv"],
        help="Each row is a candidate parent. measured_variants is "
        "'start-end;start-end' 1-based coordinate pairs.",
    )
    if st.button("Use the bundled example (examples/candidates_example.csv)"):
        st.session_state["screen_use_example"] = True
    path = None
    if up is not None:
        st.session_state["screen_use_example"] = False
        tf = tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False)
        tf.write(up.getvalue().decode("utf-8"))
        tf.close()
        path = tf.name
    elif st.session_state.get("screen_use_example"):
        path = EXAMPLE
    if path is None:
        st.caption("Upload a CSV or click the example button to rank candidates.")
    else:
        cfg = load_config(CONFIG)
        diag = load_diagnostics(DIAG)
        try:
            cands = screen.load_candidates(path, cfg.candidates.min_length)
        except ValueError as e:
            st.error(f"Invalid candidates CSV: {e}")
            st.stop()
        with st.spinner("folding + scoring candidate parents…"):
            ranked = screen.rank_results(
                [screen.screen_one(cfg, c, diag) for c in cands]
            )  # SAME functions as the CLI
        st.subheader("Ranked candidates")
        st.caption("Higher screening score = more ensemble-vs-MFE disagreement.")
        st.dataframe(pd.DataFrame(ranked))
        st.pyplot(viz.screen_ranking_fig(ranked))


# ----------------------------------------------------------- Evaluation page
elif page == "Evaluation (dry run)":
    st.title("Evaluation")
    frozen = is_prereg_frozen(CONFIG.parent / "PREREG.md", config_path=CONFIG)
    if not frozen:
        st.error(
            "Real-label evaluation locked: PREREG not frozen. "
            "Only the SYNTHETIC dry run is available below."
        )
    st.markdown(
        f"<div style='background:#d9534f;color:#fff;font-weight:bold;"
        f"text-align:center;padding:.4rem'>{dryrun.BANNER}</div>",
        unsafe_allow_html=True,
    )
    cfg = load_config(CONFIG)
    scenario = st.selectbox(
        "Synthetic truth",
        ["null", "ensemble_truth", "mfe_truth", "length_truth"],
        index=1,
    )
    noise = st.slider("Noise (SD units)", 0.0, 4.0, 1.0, 0.5)
    res = dryrun.build_dryrun(
        cfg, str(CONFIG.parent / "data"), seed=cfg.seed, scenario=scenario, noise=noise
    )
    st.metric("Decision (PREREG #6)", res["label"])
    st.metric("Robustness", str(res["robust"]))
    st.write(
        f"Pooled ensemble-MFE concordance diff = {res['pooled_primary']:+.3f}; "
        f"variant-level 95% CI [{res['ci_var'][0]:.3f}, {res['ci_var'][1]:.3f}]; "
        f"length verdict: {res['len_verdict']}"
    )
    st.caption(dryrun.INTERVALS_SENTENCE)
    st.subheader("Per-parent")
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "parent": ps.pid,
                    "ensemble": res["per"][ps.pid]["ensemble"],
                    "mfe": res["per"][ps.pid]["mfe"],
                    "length_only": res["per"][ps.pid]["length_only"],
                    "d_p": res["dp"][ps.pid],
                }
                for ps in res["prim"]
            ]
        )
    )
    st.subheader("Sensitivity (pooled diff per setting)")
    st.dataframe(
        pd.DataFrame(
            [{"setting": "primary", "pooled_diff": res["pooled_primary"]}]
            + [{"setting": n, "pooled_diff": v} for n, v in res["sens"]]
        )
    )
    st.subheader("PREREG limitations")
    for x in dryrun.LIMITATIONS:
        st.write("- " + x)
    st.download_button(
        "dry-run report (HTML)", dryrun.render_html(res), "dryrun.html", "text/html"
    )


# ----------------------------------------------------------- PREREG status
elif page == "PREREG status":
    st.title("PREREG status (read-only)")
    ok, items, frozen, sha = prereg_check.check(CONFIG.parent / "PREREG.md", CONFIG)
    st.write("Freeze status:", "FROZEN" if frozen else "UNFROZEN (freeze fields blank)")
    st.write("config.yaml sha256:", sha)
    st.write("prereg-check:", "PASS" if ok else "FAIL")
    st.dataframe(
        pd.DataFrame([{"decision": n, "pass": p, "detail": d} for n, p, d in items])
    )
