"""Streamlit app for aptrunc (Task 6). Headless-testable with AppTest.
Run: ./run_demo.sh  (or streamlit run app.py)

The UI calls the SAME code as the CLI (pipeline + dryrun + prereg_check); no
evaluation logic is duplicated here. Wording: "predicted disruption"; does not
demonstrate binding. Real-label evaluation is locked unless PREREG is frozen.
"""

import io
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402
import RNA  # noqa: E402

from aptrunc.config import load_config, config_hash  # noqa: E402
from aptrunc import pipeline, viz, score, dryrun, prereg_check  # noqa: E402
from aptrunc.cli import validate_sequence  # noqa: E402
from aptrunc.evaluate import is_prereg_frozen  # noqa: E402
from aptrunc.generate import retained_indices  # noqa: E402

ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "config.yaml"
CACHE = str(ROOT / ".fold_cache")
TOY = "AAAAGGGGGAAACCCCCAAAA"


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


st.set_page_config(page_title="aptrunc", layout="wide")
page = st.sidebar.radio("Page", ["Run", "Evaluation (dry run)", "PREREG status"])
st.sidebar.caption(f"ViennaRNA {RNA.__version__}")
st.sidebar.caption("Predictions only; does not demonstrate binding.")


# ----------------------------------------------------------------- Run page
if page == "Run":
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
