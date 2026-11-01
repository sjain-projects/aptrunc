"""Figure builders that RETURN matplotlib Figures (headless, Agg).

Shared by plots.py (saves to file), report.py (embeds as base64), figures.py and
app.py (st.pyplot). Colorblind-safe, consistent ensemble/MFE colors, and the
wording rule: axes/titles say "predicted disruption" (CONTEXT 8 / trap 14).
"""

from __future__ import annotations

import base64
import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ENSEMBLE_COLOR = "#1b9e77"  # Dark2 green, colorblind-safe
MFE_COLOR = "#d95f02"  # Dark2 orange
FRONTIER_COLOR = "#1f78b4"
LEADING_COLOR = "#e7298a"


def method_color(method: str) -> str:
    """Colorblind-safe color for a method ('ensemble' green, else MFE orange)."""
    return ENSEMBLE_COLOR if method == "ensemble" else MFE_COLOR


def frontier_fig(
    L_scaled,
    D_norm,
    on_frontier,
    leading_pos_global,
    leading_kind,
    prominence,
    method,
    parent_name,
    n=None,
):
    """Pareto-frontier scatter: gray candidates, highlighted frontier, a star at the
    leader (knee or labeled fallback) and the utopia marker; title shows the knee
    prominence. Returns a matplotlib Figure."""
    L = np.asarray(L_scaled)
    D = np.asarray(D_norm)
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(
        L[~on_frontier],
        D[~on_frontier],
        s=8,
        c="lightgray",
        label="candidates",
        zorder=1,
    )
    ax.scatter(
        L[on_frontier],
        D[on_frontier],
        s=22,
        c=FRONTIER_COLOR,
        label="Pareto frontier",
        zorder=2,
    )
    lab = "knee" if leading_kind == "knee" else "fallback, not a detected knee"
    ax.scatter(
        [L[leading_pos_global]],
        [D[leading_pos_global]],
        s=170,
        marker="*",
        c=LEADING_COLOR,
        label=f"leading: {lab}",
        zorder=3,
    )
    ax.scatter([1.0], [0.0], marker="+", s=80, c="black", label="utopia (1, 0)")
    ax.set_xlabel("length reduction (scaled to [0,1])", fontsize=12)
    ax.set_ylabel("predicted disruption D (normalized)", fontsize=12)
    tag = f"  (n={n})" if n is not None else ""
    title = f"{parent_name}{tag} — {method}\nknee prominence = {prominence:.3f}"
    if leading_kind != "knee":
        title += "  (no unique knee; showing fallback)"
    ax.set_title(title, fontsize=11)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    return fig


def per_position_fig(positions_1based, tvd_i, parent_name, cand_label, method):
    """Bar chart of per-position predicted disruption (TVD) for one candidate."""
    fig, ax = plt.subplots(figsize=(9, 3))
    ax.bar(
        np.asarray(positions_1based),
        np.asarray(tvd_i),
        width=1.0,
        color=method_color(method),
    )
    ax.set_xlabel("parent position (1-based)", fontsize=12)
    ax.set_ylabel("per-position\npredicted disruption (TVD)", fontsize=11)
    ax.set_title(
        f"{parent_name} — predicted disruption by position; "
        f"leading candidate {cand_label} ({method})",
        fontsize=11,
    )
    ax.set_ylim(0, 1.02)
    fig.tight_layout()
    return fig


def heatmap_fig(cand, col, n, leading=None, title="", parent_name=""):
    """(5' cut a) x (3' cut b) grid of predicted disruption, shared scale [0,1]."""
    amax = int(cand["a"].max())
    bmax = int(cand["b"].max())
    grid = np.full((bmax + 1, amax + 1), np.nan)
    for a, b, d in zip(
        cand["a"].to_numpy(), cand["b"].to_numpy(), cand[col].to_numpy()
    ):
        grid[int(b), int(a)] = d
    fig, ax = plt.subplots(figsize=(6, 5))
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xlabel("5' cut a (nt removed)", fontsize=12)
    ax.set_ylabel("3' cut b (nt removed)", fontsize=12)
    ax.set_title(
        title or f"{parent_name} — predicted disruption heatmap (n={n})", fontsize=11
    )
    fig.colorbar(im, ax=ax, label="predicted disruption D")
    if leading is not None:
        la, lb = leading
        ax.scatter(
            [la],
            [lb],
            marker="*",
            s=200,
            c=LEADING_COLOR,
            edgecolors="white",
            label="leading",
            zorder=5,
        )
        ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    return fig


def arc_fig(pair_table, seq, title=""):
    """Base-pair arc diagram of a single (MFE) structure: a semicircle for each pair."""
    n = len(seq)
    pt = np.asarray(pair_table)
    fig, ax = plt.subplots(figsize=(min(12, 0.14 * n + 2), 2.2))
    ax.plot([1, n], [0, 0], color="lightgray", lw=1, zorder=1)
    for i in range(n):
        j = int(pt[i])
        if j > i:
            center = (i + 1 + j + 1) / 2.0
            r = (j - i) / 2.0
            t = np.linspace(0, np.pi, 40)
            ax.plot(
                center + r * np.cos(t),
                r * np.sin(t) * 0.35,
                color=FRONTIER_COLOR,
                lw=0.8,
                zorder=2,
            )
    ax.set_xlim(0, n + 1)
    ax.set_ylim(0, None)
    ax.set_yticks([])
    ax.set_xlabel("position (1-based)", fontsize=12)
    ax.set_title(title, fontsize=11)
    fig.tight_layout()
    return fig


def frontier_pair_fig(ens, mfe, parent_name, n):
    """Ensemble vs MFE frontiers side by side (consistent colors, labeled fallback)."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
    for ax, a, method, color in (
        (axes[0], ens, "ensemble", ENSEMBLE_COLOR),
        (axes[1], mfe, "mfe", MFE_COLOR),
    ):
        L, D, mask = a["L_scaled"], a["D_norm"], a["mask"]
        lg = a["leading_global"]
        ax.scatter(L[~mask], D[~mask], s=7, c="lightgray", zorder=1)
        ax.scatter(L[mask], D[mask], s=20, c=color, zorder=2, label="frontier")
        lk = a["lead"]["leading_kind"]
        lab = "knee" if lk == "knee" else "fallback, not a detected knee"
        ax.scatter(
            [L[lg]], [D[lg]], s=160, marker="*", c=LEADING_COLOR, zorder=3, label=lab
        )
        ax.scatter([1.0], [0.0], marker="+", s=70, c="black")
        ax.set_title(
            f"{method}\nknee prominence = {a['lead']['prominence']:.3f}", fontsize=11
        )
        ax.set_xlabel("length reduction (scaled)", fontsize=12)
        ax.legend(loc="best", fontsize=8)
    axes[0].set_ylabel("predicted disruption D (normalized)", fontsize=12)
    fig.suptitle(f"{parent_name} (n={n}) — ensemble vs MFE frontier", fontsize=12)
    fig.tight_layout()
    return fig


def heatmap_pair_fig(cand, n, lead_ens, lead_mfe, parent_name):
    """Ensemble and MFE (5' cut a) x (3' cut b) heatmaps, shared [0,1] scale."""
    amax = int(cand["a"].max())
    bmax = int(cand["b"].max())

    def grid(col):
        g = np.full((bmax + 1, amax + 1), np.nan)
        for a, b, d in zip(
            cand["a"].to_numpy(), cand["b"].to_numpy(), cand[col].to_numpy()
        ):
            g[int(b), int(a)] = d
        return g

    fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
    for ax, col, method, lead in (
        (axes[0], "D_ensemble", "ensemble", lead_ens),
        (axes[1], "D_mfe", "mfe", lead_mfe),
    ):
        im = ax.imshow(
            grid(col), origin="lower", aspect="auto", cmap="viridis", vmin=0, vmax=1
        )
        ax.set_title(f"{method}", fontsize=11)
        ax.set_xlabel("5' cut a (nt removed)", fontsize=12)
        ax.scatter(
            [lead[0]],
            [lead[1]],
            marker="*",
            s=160,
            c=LEADING_COLOR,
            edgecolors="white",
            zorder=5,
        )
    axes[0].set_ylabel("3' cut b (nt removed)", fontsize=12)
    fig.colorbar(im, ax=axes, label="predicted disruption D", shrink=0.8)
    fig.suptitle(f"{parent_name} (n={n}) — predicted disruption heatmap", fontsize=12)
    return fig


def tracks_fig(pf, primer5, primer3, parent_name):
    """Per-position unpaired probability + positional entropy, primers shaded."""
    n = pf.n
    x = np.arange(1, n + 1)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 4.5), sharex=True)
    ax1.fill_between(x, pf.p_unpaired, color=FRONTIER_COLOR, alpha=0.8)
    ax1.set_ylabel("P(unpaired)", fontsize=11)
    ax1.set_ylim(0, 1.02)
    ax2.fill_between(x, pf.positional_entropy, color="#7570b3", alpha=0.8)
    ax2.set_ylabel("positional\nentropy (bits)", fontsize=11)
    ax2.set_xlabel("parent position (1-based)", fontsize=12)
    for ax in (ax1, ax2):
        if primer5:
            ax.axvspan(1, int(primer5), color="orange", alpha=0.12)
        if primer3:
            ax.axvspan(int(primer3), n, color="orange", alpha=0.12)
    ax1.set_title(
        f"{parent_name} — per-position tracks (primer regions shaded)", fontsize=11
    )
    fig.tight_layout()
    return fig


def bpp_arc_fig(bpp, seq, title=""):
    """Base-pair-PROBABILITY arc diagram: arc opacity/width scales with P(i~j)."""
    n = len(seq)
    fig, ax = plt.subplots(figsize=(min(12, 0.14 * n + 2), 2.4))
    ax.plot([1, n], [0, 0], color="lightgray", lw=1, zorder=1)
    for i in range(n):
        for j in range(i + 1, n):
            p = bpp[i, j]
            if p < 0.02:
                continue
            center = (i + 1 + j + 1) / 2.0
            r = (j - i) / 2.0
            t = np.linspace(0, np.pi, 40)
            ax.plot(
                center + r * np.cos(t),
                r * np.sin(t) * 0.35,
                color=FRONTIER_COLOR,
                lw=0.3 + 1.7 * p,
                alpha=min(1.0, 0.2 + p),
                zorder=2,
            )
    ax.set_xlim(0, n + 1)
    ax.set_ylim(0, None)
    ax.set_yticks([])
    ax.set_xlabel("position (1-based)", fontsize=12)
    ax.set_title(title, fontsize=11)
    fig.tight_layout()
    return fig


def dotbracket_arcs_fig(folds, labels, parent_name):
    """Stacked MFE arc diagrams: parent + top candidates (dot-bracket under each)."""
    k = len(folds)
    fig, axes = plt.subplots(k, 1, figsize=(10, 1.5 * k + 0.5))
    if k == 1:
        axes = [axes]
    for ax, fr, lab in zip(axes, folds, labels):
        n = fr.n
        ax.plot([1, n], [0, 0], color="lightgray", lw=1)
        pt = np.asarray(fr.pair_table)
        for i in range(n):
            j = int(pt[i])
            if j > i:
                center = (i + 1 + j + 1) / 2.0
                r = (j - i) / 2.0
                t = np.linspace(0, np.pi, 30)
                ax.plot(
                    center + r * np.cos(t),
                    r * np.sin(t) * 0.35,
                    color=FRONTIER_COLOR,
                    lw=0.8,
                )
        ax.set_yticks([])
        ax.set_ylim(0, None)
        ax.set_title(
            f"{lab}: {fr.mfe_structure}", fontsize=8, loc="left", family="monospace"
        )
    axes[-1].set_xlabel("position (1-based)", fontsize=11)
    fig.suptitle(
        f"{parent_name} — MFE structures (parent + top candidates)", fontsize=11
    )
    fig.tight_layout()
    return fig


def score_dist_fig(cand, parent_name):
    """Histogram of predicted disruption D over all candidates (ensemble vs MFE)."""
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(
        cand["D_ensemble"], bins=30, alpha=0.6, color=ENSEMBLE_COLOR, label="ensemble"
    )
    ax.hist(cand["D_mfe"], bins=30, alpha=0.6, color=MFE_COLOR, label="MFE")
    ax.set_xlabel("predicted disruption D", fontsize=12)
    ax.set_ylabel("candidates", fontsize=12)
    ax.set_title(f"{parent_name} — score distribution (n={len(cand)})", fontsize=11)
    ax.legend(fontsize=9)
    fig.tight_layout()
    return fig


def tier_map_fig(L_scaled, D_norm, tier, parent_name, method):
    """Scatter of candidates colored by non-dominated tier (0 = Pareto frontier)."""
    fig, ax = plt.subplots(figsize=(6, 5))
    sc = ax.scatter(L_scaled, D_norm, c=tier, cmap="plasma", s=12)
    ax.set_xlabel("length reduction (scaled)", fontsize=12)
    ax.set_ylabel("predicted disruption D (normalized)", fontsize=12)
    ax.set_title(f"{parent_name} — non-dominated tiers ({method})", fontsize=11)
    fig.colorbar(sc, ax=ax, label="tier (0 = Pareto frontier)")
    fig.tight_layout()
    return fig


def knee_summary_fig(rows):
    """Cross-parent knee-prominence summary: ensemble vs MFE bars per parent."""
    names = [r["parent"] for r in rows]
    ens = [r["ensemble"] for r in rows]
    mfe = [r["mfe"] for r in rows]
    x = np.arange(len(names))
    w = 0.38
    fig, ax = plt.subplots(figsize=(1.4 * len(names) + 2, 4))
    ax.bar(x - w / 2, ens, w, color=ENSEMBLE_COLOR, label="ensemble")
    ax.bar(x + w / 2, mfe, w, color=MFE_COLOR, label="MFE")
    ax.set_xticks(x)
    ax.set_xticklabels(names)
    ax.set_ylabel("knee prominence", fontsize=12)
    ax.set_title("Knee prominence across parents (no outcome labels)", fontsize=11)
    ax.legend(fontsize=9)
    fig.tight_layout()
    return fig


def kan_uncertainty_fig(pf, parent_name):
    """KAN per-position unpaired probability annotated with the paper's claim of
    base-pairing probability < 50% near positions 42-47 and 70-75."""
    n = pf.n
    x = np.arange(1, n + 1)
    fig, ax = plt.subplots(figsize=(10, 3))
    ax.fill_between(x, pf.p_unpaired, color=FRONTIER_COLOR, alpha=0.8)
    for lo, hi in ((42, 47), (70, 75)):
        ax.axvspan(lo, hi, color="orange", alpha=0.18)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("parent position (1-based)", fontsize=12)
    ax.set_ylabel("P(unpaired)", fontsize=11)
    ax.set_title(
        f"{parent_name} — predicted uncertainty; shaded = paper's regions "
        "of base-pairing probability < 50% (42-47, 70-75)",
        fontsize=10,
    )
    fig.tight_layout()
    return fig


def disagreement_scatter_fig(
    d_ensemble, d_mfe, length_reduction, parent_name, n=None, headline=None
):
    """Scatter of ensemble vs MFE predicted disruption, one point per candidate,
    colored by length reduction. The dashed line is equal scores (no disagreement).
    Used by the Task-1 disagreement diagnostic."""
    de = np.asarray(d_ensemble, dtype=float)
    dm = np.asarray(d_mfe, dtype=float)
    lr = np.asarray(length_reduction, dtype=float)
    fig, ax = plt.subplots(figsize=(6, 5))
    if de.size:
        lo = float(min(de.min(), dm.min()))
        hi = float(max(de.max(), dm.max()))
    else:
        lo, hi = 0.0, 1.0
    if hi <= lo:
        hi = lo + 1e-6
    ax.plot([lo, hi], [lo, hi], "--", color="gray", lw=1, label="equal scores")
    sc = ax.scatter(de, dm, c=lr, cmap="viridis", s=14, zorder=2)
    fig.colorbar(sc, ax=ax, label="length reduction (fraction)")
    ax.set_xlabel("ensemble predicted disruption", fontsize=12)
    ax.set_ylabel("MFE predicted disruption", fontsize=12)
    tag = f"  (n={n})" if n is not None else ""
    title = f"{parent_name}{tag} — ensemble vs MFE predicted disruption"
    if headline is not None:
        title += f"\nheadline disagreement = {headline:.3f} (label-free)"
    ax.set_title(title, fontsize=11)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    return fig


def screen_ranking_fig(ranked):
    """Horizontal bar of the screening score per candidate parent, in ranked order
    (rank 1 on top), colored by which criterion produced it. Used by Task 3."""
    ids = [str(r["id"]) for r in ranked]
    scores = [float(r["screening_score"]) for r in ranked]
    bases = [r["screening_basis"] for r in ranked]
    colors = [
        ENSEMBLE_COLOR if b == "differently_ordered_pairs" else MFE_COLOR
        for b in bases
    ]
    fig, ax = plt.subplots(figsize=(7, 0.6 * len(ids) + 1.8))
    y = np.arange(len(ids))[::-1]  # rank 1 at the top
    ax.barh(y, scores, color=colors)
    ax.set_yticks(y)
    ax.set_yticklabels(ids)
    ax.set_xlabel("screening score (ensemble-vs-MFE disagreement)", fontsize=11)
    top = max(scores) if scores else 1.0
    ax.set_xlim(0, max(0.001, top) * 1.15)
    ax.set_title(
        "Candidate-parent screening (label-free)\n"
        "green = differently-ordered variant pairs; orange = headline disagreement",
        fontsize=10,
    )
    fig.tight_layout()
    return fig


def fig_to_base64(fig) -> str:
    """PNG base64 (for embedding in self-contained HTML). Closes the figure."""
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=120, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")
