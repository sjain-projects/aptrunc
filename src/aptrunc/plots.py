"""M4 plots (CONTEXT 5.5): save figures to files by delegating to viz.py, so
there is a single figure implementation. Headless (Agg)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import viz  # noqa: E402


def frontier_plot(
    path,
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
    """Render the Pareto frontier to a PNG file (via viz.frontier_fig, Agg)."""
    fig = viz.frontier_fig(
        L_scaled,
        D_norm,
        on_frontier,
        leading_pos_global,
        leading_kind,
        prominence,
        method,
        parent_name,
        n=n,
    )
    fig.savefig(path, dpi=120)
    plt.close(fig)


def per_position_plot(path, positions_1based, tvd_i, parent_name, cand_label, method):
    """Render the per-position disruption trace to a PNG file (via viz, Agg)."""
    fig = viz.per_position_fig(positions_1based, tvd_i, parent_name, cand_label, method)
    fig.savefig(path, dpi=120)
    plt.close(fig)
