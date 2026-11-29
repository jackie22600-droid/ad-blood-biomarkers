"""Shared plotting style and palette for manuscript figures."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

PALETTE = {
    "blue": "#257de0",
    "orange": "#f47230",
    "aqua": "#00b894",
    "yellow": "#f2a600",
    "magenta": "#ee7fac",
    "green": "#008a17",
    "violet": "#6a4ce2",
    "red": "#ec4647",
    "ink": "#191919",
    "secondary": "#666666",
    "grid": "#e7e7e7",
    "baseline": "#c2c2c2",
    "surface": "#ffffff",
    "neutral": "#b8b8b8",
}

DIAGNOSIS_COLORS = {
    "CTL": PALETTE["blue"],
    "MCI": PALETTE["orange"],
    "AD": PALETTE["aqua"],
}
DIAGNOSIS_ORDER = ["CTL", "MCI", "AD"]


def apply_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "axes.edgecolor": PALETTE["baseline"],
            "axes.labelcolor": PALETTE["ink"],
            "axes.titlecolor": PALETTE["ink"],
            "axes.linewidth": 0.8,
            "xtick.color": PALETTE["secondary"],
            "ytick.color": PALETTE["secondary"],
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
            "legend.frameon": False,
            "figure.facecolor": PALETTE["surface"],
            "axes.facecolor": PALETTE["surface"],
            "savefig.facecolor": PALETTE["surface"],
            "grid.color": PALETTE["grid"],
            "grid.linewidth": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def save_figure(fig: plt.Figure, base: Path) -> None:
    base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def p_stars(p: float) -> str:
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""
