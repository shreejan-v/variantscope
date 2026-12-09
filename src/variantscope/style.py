"""Shared figure styling.

A deliberately restrained palette: one muted blue carries most of the
information, with a warm accent reserved for the few places where a
category genuinely needs to stand out.  Figures are written at 300 dpi and
in vector formats as well as raster, so the same file can go into a slide,
a thesis chapter or a journal submission without being redrawn.
"""

from __future__ import annotations

import matplotlib

# Agg is a non-interactive backend.  Selecting it explicitly means the CLI
# works over SSH and in CI, where no display is attached.
matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402  (must follow backend selection)

# Primary series colour, secondary, and an accent for emphasis.
PRIMARY = "#3a6b8f"
SECONDARY = "#9bb4c4"
ACCENT = "#c1664d"
MUTED = "#8a8f94"
GRID = "#d9dde0"

# Transitions and transversions are coloured differently in the substitution
# spectrum, because that split is the point of the figure.
SUBSTITUTION_COLOURS = {
    "C>A": SECONDARY,
    "C>G": SECONDARY,
    "C>T": PRIMARY,   # transition
    "T>A": SECONDARY,
    "T>C": PRIMARY,   # transition
    "T>G": SECONDARY,
}

LEVEL_COLOURS = {"ok": "#4a7c59", "info": MUTED, "warn": "#b8860b", "fail": ACCENT}

RC_PARAMS = {
    "figure.dpi": 110,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.edgecolor": "#55595c",
    "axes.linewidth": 0.8,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.frameon": False,
    "figure.facecolor": "white",
}


def apply_style() -> None:
    """Install the VariantScope look as the matplotlib default."""
    plt.rcParams.update(RC_PARAMS)


def finish(fig, axis, title: str, xlabel: str = "", ylabel: str = "") -> None:
    """Apply common cosmetics: titles, spine removal, tight layout."""
    axis.set_title(title, loc="left", fontweight="bold")
    if xlabel:
        axis.set_xlabel(xlabel)
    if ylabel:
        axis.set_ylabel(ylabel)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    fig.tight_layout()
