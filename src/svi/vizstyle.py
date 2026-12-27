"""Shared matplotlib style for the project figures (static PNGs on a white surface).

Palette: the validated default categorical slots 1-3 and the blue sequential ramp (dataviz reference palette).
Use slots in this fixed order; never cycle. Text stays in the ink colours, never the series colour.
"""
import matplotlib as mpl

SURFACE = "#ffffff"
INK = "#191919"
INK_2 = "#666666"
GRID = "#e6e6e6"
SERIES = ["#257de0", "#f47230", "#00b894"]          # slots 1-3: blue, orange, aqua
BLUE_RAMP = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac",
             "#0f4a96", "#0e3d7e"]                     # step 250 -> 700 (light -> dark = short -> long)
NEUTRAL = "#9c9c9c"
CRITICAL = "#dc3c3d"


def apply() -> None:
    mpl.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "axes.edgecolor": GRID, "axes.labelcolor": INK_2, "axes.titlecolor": INK, "axes.titlesize": 11,
        "axes.titleweight": "semibold", "axes.labelsize": 9.5, "axes.grid": True, "grid.color": GRID,
        "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": INK_2, "ytick.color": INK_2, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "legend.frameon": False, "legend.fontsize": 8.5, "lines.linewidth": 2.0, "font.size": 9.5,
        "font.family": "DejaVu Sans", "savefig.dpi": 160, "savefig.bbox": "tight",
    })


def ramp(n: int) -> list[str]:
    """n colours from the blue ramp, evenly spaced (light = first)."""
    if n == 1:
        return [BLUE_RAMP[4]]
    return [BLUE_RAMP[round(i * (len(BLUE_RAMP) - 1) / (n - 1))] for i in range(n)]
