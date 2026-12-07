"""Shared typography and colors for the 2026-11-11 pose-gated rewrite figures."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tables_and_plot_data"
FIGDIR = ROOT / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

# Arm colors (colorblind-friendly; D steel blue, C vermillion, A green)
D = "#3D5A80"
C = "#D55E00"
A = "#009E73"
B_ARM = "#6C6B8A"

D_LIGHT = "#D9E3EE"
C_LIGHT = "#F6DCC8"
A_LIGHT = "#D5EEE5"
B_LIGHT = "#E4E3EE"

INK = "#222222"
MUTED = "#5C5C5C"
RULE = "#8A8A8A"
GRID = "#E6E6E6"
PANEL_EDGE = "#C8C8C8"
FUNNEL_FILL = "#E8EEF4"
FUNNEL_EDGE = "#3D5A80"
FAIL = "#7A8490"
BG = "#FFFFFF"

# Seed markers (shared across figures)
SEED_MARKERS = {42: "o", 7: "s", 13: "^", 99: "D"}
SEED_ORDER = (42, 7, 13, 99)

FONT = "DejaVu Sans"
font_manager.fontManager.addfont("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf")
font_manager.fontManager.addfont("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf")


def apply_style():
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [FONT, "Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
            "axes.linewidth": 0.7,
            "axes.edgecolor": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "xtick.major.size": 3.2,
            "ytick.major.size": 3.2,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "axes.unicode_minus": True,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.dpi": 300,
            "savefig.facecolor": BG,
            "savefig.edgecolor": "none",
            "figure.facecolor": BG,
            "axes.facecolor": BG,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
        }
    )


def savefig(fig, stem, tight=True):
    """Write PNG (300 dpi), SVG, and PDF without a figure-number title in the file name text."""
    apply_style()
    kwargs = {"facecolor": BG, "edgecolor": "none"}
    if tight:
        kwargs["bbox_inches"] = "tight"
        kwargs["pad_inches"] = 0.04
    for ext in ("png", "svg", "pdf"):
        path = FIGDIR / f"{stem}.{ext}"
        fig.savefig(path, dpi=300, **kwargs)
        print(f"wrote {path}")


def restyle_axes(ax):
    ax.tick_params(length=3.2, width=0.7, color=INK, pad=2)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(INK)
        ax.spines[spine].set_linewidth(0.7)


# Pretty labels for PoseBusters checks (Table S7)
PB_CHECK_LABELS = {
    "minimum_distance_to_protein": "Minimum distance to protein",
    "bond_angles": "Bond angles",
    "bond_lengths": "Bond lengths",
    "internal_steric_clash": "Internal steric clash",
    "internal_energy": "Internal energy",
    "sanitization": "Sanitization",
    "inchi_convertible": "InChI convertible",
    "non-aromatic_ring_non-flatness": "Non-aromatic ring non-flatness",
    "double_bond_flatness": "Double-bond flatness",
    "volume_overlap_with_protein": "Volume overlap with protein",
    "aromatic_ring_flatness": "Aromatic-ring flatness",
}
