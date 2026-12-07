#!/usr/bin/env python3
"""Figure 5: representative docked poses vs co-crystal ligands."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.image import imread
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st

PANELDIR = st.ROOT / "frozen_source" / "pose_panels"

# (file, letter, title)
BRAF = [
    ("braf_xtal.png", "A", "Vemurafenib (3OG7)"),
    ("braf_top_decile.png", "B", "B1  top decile  −10.64"),
    ("braf_upper_mid.png", "C", "B2  upper mid  −9.53"),
    ("braf_mid.png", "D", "B3  mid  −8.98"),
    ("braf_mid_favorable.png", "E", "B4  mid-favorable  −8.58"),
]
EGFR = [
    ("egfr_xtal.png", "F", "Gefitinib (4WKQ)"),
    ("egfr_top_decile.png", "G", "E1  top decile  −8.09"),
    ("egfr_upper_mid.png", "H", "E2  upper mid  −7.98"),
    ("egfr_mid.png", "I", "E3  mid  −7.47"),
    ("egfr_mid_favorable.png", "J", "E4  mid-favorable  −7.62"),
]


def main():
    st.apply_style()
    fig, axes = plt.subplots(2, 5, figsize=(8.6, 4.15), dpi=300)
    fig.subplots_adjust(wspace=0.03, hspace=0.22, left=0.01, right=0.99, top=0.90, bottom=0.08)
    for row, panels, rowtitle in ((0, BRAF, "BRAF 3OG7"), (1, EGFR, "EGFR 4WKQ")):
        for col, (fn, letter, title) in enumerate(panels):
            ax = axes[row, col]
            img = imread(PANELDIR / fn)
            ax.imshow(img)
            ax.set_xticks([]); ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(True)
                spine.set_linewidth(0.4)
                spine.set_color(st.PANEL_EDGE)
            ax.set_title(title, fontsize=6.6, pad=2, loc="center")
            ax.text(0.03, 0.97, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
                    va="top", ha="left", color=st.INK,
                    bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.75))
        # row label on the left of first panel
        axes[row, 0].text(-0.04, 0.5, rowtitle, transform=axes[row, 0].transAxes,
                          rotation=90, va="center", ha="right", fontsize=7.5, color=st.INK)
    # no figure number in artwork
    st.FIGDIR = st.ROOT / "figures"
    # avoid tight crop of left row labels
    from matplotlib.transforms import Bbox
    fig.savefig(st.FIGDIR / "Figure5.png", dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(st.FIGDIR / "Figure5.pdf", facecolor="white", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(st.FIGDIR / "Figure5.svg", facecolor="white", bbox_inches="tight", pad_inches=0.08)
    print("wrote Figure5")
    plt.close(fig)


if __name__ == "__main__":
    main()
