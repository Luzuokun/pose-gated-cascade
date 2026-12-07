"""Figure S2. Full 11-check PoseBusters failure-mode lollipop for BRAF DiffSBDD poses.

Data: TableS7. Complements the compact profile in Figure 1B with percentages
of all molecules and of failing molecules, plus loose category grouping.
Not a monotone bar chart.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st

# Loose grouping for annotation only; not a new analysis.
CATEGORIES = {
    "minimum_distance_to_protein": "Protein contact",
    "volume_overlap_with_protein": "Protein contact",
    "bond_angles": "Local geometry",
    "bond_lengths": "Local geometry",
    "internal_steric_clash": "Intramolecular strain",
    "internal_energy": "Intramolecular strain",
    "sanitization": "Graph / chemistry",
    "inchi_convertible": "Graph / chemistry",
    "non-aromatic_ring_non-flatness": "Flatness",
    "double_bond_flatness": "Flatness",
    "aromatic_ring_flatness": "Flatness",
}

CAT_COLOR = {
    "Protein contact": "#3D5A80",
    "Local geometry": "#416989",
    "Intramolecular strain": "#6B7C8A",
    "Graph / chemistry": "#7A8490",
    "Flatness": "#9AA3AB",
}


def main():
    st.apply_style()
    df = pd.read_csv(st.DATA / "TableS7_braf_pb_failure_modes.csv")
    n = len(df)
    y = np.arange(n - 1, -1, -1)
    counts = df["Fail_count"].to_numpy()
    labels = [st.PB_CHECK_LABELS.get(c, c) for c in df["Check"]]
    cats = [CATEGORIES[c] for c in df["Check"]]
    colors = [CAT_COLOR[c] for c in cats]
    pct_all = df["Pct_of_all_mols"].to_numpy()
    pct_fail = df["Pct_of_failing_mols"].to_numpy()

    fig, ax = plt.subplots(figsize=(6.8, 5.7), facecolor=st.BG)
    fig.subplots_adjust(left=0.34, right=0.70, top=0.88, bottom=0.16)

    for yi, count, color, p_all, p_fail in zip(y, counts, colors, pct_all, pct_fail):
        ax.hlines(yi, 0, count, color=color, lw=1.8, zorder=2)
        ax.plot(count, yi, "o", color=color, ms=7.2, zorder=3, markeredgecolor="none")
        ax.text(count + 2.4, yi, f"{int(count)}", ha="left", va="center", fontsize=8.0, color=st.INK)
        ax.text(
            114,
            yi,
            f"{p_all:.1f} / {p_fail:.1f}",
            ha="left",
            va="center",
            fontsize=7.0,
            color=st.MUTED,
            clip_on=False,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.2)
    ax.set_xlabel("Molecules failing the check  (of 488 sanitized BRAF poses)", fontsize=8.5)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlim(0, 106)
    ax.set_ylim(-0.7, n - 0.35)
    st.restyle_axes(ax)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.xaxis.grid(True, color=st.GRID, lw=0.55, zorder=0)
    ax.set_axisbelow(True)

    # category brackets on the far left
    # y positions: rank 1 at y=10, rank 11 at y=0
    # Protein contact: min_dist (y=10) and volume (y=1) are not contiguous — don't force a single bracket
    # Just a compact legend of categories instead of misleading brackets.

    from matplotlib.lines import Line2D

    handles = [
        Line2D([0], [0], marker="o", color=col, markerfacecolor=col, markersize=7, lw=1.8, label=lab)
        for lab, col in CAT_COLOR.items()
    ]
    ax.text(
        114,
        n - 0.15,
        "% all / % failing",
        ha="left",
        va="bottom",
        fontsize=6.5,
        color=st.MUTED,
        clip_on=False,
    )
    ax.legend(
        handles=handles,
        loc="upper right",
        bbox_to_anchor=(1.02, 1.13),
        frameon=False,
        fontsize=7.3,
        ncol=3,
        handletextpad=0.35,
        columnspacing=1.0,
    )

    fig.text(
        0.05,
        0.02,
        "Values at right are % of all 488 molecules / % of the 222 that failed at least one check\n"
        "(a molecule may fail more than one check, so the second column need not sum to 100). "
        "Category colors are for readability only and were not used in the 22/22 pass/fail definition.",
        fontsize=6.3,
        color=st.MUTED,
        ha="left",
        va="bottom",
        linespacing=1.35,
    )

    st.savefig(fig, "FigS2_pb_failure_modes", tight=True)
    plt.close(fig)


if __name__ == "__main__":
    main()
