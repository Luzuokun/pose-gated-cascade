"""Figure S1. BRAF enrich200 TL→RL slopes for mean Vina, % < −8, and % < −9.

Complement to main-text Figure 3 (which already shows Score@80, % < −9, and mean Vina).
Data: TableS5 only. Not a bar chart.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st
import pandas as pd

ARM_COLOR = {"D": st.D, "C": st.C, "A": st.A}


def _val(df, set_name, col):
    row = df[df["Set"] == set_name]
    if len(row) != 1:
        raise ValueError(set_name)
    return float(row[col].iloc[0])


def _fmt(v, kind):
    if kind == "pct":
        return f"{v:.1f}"
    return f"{v:.3f}"


def slope(ax, df, col, title, ylabel, kind="pct", invert=False, ylim=None, collisions=None):
    x0, x1 = 0.0, 1.0
    positions = {}
    for arm in ("D", "C", "A"):
        y0 = _val(df, f"TL_{arm}", col)
        y1 = _val(df, f"RL_{arm}", col)
        ax.plot([x0, x1], [y0, y1], color=ARM_COLOR[arm], lw=1.7, zorder=2, solid_capstyle="round")
        ax.scatter([x0, x1], [y0, y1], s=40, color=ARM_COLOR[arm], zorder=3, edgecolors="none")
        positions[(arm, "TL")] = y0
        positions[(arm, "RL")] = y1

    def label_y(arm, stage, y):
        off = 0.0
        if collisions and (arm, stage) in collisions:
            off = collisions[(arm, stage)]
        return y + off

    for arm in ("D", "C", "A"):
        y0 = positions[(arm, "TL")]
        y1 = positions[(arm, "RL")]
        ax.text(
            x0 - 0.07,
            label_y(arm, "TL", y0),
            _fmt(y0, kind),
            ha="right",
            va="center",
            fontsize=7.0,
            color=ARM_COLOR[arm],
        )
        ax.text(
            x1 + 0.07,
            label_y(arm, "RL", y1),
            _fmt(y1, kind),
            ha="left",
            va="center",
            fontsize=7.0,
            color=ARM_COLOR[arm],
        )

    ax.set_xlim(-0.48, 1.48)
    ax.set_xticks([x0, x1])
    ax.set_xticklabels(["TL", "RL"], fontsize=8.5)
    ax.set_ylabel(ylabel, fontsize=8.3)
    ax.set_title(title, fontsize=9.2, loc="left", pad=8)
    if ylim is not None:
        ax.set_ylim(*ylim)
    if invert:
        ax.invert_yaxis()
    st.restyle_axes(ax)
    ax.yaxis.grid(True, color=st.GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)


def main():
    st.apply_style()
    df = pd.read_csv(st.DATA / "TableS5_braf_enrich200.csv")

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(6.8, 3.95),
        facecolor=st.BG,
        gridspec_kw={"wspace": 0.42},
    )
    fig.subplots_adjust(left=0.09, right=0.98, top=0.80, bottom=0.18)

    slope(
        axes[0],
        df,
        "Vina_mean",
        "Mean Vina",
        "Mean Vina  (kcal·mol⁻¹)",
        kind="vina",
        invert=True,
        ylim=(-9.25, -7.65),
        collisions={("A", "RL"): -0.07, ("D", "RL"): 0.06, ("C", "RL"): 0.02},
    )
    axes[0].text(
        0.5,
        -0.16,
        "more negative (better) is upward",
        transform=axes[0].transAxes,
        ha="center",
        va="top",
        fontsize=6.4,
        color=st.MUTED,
    )

    slope(
        axes[1],
        df,
        "pct_lt_minus8",
        "Fraction with Vina < −8",
        "% of scored ligands",
        kind="pct",
        ylim=(42, 90),
    )

    slope(
        axes[2],
        df,
        "pct_lt_minus9",
        "Fraction with Vina < −9",
        "% of scored ligands",
        kind="pct",
        ylim=(8, 58),
        collisions={("C", "RL"): 1.8, ("D", "RL"): -1.8},
    )
    axes[2].text(
        0.5,
        -0.16,
        "RL D 35.9% ≈ RL C 36.1%",
        transform=axes[2].transAxes,
        ha="center",
        va="top",
        fontsize=6.4,
        color=st.MUTED,
    )

    for letter, ax in zip("ABC", axes):
        ax.text(-0.14, 1.10, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", ha="left", va="bottom")

    handles = [
        Line2D([0], [0], marker="o", color=st.D, markerfacecolor=st.D, markersize=7, lw=1.7, label="D  gated"),
        Line2D([0], [0], marker="o", color=st.C, markerfacecolor=st.C, markersize=7, lw=1.7, label="C  ungated"),
        Line2D([0], [0], marker="o", color=st.A, markerfacecolor=st.A, markersize=7, lw=1.7, label="A  CLM-only"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        ncol=3,
        bbox_to_anchor=(0.55, 1.01),
        frameon=False,
        fontsize=8.0,
    )

    st.savefig(fig, "FigS1_braf_enrich200_slopes", tight=False)
    plt.close(fig)


if __name__ == "__main__":
    main()
