"""Figure 2. Multi-seed TL chemistry: per-seed slopegraphs and Δ(D−C) forest plots.

Data: TableS1 (BRAF) and TableS2 (EGFR) only. No invented rows.
SA is plotted so that 'lower is better' is unambiguous; the forest uses
a D-advantage scale on which positive values favor the gated arm.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st

SEEDS = list(st.SEED_ORDER)
# Light, distinguishable connector tints (not a rainbow legend of arms)
SEED_LINE = {
    42: "#4A4A4A",
    7: "#6A6A6A",
    13: "#8A8A8A",
    99: "#A0A0A0",
}


def load():
    braf = pd.read_csv(st.DATA / "TableS1_braf_tl_multiseed.csv")
    egfr = pd.read_csv(st.DATA / "TableS2_egfr_tl_multiseed.csv")
    braf["Pocket"] = "BRAF"
    egfr["Pocket"] = "EGFR"
    # Harmonize column names
    egfr = egfr.rename(columns={"QED": "QED_mean", "SA": "SA_mean"})
    return braf, egfr


def value(df, arm, seed, col):
    row = df[(df["Arm"] == arm) & (df["Seed"] == seed)]
    if len(row) != 1:
        raise ValueError(f"expected one row for {arm} seed {seed} col {col}, got {len(row)}")
    return float(row[col].iloc[0])


def slope_panel(ax, df, col, ylabel, title, ylim, invert=False, annotate_sa=False):
    x_c, x_d = 0.0, 1.0
    for seed in SEEDS:
        yc = value(df, "C", seed, col)
        yd = value(df, "D", seed, col)
        ax.plot(
            [x_c, x_d],
            [yc, yd],
            color=SEED_LINE[seed],
            lw=1.05,
            zorder=2,
            solid_capstyle="round",
        )
        ax.scatter([x_c], [yc], s=28, color=st.C, zorder=3, edgecolors="none")
        ax.scatter(
            [x_d],
            [yd],
            s=28,
            color=st.D,
            zorder=3,
            edgecolors="none",
            marker=st.SEED_MARKERS[seed],
        )
        # seed marker also on C, smaller consistency: use same marker both sides
        ax.scatter(
            [x_c],
            [yc],
            s=28,
            color=st.C,
            zorder=4,
            edgecolors="none",
            marker=st.SEED_MARKERS[seed],
        )

    ax.set_xlim(-0.28, 1.28)
    ax.set_xticks([x_c, x_d])
    ax.set_xticklabels(["C\nungated", "D\ngated"], fontsize=7.6)
    ax.set_ylabel(ylabel, fontsize=8.0)
    ax.set_title(title, fontsize=9.0, pad=6, loc="left", color=st.INK)
    if ylim is not None:
        ax.set_ylim(*ylim)
    if invert:
        ax.invert_yaxis()
    st.restyle_axes(ax)
    if annotate_sa:
        ax.text(
            1.0,
            0.02,
            "lower is better",
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=6.6,
            color=st.MUTED,
            style="italic",
        )


def forest_panel(ax, braf, egfr, metric, title, signed="D_minus_C", xlabel="", show_ylabels=True):
    """Plot per-seed Δ, with pockets offset on y. signed='D_minus_C' or 'C_minus_D'."""
    y_braf = 1.0
    y_egfr = 0.0
    jitter = {-0.18: 42, -0.06: 7, 0.06: 13, 0.18: 99}
    # actually map seed to offset
    offsets = {42: -0.18, 7: -0.06, 13: 0.06, 99: 0.18}

    def deltas(df):
        out = []
        for seed in SEEDS:
            d = value(df, "D", seed, metric)
            c = value(df, "C", seed, metric)
            out.append((seed, (d - c) if signed == "D_minus_C" else (c - d)))
        return out

    ax.axvline(0.0, color=st.RULE, lw=0.8, zorder=1)
    for y, df, pocket, face in (
        (y_braf, braf, "BRAF", "#2B2B2B"),
        (y_egfr, egfr, "EGFR", "#2B2B2B"),
    ):
        ds = deltas(df)
        xs = [v for _, v in ds]
        # thin line from 0 to each point? No, just dots; maybe a short mean tick
        for seed, v in ds:
            ax.plot(
                [v],
                [y + offsets[seed]],
                marker=st.SEED_MARKERS[seed],
                color=st.D,
                ms=6.0,
                zorder=3,
                linestyle="none",
                markeredgecolor="none",
            )
        mean_v = float(np.mean(xs))
        ax.plot([mean_v], [y], marker="|", color=st.INK, ms=12, mew=1.4, zorder=4)

    ax.set_yticks([y_egfr, y_braf])
    if show_ylabels:
        ax.set_yticklabels(["EGFR", "BRAF"], fontsize=8.0)
    else:
        ax.set_yticklabels([])
    ax.set_ylim(-0.55, 1.55)
    ax.set_title(title, fontsize=9.0, pad=6, loc="left", color=st.INK)
    ax.set_xlabel(xlabel, fontsize=7.6)
    st.restyle_axes(ax)
    ax.xaxis.grid(True, color=st.GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)


def main():
    st.apply_style()
    braf, egfr = load()

    fig = plt.figure(figsize=(6.8, 8.35), facecolor=st.BG)
    gs = fig.add_gridspec(
        3,
        3,
        height_ratios=[1.15, 1.15, 0.95],
        hspace=0.58,
        wspace=0.38,
        left=0.11,
        right=0.98,
        top=0.97,
        bottom=0.10,
    )

    # Row labels as panel titles include pocket
    # Limits chosen from data range with padding, not invented values
    # Validity: EGFR C ~0.779–0.802, D ~0.91; BRAF C 0.851–0.879, D 0.907–0.935
    # QED: BRAF C 0.49–0.51, D 0.55–0.56; EGFR C 0.58–0.59, D 0.61–0.63
    # SA: BRAF D 3.79–3.83, C 4.14–4.23; EGFR D 3.65–3.66, C 3.94–4.07

    specs = [
        ("Validity", "Validity", "Validity  (higher is better)", (0.75, 0.96), False),
        ("QED_mean", "QED", "QED  (higher is better)", (0.47, 0.66), False),
        ("SA_mean", "SA score", "SA  (lower is better)", (3.55, 4.35), False),
    ]

    # Row 0 BRAF, row 1 EGFR
    letters = {
        (0, 0): "A",
        (0, 1): "B",
        (0, 2): "C",
        (1, 0): "D",
        (1, 1): "E",
        (1, 2): "F",
        (2, 0): "G",
        (2, 1): "H",
        (2, 2): "I",
    }

    for col_i, (col, ylabel, title, ylim, invert) in enumerate(specs):
        ax_b = fig.add_subplot(gs[0, col_i])
        slope_panel(
            ax_b,
            braf,
            col,
            ylabel,
            f"BRAF  3OG7   ·   {title.split('  ')[0]}",
            ylim,
            invert=invert,
            annotate_sa=(col == "SA_mean"),
        )
        ax_e = fig.add_subplot(gs[1, col_i])
        slope_panel(
            ax_e,
            egfr,
            col,
            ylabel,
            f"EGFR  4WKQ   ·   {title.split('  ')[0]}",
            ylim,
            invert=invert,
            annotate_sa=(col == "SA_mean"),
        )
        for r, ax in enumerate((ax_b, ax_e)):
            ax.text(
                -0.20,
                1.08,
                letters[(r, col_i)],
                transform=ax.transAxes,
                fontsize=12,
                fontweight="bold",
                ha="left",
                va="bottom",
                color=st.INK,
                clip_on=False,
            )

    # Forest row: D advantage (positive = D better)
    ax_g = fig.add_subplot(gs[2, 0])
    forest_panel(
        ax_g,
        braf,
        egfr,
        "Validity",
        "Δ validity   (D − C)",
        signed="D_minus_C",
        xlabel="D − C   (positive: D better)",
    )
    ax_h = fig.add_subplot(gs[2, 1])
    forest_panel(
        ax_h,
        braf,
        egfr,
        "QED_mean",
        "Δ QED   (D − C)",
        signed="D_minus_C",
        xlabel="D − C   (positive: D better)",
        show_ylabels=False,
    )
    ax_i = fig.add_subplot(gs[2, 2])
    forest_panel(
        ax_i,
        braf,
        egfr,
        "SA_mean",
        "Δ SA   (C − D)",
        signed="C_minus_D",
        xlabel="C − D   (positive: D easier)",
        show_ylabels=False,
    )
    for i, ax in enumerate((ax_g, ax_h, ax_i)):
        ax.text(
            -0.20,
            1.12,
            letters[(2, i)],
            transform=ax.transAxes,
            fontsize=12,
            fontweight="bold",
            ha="left",
            va="bottom",
            color=st.INK,
            clip_on=False,
        )

    # Legends
    seed_handles = [
        Line2D(
            [0],
            [0],
            marker=st.SEED_MARKERS[s],
            color=SEED_LINE[s],
            markerfacecolor=st.D,
            markeredgecolor="none",
            markersize=6,
            lw=1.0,
            label=f"seed {s}",
        )
        for s in SEEDS
    ]
    arm_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=st.C, markersize=6.5, label="C  ungated"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=st.D, markersize=6.5, label="D  gated"),
        Line2D([0], [0], marker="|", color=st.INK, markersize=10, markeredgewidth=1.4, lw=0, label="four-seed mean (G–I)"),
    ]
    fig.legend(
        handles=arm_handles + seed_handles,
        loc="upper center",
        ncol=7,
        bbox_to_anchor=(0.54, 0.055),
        frameon=False,
        fontsize=7.5,
        handletextpad=0.4,
        columnspacing=1.1,
    )

    st.savefig(fig, "Fig2_tl_chemistry", tight=False)
    plt.close(fig)


if __name__ == "__main__":
    main()
