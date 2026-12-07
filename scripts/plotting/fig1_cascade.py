"""Figure 1. Cascade schematic (panel A) and BRAF PoseBusters failure-mode lollipop (panel B).

Quantities are taken from the source manuscript and Tables S6 and S7.
Arm C is the ungated library (a bypass of the gate), not the set of PB failures.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st


def rbox(ax, x, y, w, h, facecolor, edgecolor, lw=0.9, rs=0.010, z=2):
    p = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0,rounding_size={rs}",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=z,
        clip_on=False,
    )
    ax.add_patch(p)
    return p


def arrow(ax, x1, y1, x2, y2, color=st.INK, lw=1.05, ms=11, style="-|>", z=3, shrinkB=1.0):
    a = FancyArrowPatch(
        (x1, y1),
        (x2, y2),
        arrowstyle=style,
        mutation_scale=ms,
        linewidth=lw,
        color=color,
        zorder=z,
        clip_on=False,
        shrinkA=0,
        shrinkB=shrinkB,
    )
    ax.add_patch(a)
    return a


def text(ax, x, y, s, **kwargs):
    kwargs.setdefault("ha", "center")
    kwargs.setdefault("va", "center")
    kwargs.setdefault("color", st.INK)
    kwargs.setdefault("clip_on", False)
    kwargs.setdefault("zorder", 5)
    return ax.text(x, y, s, **kwargs)


def draw_funnel(ax, x_mid, y_top, y_bot, w_top, w_bot, facecolor, edgecolor):
    x0t, x1t = x_mid - w_top / 2, x_mid + w_top / 2
    x0b, x1b = x_mid - w_bot / 2, x_mid + w_bot / 2
    verts = [(x0t, y_top), (x1t, y_top), (x1b, y_bot), (x0b, y_bot)]
    poly = Polygon(
        verts,
        closed=True,
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=1.15,
        zorder=2,
        clip_on=False,
    )
    ax.add_patch(poly)
    return verts


def panel_letter(ax, s, x=0.0, y=1.02):
    ax.text(
        x,
        y,
        s,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=12,
        fontweight="bold",
        color=st.INK,
        clip_on=False,
        zorder=10,
    )


def draw_panel_a(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    panel_letter(ax, "A", x=0.0, y=1.015)

    # --- pocket badges ---
    rbox(ax, 0.03, 0.925, 0.45, 0.058, "#EEF3F8", st.D, lw=0.8, rs=0.008)
    text(ax, 0.255, 0.954, "Primary  ·  BRAF  3OG7  (vemurafenib)", fontsize=7.3, fontweight="bold", color=st.D)
    rbox(ax, 0.52, 0.925, 0.45, 0.058, "#F5F0E8", "#8A7A5A", lw=0.8, rs=0.008)
    text(ax, 0.745, 0.954, "Replication  ·  EGFR  4WKQ  (gefitinib; C/D)", fontsize=7.3, fontweight="bold", color="#5A4A32")

    # --- DiffSBDD ---
    rbox(ax, 0.16, 0.805, 0.42, 0.095, "#F3F4F6", st.RULE, lw=1.0, rs=0.011)
    text(ax, 0.37, 0.862, "DiffSBDD  ·  3D pocket-conditioned sampling", fontsize=8.3, fontweight="bold")
    text(ax, 0.37, 0.830, "N ≈ 500 per pocket  ·  CrossDocked conditional full-atom", fontsize=6.9, color=st.MUTED)

    # sanitize arrow + count pill
    arrow(ax, 0.37, 0.805, 0.37, 0.758, lw=1.1, ms=11)
    rbox(ax, 0.175, 0.748, 0.39, 0.028, "#FFFFFF", "#D0D0D0", lw=0.5, rs=0.006, z=4)
    text(ax, 0.37, 0.762, "sanitize   ·   488 BRAF    486 EGFR  retained", fontsize=6.8, color=st.INK, zorder=6)

    # --- funnel ---
    mid = 0.37
    y_top, y_bot = 0.728, 0.548
    draw_funnel(ax, mid, y_top, y_bot, w_top=0.34, w_bot=0.150, facecolor=st.FUNNEL_FILL, edgecolor=st.FUNNEL_EDGE)
    text(ax, mid, 0.705, "PoseBusters gate", fontsize=8.4, fontweight="bold", color=st.D)
    text(ax, mid, 0.682, "22 / 22 physical-validity checks", fontsize=6.9, color=st.D)
    text(ax, mid, 0.650, "full pass", fontsize=6.5, color=st.MUTED)
    text(ax, mid, 0.626, "BRAF   266/488  (54.5%)", fontsize=7.3, fontweight="bold", color=st.D)
    text(ax, mid, 0.603, "EGFR   260/486  (53.5%)", fontsize=7.3, fontweight="bold", color=st.D)

    # Failures drip — NOT arm C
    arrow(ax, 0.225, 0.630, 0.12, 0.575, color=st.FAIL, lw=0.9, ms=8, style="-")
    rbox(ax, 0.015, 0.498, 0.155, 0.078, "#F4F4F4", st.FAIL, lw=0.7, rs=0.009)
    text(ax, 0.092, 0.552, "Excluded from D", fontsize=6.4, color=st.MUTED)
    text(ax, 0.092, 0.532, "222 BRAF poses", fontsize=6.7, fontweight="bold", color=st.FAIL)
    text(ax, 0.092, 0.514, "fail ≥1 check  (B)", fontsize=6.3, color=st.MUTED)

    # Bypass for arm C from the sanitized pill, around the funnel
    # start at right edge of sanitize pill
    arrow(ax, 0.565, 0.762, 0.78, 0.762, color=st.C, lw=1.2, ms=10, style="-")
    arrow(ax, 0.78, 0.762, 0.78, 0.505, color=st.C, lw=1.2, ms=11)
    text(ax, 0.885, 0.762, "ungated\nbypass", fontsize=6.6, color=st.C, ha="left", va="center", fontweight="bold", linespacing=1.2)
    text(ax, 0.885, 0.722, "no PB filter", fontsize=6.3, color=st.C, ha="left")

    # Pass down from funnel to D
    arrow(ax, mid, 0.548, mid, 0.505, color=st.D, lw=1.2, ms=11)

    # --- corpora D and C ---
    rbox(ax, 0.195, 0.398, 0.35, 0.105, st.D_LIGHT, st.D, lw=1.15, rs=0.011)
    text(ax, 0.370, 0.480, "Arm D   ·   pose-gated  (primary)", fontsize=7.4, fontweight="bold", color=st.D)
    text(ax, 0.370, 0.455, "BRAF  266 unique     EGFR  260 unique", fontsize=7.0)
    text(ax, 0.370, 0.422, "PB full-pass SMILES only", fontsize=6.5, color=st.MUTED)

    rbox(ax, 0.605, 0.398, 0.35, 0.105, st.C_LIGHT, st.C, lw=1.15, rs=0.011)
    text(ax, 0.780, 0.480, "Arm C   ·   ungated cascade", fontsize=7.4, fontweight="bold", color=st.C)
    text(ax, 0.780, 0.455, "BRAF  468 unique     EGFR  445 unique", fontsize=7.0)
    text(ax, 0.780, 0.432, "full sanitized library, no PB gate", fontsize=6.5, color=st.MUTED)
    text(ax, 0.780, 0.414, "20 invalid SMILES dropped on BRAF", fontsize=6.3, color=st.MUTED)

    # converge to TL
    arrow(ax, 0.37, 0.398, 0.37, 0.355, color=st.D, lw=1.05, ms=10)
    arrow(ax, 0.78, 0.398, 0.78, 0.355, color=st.C, lw=1.05, ms=10)
    arrow(ax, 0.37, 0.355, 0.48, 0.328, color=st.D, lw=1.05, ms=10)
    arrow(ax, 0.78, 0.355, 0.67, 0.328, color=st.C, lw=1.05, ms=10)

    rbox(ax, 0.16, 0.218, 0.68, 0.110, "#F3F4F6", st.RULE, lw=1.0, rs=0.011)
    text(ax, 0.50, 0.304, "REINVENT4 transfer learning, then Vina-scored RL", fontsize=8.1, fontweight="bold")
    text(ax, 0.50, 0.279, "TL: 30 epochs, 4 sampling seeds (42, 7, 13, 99)  ·  matched hyperparameters", fontsize=6.7, color=st.MUTED)
    text(ax, 0.50, 0.258, "RL: 80 steps  ·  geometric mean of Vina 0.55, QED 0.25, SA 0.20", fontsize=6.7, color=st.MUTED)
    text(ax, 0.50, 0.237, "BRAF RL: seeds 42, 7, 13      EGFR RL: seed 42 only", fontsize=6.7, color=st.MUTED)

    arrow(ax, 0.50, 0.218, 0.50, 0.188, lw=1.05, ms=10)

    rbox(ax, 0.16, 0.112, 0.68, 0.074, "#F7F7F7", st.RULE, lw=0.85, rs=0.011)
    text(ax, 0.50, 0.162, "Evaluation", fontsize=7.8, fontweight="bold")
    text(
        ax,
        0.50,
        0.136,
        "Chemistry (validity, QED, SA)   ·   Score@80   ·   enrich200 docking (BRAF only)",
        fontsize=6.7,
        color=st.MUTED,
    )

    # --- context arms (visually secondary) ---
    rbox(ax, 0.015, 0.012, 0.455, 0.082, st.B_LIGHT, st.B_ARM, lw=0.7, rs=0.009)
    text(ax, 0.04, 0.074, "Arm B  ·  3D-only context", fontsize=6.9, fontweight="bold", color=st.B_ARM, ha="left")
    text(
        ax,
        0.04,
        0.044,
        "DiffSBDD ± PoseBusters on BRAF; chemical and pose\nmetrics only — no REINVENT remodeling.",
        fontsize=6.2,
        color=st.MUTED,
        ha="left",
        va="center",
        linespacing=1.35,
    )

    rbox(ax, 0.53, 0.012, 0.455, 0.082, st.A_LIGHT, st.A, lw=0.7, rs=0.009)
    text(ax, 0.555, 0.074, "Arm A  ·  CLM-only baseline (BRAF study)", fontsize=6.9, fontweight="bold", color=st.A, ha="left")
    text(
        ax,
        0.555,
        0.044,
        "EGFR/kinase ChEMBL prior, size-matched to C (n = 468),\nthen TL / Vina RL on BRAF 3OG7  ·  cross-kinase caveat.",
        fontsize=6.2,
        color=st.MUTED,
        ha="left",
        va="center",
        linespacing=1.35,
    )


def draw_panel_b(ax, df):
    n = len(df)
    ax.set_xlim(0, 128)
    ax.set_ylim(-0.7, n - 0.30)
    panel_letter(ax, "B", x=-0.55, y=1.04)

    y = np.arange(n - 1, -1, -1)
    counts = df["Fail_count"].to_numpy()
    labels = [st.PB_CHECK_LABELS.get(c, c) for c in df["Check"]]
    pct_all = df["Pct_of_all_mols"].to_numpy()
    colors = [st.D if i < 3 else st.FAIL for i in range(n)]

    for yi, count, color, p in zip(y, counts, colors, pct_all):
        ax.hlines(yi, 0, count, color=color, lw=1.65, zorder=2)
        ax.plot(count, yi, "o", color=color, ms=6.0, zorder=3, markeredgecolor="none")
        ax.text(count + 2.4, yi, f"{int(count)}", ha="left", va="center", fontsize=7.6, color=st.INK)
        ax.text(count + 12.0, yi, f"{p:.1f}%", ha="left", va="center", fontsize=6.5, color=st.MUTED)

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.6)
    ax.set_xlabel("Molecules failing the check  (of 488)", fontsize=8.0, labelpad=4)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_title("BRAF PoseBusters failure modes", fontsize=9.0, loc="left", pad=10, color=st.INK)
    st.restyle_axes(ax)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.xaxis.grid(True, color=st.GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)


def main():
    st.apply_style()
    df = pd.read_csv(st.DATA / "TableS7_braf_pb_failure_modes.csv")

    # Print-width canvas so 8–9 pt type remains readable at 6.5 in on the page.
    # Panel B needs a wide left margin for check-name labels.
    fig = plt.figure(figsize=(6.8, 8.55), facecolor=st.BG)
    gs_a = fig.add_gridspec(top=0.968, bottom=0.455, left=0.03, right=0.98)
    gs_b = fig.add_gridspec(top=0.420, bottom=0.095, left=0.32, right=0.86)
    ax_a = fig.add_subplot(gs_a[0, 0])
    ax_b = fig.add_subplot(gs_b[0, 0])
    draw_panel_a(ax_a)
    draw_panel_b(ax_b, df)

    fig.text(
        0.32,
        0.012,
        "Percentages in B are of all 488 sanitized BRAF molecules.\n"
        "A molecule may fail more than one check. See also Figure S2 and Table S7.",
        fontsize=6.6,
        color=st.MUTED,
        ha="left",
        va="bottom",
        linespacing=1.35,
    )

    st.savefig(fig, "Fig1_cascade_and_failures", tight=False)
    plt.close(fig)


if __name__ == "__main__":
    main()
