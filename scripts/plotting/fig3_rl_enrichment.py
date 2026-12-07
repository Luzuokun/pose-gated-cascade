"""Figure 3. RL Score@80 per seed (left) and BRAF enrich200 TL→RL slopes (right).

Data: TableS3 (BRAF RL), TableS4 (EGFR RL, seed 42 only), TableS5 (BRAF enrich200).
No error bars are drawn for EGFR (n = 1). The post-RL % < −9 tie (35.9 vs 36.1)
is left visible. Arm A seed-42 is a BRAF reference mark only.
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


ARM_COLOR = {"D": st.D, "C": st.C, "A": st.A}
ARM_LABEL = {"D": "D  gated", "C": "C  ungated", "A": "A  CLM-only"}


def load():
    braf_rl = pd.read_csv(st.DATA / "TableS3_braf_rl_multiseed.csv")
    egfr_rl = pd.read_csv(st.DATA / "TableS4_egfr_rl_seed42.csv")
    enrich = pd.read_csv(st.DATA / "TableS5_braf_enrich200.csv")
    return braf_rl, egfr_rl, enrich


def panel_score(ax, braf_rl, egfr_rl):
    """Cleveland / swarm of Score@80 points.

    Layout on x: two pocket groups. Within each group, arms on a categorical
    x, seeds as individual markers. No fake EGFR error bars.
    """
    # x positions
    # BRAF: C, D, A at 0, 1, 2; EGFR: C, D at 4.2, 5.2
    pos = {"BRAF_C": 0.0, "BRAF_D": 1.15, "BRAF_A": 2.30, "EGFR_C": 4.15, "EGFR_D": 5.30}
    seed_off = {42: -0.14, 7: 0.0, 13: 0.14}

    # BRAF D/C: three seeds
    for arm in ("C", "D"):
        sub = braf_rl[braf_rl["Arm"] == arm]
        for _, row in sub.iterrows():
            seed = int(row["Seed"])
            y = float(row["Score_at_80"])
            x = pos[f"BRAF_{arm}"] + seed_off[seed]
            ax.scatter(
                [x],
                [y],
                s=48,
                color=ARM_COLOR[arm],
                marker=st.SEED_MARKERS[seed],
                zorder=3,
                edgecolors="none",
            )
        # mean tick (three seeds) — from the plotted values, not a new claim
        mean_y = float(sub["Score_at_80"].mean())
        ax.hlines(
            mean_y,
            pos[f"BRAF_{arm}"] - 0.32,
            pos[f"BRAF_{arm}"] + 0.32,
            color=ARM_COLOR[arm],
            lw=1.15,
            zorder=2,
        )

    # Arm A seed 42 only — reference
    a = braf_rl[(braf_rl["Arm"] == "A") & (braf_rl["Seed"] == 42)]
    ax.scatter(
        [pos["BRAF_A"]],
        [float(a["Score_at_80"].iloc[0])],
        s=56,
        color=st.A,
        marker=st.SEED_MARKERS[42],
        zorder=3,
        edgecolors="white",
        linewidths=0.4,
    )
    ax.text(
        pos["BRAF_A"],
        float(a["Score_at_80"].iloc[0]) + 0.028,
        "seed 42",
        ha="center",
        va="bottom",
        fontsize=6.3,
        color=st.A,
    )

    # EGFR seed 42 only
    for arm in ("C", "D"):
        row = egfr_rl[egfr_rl["Arm"] == arm]
        y = float(row["Score_at_80"].iloc[0])
        ax.scatter(
            [pos[f"EGFR_{arm}"]],
            [y],
            s=64,
            color=ARM_COLOR[arm],
            marker=st.SEED_MARKERS[42],
            zorder=3,
            edgecolors="none",
        )
        ax.text(
            pos[f"EGFR_{arm}"],
            y + 0.028,
            f"{y:.2f}",
            ha="center",
            va="bottom",
            fontsize=6.6,
            color=ARM_COLOR[arm],
        )

    ax.set_ylabel("Composite Score@80", fontsize=8.5)
    ax.set_ylim(0.18, 0.72)
    ax.set_xlim(-0.6, 5.9)
    ax.set_xticks([1.15, 4.725])
    ax.set_xticklabels([])  # custom group labels below
    ax.text(1.15, -0.08, "BRAF  3OG7", ha="center", va="top", fontsize=8.2, transform=ax.get_xaxis_transform())
    ax.text(0.0, -0.13, "C", ha="center", va="top", fontsize=7.2, color=st.C, transform=ax.get_xaxis_transform())
    ax.text(1.15, -0.13, "D", ha="center", va="top", fontsize=7.2, color=st.D, transform=ax.get_xaxis_transform())
    ax.text(2.30, -0.13, "A", ha="center", va="top", fontsize=7.2, color=st.A, transform=ax.get_xaxis_transform())
    ax.text(4.725, -0.08, "EGFR  4WKQ", ha="center", va="top", fontsize=8.2, transform=ax.get_xaxis_transform())
    ax.text(4.15, -0.13, "C", ha="center", va="top", fontsize=7.2, color=st.C, transform=ax.get_xaxis_transform())
    ax.text(5.30, -0.13, "D", ha="center", va="top", fontsize=7.2, color=st.D, transform=ax.get_xaxis_transform())

    # group captions
    ax.text(1.15, 0.695, "3 seeds  (42, 7, 13)\nshort bars = mean", ha="center", va="top", fontsize=6.5, color=st.MUTED)
    ax.text(4.725, 0.695, "seed 42 only  (n = 1)\nno error bar", ha="center", va="top", fontsize=6.5, color=st.MUTED)

    # light separator
    ax.axvline(3.25, color="#D8D8D8", lw=0.7, zorder=0)
    st.restyle_axes(ax)
    ax.yaxis.grid(True, color=st.GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title("Reinforcement-learning Score@80", fontsize=9.2, loc="left", pad=8)


def _enrich_value(enrich, set_name, col):
    row = enrich[enrich["Set"] == set_name]
    if len(row) != 1:
        raise ValueError(f"expected one enrich200 row for {set_name}")
    return float(row[col].iloc[0])


def slope_metric(ax, enrich, col, title, ylabel, invert=False, note=None, ypad=None, label_off=None):
    x_tl, x_rl = 0.0, 1.0
    arms = ("D", "C", "A")
    label_off = label_off or {}
    for arm in arms:
        y0 = _enrich_value(enrich, f"TL_{arm}", col)
        y1 = _enrich_value(enrich, f"RL_{arm}", col)
        ax.plot([x_tl, x_rl], [y0, y1], color=ARM_COLOR[arm], lw=1.6, zorder=2, solid_capstyle="round")
        ax.scatter([x_tl], [y0], s=36, color=ARM_COLOR[arm], zorder=3, edgecolors="none")
        ax.scatter([x_rl], [y1], s=36, color=ARM_COLOR[arm], zorder=3, edgecolors="none")
        ax.text(x_tl - 0.06, y0 + label_off.get((arm, "TL"), 0), _fmt(y0, col), ha="right", va="center", fontsize=6.5, color=ARM_COLOR[arm])
        ax.text(x_rl + 0.06, y1 + label_off.get((arm, "RL"), 0), _fmt(y1, col), ha="left", va="center", fontsize=6.5, color=ARM_COLOR[arm])

    ax.set_xlim(-0.45, 1.45)
    ax.set_xticks([x_tl, x_rl])
    ax.set_xticklabels(["TL", "RL"], fontsize=8.0)
    ax.set_ylabel(ylabel, fontsize=8.0)
    ax.set_title(title, fontsize=9.0, loc="left", pad=6)
    if ypad is not None:
        ax.set_ylim(*ypad)
    if invert:
        ax.invert_yaxis()
    if note:
        ax.text(
            0.5,
            -0.22,
            note,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=6.5,
            color=st.MUTED,
        )
    st.restyle_axes(ax)


def _fmt(v, col):
    if col.startswith("pct"):
        return f"{v:.1f}"
    return f"{v:.3f}"


def main():
    st.apply_style()
    braf_rl, egfr_rl, enrich = load()

    fig = plt.figure(figsize=(6.8, 6.15), facecolor=st.BG)
    gs = fig.add_gridspec(
        2,
        2,
        width_ratios=[1.15, 1.0],
        height_ratios=[1.0, 1.0],
        wspace=0.32,
        hspace=0.58,
        left=0.09,
        right=0.98,
        top=0.90,
        bottom=0.12,
    )
    ax_score = fig.add_subplot(gs[:, 0])
    ax_pct = fig.add_subplot(gs[0, 1])
    ax_vina = fig.add_subplot(gs[1, 1])

    panel_score(ax_score, braf_rl, egfr_rl)

    # % < -9: do not hide the tie
    slope_metric(
        ax_pct,
        enrich,
        "pct_lt_minus9",
        "BRAF enrich200   ·   % with Vina < −9",
        "% of scored ligands",
        invert=False,
        note="RL D 35.9% and RL C 36.1% are essentially tied.",
        ypad=(8, 58),
        label_off={("D", "RL"): -2.6, ("C", "RL"): 1.4, ("A", "RL"): 4.8},
    )
    # mean Vina: invert so more negative (better) is upward
    slope_metric(
        ax_vina,
        enrich,
        "Vina_mean",
        "BRAF enrich200   ·   mean Vina",
        "Mean Vina  (kcal·mol⁻¹)",
        invert=True,
        note="Axis inverted: more negative (better) is upward.",
        ypad=(-9.30, -7.60),
        label_off={("D", "RL"): 0.0, ("C", "RL"): 0.10, ("A", "RL"): -0.08},
    )

    ax_score.text(-0.10, 1.04, "A", transform=ax_score.transAxes, fontsize=12, fontweight="bold", ha="left", va="bottom")
    ax_pct.text(-0.16, 1.12, "B", transform=ax_pct.transAxes, fontsize=12, fontweight="bold", ha="left", va="bottom")
    ax_vina.text(-0.16, 1.12, "C", transform=ax_vina.transAxes, fontsize=12, fontweight="bold", ha="left", va="bottom")

    handles = [
        Line2D([0], [0], marker="o", color=st.D, markerfacecolor=st.D, markersize=7, lw=1.6, label="D  gated"),
        Line2D([0], [0], marker="o", color=st.C, markerfacecolor=st.C, markersize=7, lw=1.6, label="C  ungated"),
        Line2D([0], [0], marker="o", color=st.A, markerfacecolor=st.A, markersize=7, lw=1.6, label="A  CLM-only (BRAF, seed 42)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#444444", markersize=6, lw=0, label="seed 42"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="#444444", markersize=6, lw=0, label="seed 7"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor="#444444", markersize=6.5, lw=0, label="seed 13"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        ncol=6,
        bbox_to_anchor=(0.55, 1.01),
        frameon=False,
        fontsize=7.4,
        handletextpad=0.35,
        columnspacing=1.05,
    )

    st.savefig(fig, "Fig3_rl_and_enrichment", tight=False)
    plt.close(fig)


if __name__ == "__main__":
    main()
