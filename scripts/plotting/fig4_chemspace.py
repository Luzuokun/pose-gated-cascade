#!/usr/bin/env python3
"""Figure 4: corpus chemical space (C-only vs PoseBusters-gated D) on both pockets."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st

DATA = st.DATA
SIDIR = st.ROOT / "si_figures"
SIDIR.mkdir(parents=True, exist_ok=True)


def _rows(name):
    with (DATA / name).open() as f:
        return list(csv.DictReader(f))


def _f(r, k):
    return float(r[k])


def main():
    st.apply_style()
    pca = _rows("pca_corpus_coordinates.csv")
    evr = _rows("pca_explained_variance.csv")
    smry = _rows("TableS9_chemspace_summary.csv")
    evr_map = {
        (r["pocket"], r["kind"], int(r["component"])): float(r["explained_variance_ratio"])
        for r in evr
        if r["kind"] == "corpus"
    }
    sets = {(r["pocket"], r["set"]): r for r in smry if r["kind"] == "corpus"}

    fig = plt.figure(figsize=(7.2, 6.4), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.42, wspace=0.32)

    # A, B: PCA
    for col, pocket, letter in ((0, "BRAF", "A"), (1, "EGFR", "B")):
        ax = fig.add_subplot(gs[0, col])
        pts = [r for r in pca if r["pocket"] == pocket]
        c_only = [r for r in pts if r["in_D"] == "0"]
        d = [r for r in pts if r["in_D"] == "1"]
        ax.scatter(
            [float(r["pc1"]) for r in c_only],
            [float(r["pc2"]) for r in c_only],
            s=14,
            c=st.C,
            alpha=0.55,
            linewidths=0,
            zorder=2,
            label="C-only (PB rejected)",
        )
        ax.scatter(
            [float(r["pc1"]) for r in d],
            [float(r["pc2"]) for r in d],
            s=16,
            c=st.D,
            alpha=0.75,
            linewidths=0,
            zorder=3,
            label="D (PB 22/22)",
        )
        v1 = evr_map[(pocket, "corpus", 1)] * 100
        v2 = evr_map[(pocket, "corpus", 2)] * 100
        ax.set_xlabel(f"PC1 ({v1:.1f}%)")
        ax.set_ylabel(f"PC2 ({v2:.1f}%)")
        ax.set_title(f"{pocket} corpus", loc="left", pad=4)
        ax.text(-0.16, 1.08, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")
        st.restyle_axes(ax)
        if col == 0:
            ax.legend(loc="upper right", frameon=False, markerscale=1.3, borderpad=0)
        nC, nD = len(c_only), len(d)
        ax.text(
            0.02,
            0.02,
            f"n = {nD} gated, {nC} rejected\nPC1+PC2 = {v1+v2:.1f}%",
            transform=ax.transAxes,
            va="bottom",
            ha="left",
            fontsize=7,
            color=st.MUTED,
        )

    # C: similarity
    ax = fig.add_subplot(gs[1, 0])
    ax.text(-0.16, 1.08, "C", transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")
    metrics = [
        ("Mean pairwise\nTanimoto", "sim_mean_pairwise"),
        ("Mean nearest-\nneighbor Tanimoto", "sim_mean_nn"),
        ("Scaffolds\nper molecule", "scaffolds_per_mol"),
    ]
    yticks = []
    yticklabels = []
    y = 8
    for pocket in ("BRAF", "EGFR"):
        for lab, key in (
            ("mean pairwise Tanimoto", "sim_mean_pairwise"),
            ("mean NN Tanimoto", "sim_mean_nn"),
            ("scaffolds per molecule", "scaffolds_per_mol"),
        ):
            dval = _f(sets[(pocket, "D_all")], key)
            cval = _f(sets[(pocket, "C_only")], key)
            ax.plot([cval, dval], [y, y], color=st.RULE, lw=1.0, zorder=1)
            ax.scatter([cval], [y], s=32, color=st.C, zorder=3, edgecolors="none")
            ax.scatter([dval], [y], s=32, color=st.D, zorder=3, edgecolors="none")
            yticks.append(y)
            yticklabels.append(f"{pocket}  {lab}")
            y -= 1
        y -= 0.4
    ax.set_yticks(yticks)
    ax.set_yticklabels(yticklabels)
    ax.set_xlabel("Value")
    ax.set_xlim(0.0, 1.05)
    ax.set_ylim(min(yticks) - 0.8, max(yticks) + 0.8)
    st.restyle_axes(ax)
    ax.set_title("Diversity does not collapse", loc="left", pad=4)
    ax.scatter([], [], s=32, color=st.C, label="C-only")
    ax.scatter([], [], s=32, color=st.D, label="D (gated)")
    ax.legend(loc="lower right", frameon=False)

    # D: reasonableness
    ax = fig.add_subplot(gs[1, 1])
    ax.text(-0.16, 1.08, "D", transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")
    # two groups: lipinski/pains as % and a couple of descriptors on a twin? Better two x scales is messy.
    # Use % for Lipinski and PAINS, and show MW / TPSA as standardized? 
    # Cleaner: Lipinski and PAINS as % on this panel; mention descriptors in SI.
    # Add MW mean as a second row group with its own axis annotation...
    # I'll plot Lipinski %, PAINS %, and (for context) mean MW on a split.
    items = [
        ("BRAF  Lipinski Ro5 pass", "lipinski_pass_frac", 100, "%"),
        ("BRAF  PAINS alert", "pains_any_frac", 100, "%"),
        ("EGFR  Lipinski Ro5 pass", "lipinski_pass_frac", 100, "%"),
        ("EGFR  PAINS alert", "pains_any_frac", 100, "%"),
    ]
    ys = np.arange(len(items))[::-1]
    for y, (lab, key, scale, _unit) in zip(ys, items):
        dval = _f(sets[(lab.split()[0], "D_all")], key) * scale
        cval = _f(sets[(lab.split()[0], "C_only")], key) * scale
        ax.plot([cval, dval], [y, y], color=st.RULE, lw=1.0, zorder=1)
        ax.scatter([cval], [y], s=32, color=st.C, zorder=3, edgecolors="none")
        ax.scatter([dval], [y], s=32, color=st.D, zorder=3, edgecolors="none")
        ax.text(max(cval, dval) + 1.5, y, f"{cval:.1f}→{dval:.1f}", va="center", fontsize=7, color=st.MUTED)
    ax.set_yticks(ys)
    ax.set_yticklabels([lab for lab, *_ in items])
    ax.set_xlabel("Percentage of molecules")
    ax.set_xlim(0, 115)
    ax.xaxis.set_major_formatter(PercentFormatter(decimals=0))
    st.restyle_axes(ax)
    ax.set_title("Reasonableness is mixed", loc="left", pad=4)

    st.savefig(fig, "Figure4")
    plt.close(fig)
    print("Figure 4 done")


if __name__ == "__main__":
    main()
