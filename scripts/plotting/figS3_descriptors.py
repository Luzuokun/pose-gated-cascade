#!/usr/bin/env python3
"""Figure S3: descriptor distributions for C-only vs D corpora."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st

# save into si_figures
st.FIGDIR = st.ROOT / "si_figures"
st.FIGDIR.mkdir(parents=True, exist_ok=True)

KEYS = [
    ("mw", "Molecular weight", "Da"),
    ("tpsa", "TPSA", "Å²"),
    ("rotatable_bonds", "Rotatable bonds", "count"),
    ("rings", "Ring count", "count"),
    ("aromatic_rings", "Aromatic rings", "count"),
    ("hbd", "Lipinski HBD", "count"),
    ("hba", "Lipinski HBA", "count"),
    ("slogp", "Wildman–Crippen logP", ""),
]


def _mols():
    with (st.DATA / "corpus_molecule_descriptors.csv").open() as f:
        return list(csv.DictReader(f))


def main():
    st.apply_style()
    rows = _mols()
    fig, axes = plt.subplots(2, 4, figsize=(8.4, 5.2), dpi=300)
    letters = "ABCDEFGH"
    for ax, (key, title, unit), letter in zip(axes.ravel(), KEYS, letters):
        for pocket, linestyle, marker in (("BRAF", "-", "o"), ("EGFR", "--", "s")):
            for lab, color, in_d in (("C-only", st.C, "0"), ("D", st.D, "1")):
                vals = np.array(
                    [float(r[key]) for r in rows if r["pocket"] == pocket and r["in_D"] == in_d],
                    dtype=float,
                )
                # violin-like: a slim box + jitter is messy in 8 panels; use boxplots grouped
        # grouped boxplots: positions 0,1 BRAF C/D, 3,4 EGFR C/D
        data = []
        colors = []
        pos = []
        for i, pocket in enumerate(("BRAF", "EGFR")):
            base = i * 3
            for j, (lab, color, in_d) in enumerate((("C-only", st.C, "0"), ("D", st.D, "1"))):
                vals = [float(r[key]) for r in rows if r["pocket"] == pocket and r["in_D"] == in_d]
                data.append(vals)
                colors.append(color)
                pos.append(base + j)
        bp = ax.boxplot(
            data,
            positions=pos,
            widths=0.65,
            patch_artist=True,
            showfliers=False,
            medianprops=dict(color="white", lw=1.1),
            whiskerprops=dict(color=st.INK, lw=0.7),
            capprops=dict(color=st.INK, lw=0.7),
            boxprops=dict(lw=0.6),
        )
        for patch, color in zip(bp["boxes"], colors):
            patch.set_facecolor(color)
            patch.set_edgecolor(color)
        ax.set_xticks([0.5, 3.5])
        ax.set_xticklabels(["BRAF", "EGFR"])
        ylab = title if not unit else f"{title} ({unit})"
        ax.set_ylabel(ylab)
        ax.text(-0.18, 1.08, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
        st.restyle_axes(ax)
    # shared legend
    from matplotlib.patches import Patch
    handles = [Patch(facecolor=st.C, edgecolor=st.C, label="C-only (PB rejected)"), Patch(facecolor=st.D, edgecolor=st.D, label="D (PB 22/22)")]
    fig.legend(handles=handles, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.02), frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    # savefig uses bbox tight; temporarily disable title clash
    st.savefig(fig, "FigS3_descriptor_distributions")
    plt.close(fig)


if __name__ == "__main__":
    main()
