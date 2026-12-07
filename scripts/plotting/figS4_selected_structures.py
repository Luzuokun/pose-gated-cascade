#!/usr/bin/env python3
"""Figure S4: 2D structures of the pre-specified representative molecules."""
from __future__ import annotations

import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D
import matplotlib.pyplot as plt
from matplotlib.image import imread
import io
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style as st

MOL = [
    ("BRAF B1  top decile  −10.64", "O=C1COCCN1c1ccc(N2CCN(C3CCC(C(O)c4ccccn4)CC3)C2=O)nc1"),
    ("BRAF B2  upper mid  −9.53", "O=C(NC1N=C(c2ccccc2)c2ccccc2NC1=O)c1c(F)cccc1F"),
    ("BRAF B3  mid  −8.98", "CC(=O)NN(C(=O)c1cccnc1)N(C)C(=O)c1cc(C)cc(C)c1"),
    ("BRAF B4  mid-favorable  −8.58", "Cc1ccc(C(=O)N2CCCC(CCO)C2)cc1C"),
    ("EGFR E1  top decile  −8.09", "O=S(=O)(O)c1c(S(=O)(=O)c2cccc(F)c2)cnc2cc3ccccc3cc12"),
    ("EGFR E2  upper mid  −7.98", "COC1C(=O)CC(C(O)C(=O)NCc2c(Cc3ccccc3)cc(C)c(C)c2C(=O)O)C1OC"),
    ("EGFR E3  mid  −7.47", "O=C(NC1c2ccccc2CC1O)c1cccnc1"),
    ("EGFR E4  mid-favorable  −7.62", "Cc1nc2ccccc2nc1-c1coc(=N)[nH]1"),
]
LETTERS = "ABCDEFGH"


def mol_to_png(smi, size=400):
    mol = Chem.MolFromSmiles(smi)
    d = rdMolDraw2D.MolDraw2DCairo(size, size)
    opt = d.drawOptions()
    opt.clearBackground = True
    opt.bondLineWidth = 1.6
    d.DrawMolecule(mol)
    d.FinishDrawing()
    return Image.open(io.BytesIO(d.GetDrawingText()))


def main():
    st.apply_style()
    fig, axes = plt.subplots(2, 4, figsize=(8.2, 4.6), dpi=300)
    fig.subplots_adjust(wspace=0.08, hspace=0.28, left=0.02, right=0.98, top=0.92, bottom=0.04)
    for ax, (title, smi), letter in zip(axes.ravel(), MOL, LETTERS):
        img = mol_to_png(smi, 500)
        ax.imshow(img)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_linewidth(0.4); sp.set_color(st.PANEL_EDGE)
        ax.set_title(title, fontsize=7, pad=3)
        ax.text(0.03, 0.97, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")
    st.FIGDIR = st.ROOT / "si_figures"
    fig.savefig(st.FIGDIR / "FigS4_selected_2d_structures.png", dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(st.FIGDIR / "FigS4_selected_2d_structures.pdf", facecolor="white", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(st.FIGDIR / "FigS4_selected_2d_structures.svg", facecolor="white", bbox_inches="tight", pad_inches=0.06)
    print("wrote FigS4")
    plt.close(fig)


if __name__ == "__main__":
    main()
