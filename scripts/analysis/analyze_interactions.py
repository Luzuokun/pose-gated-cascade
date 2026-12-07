#!/usr/bin/env python3
"""Geometric interaction annotation for selected docked poses.

Definitions (applied uniformly; no manual annotation):
- Protein: chain A of the pocket protein_only.pdb (prepared receptor, ligand removed).
- Hydrogen bond: a donor heavy atom D (N, O, or S) and an acceptor heavy atom A
  (N or O, not a positively charged ligand ammonium) with D···A distance <= 3.5 Å.
  If a donor hydrogen H is present, the D–H···A angle must be >= 120°. If the
  protein file has no hydrogens, protein donors are inferred by residue/atom type
  (backbone N; SER/THR/TYR OG/OH; CYS SG; LYS NZ; ARG NE/NH1/NH2; HIS ND1/NE2;
  ASN/GLN ND2/NE2; TRP NE1) and only the distance cutoff is applied.
- Hydrophobic contact: a ligand carbon to a side-chain carbon of ALA, VAL, LEU,
  ILE, MET, PHE, TRP, PRO, or TYR with distance in [3.5, 4.5] Å. One record per
  residue (minimum distance).
- π–π: aromatic-ring centroids (RDKit SSSR aromatic rings on the ligand; protein
  PHE, TYR, TRP, HIS rings from PDB connectivity) with centroid distance in
  [3.5, 5.5] Å. The angle between ring normals is classified as parallel
  (<= 30°) or T-shaped (60–90°). Other angles in range are labelled 'intermediate'.
- Pocket occupancy vs co-crystal ligand: minimum heavy-atom distance; a pose
  'occupies the co-crystal volume' if that minimum is <= 5.0 Å.

These are docking-pose contacts, not experimentally validated interactions.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import SDMolSupplier, GetSSSR

ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "frozen_source" / "pose_gated_frozen_20261204"
OUT = ROOT / "tables_and_plot_data"

HB_DIST = 3.5
HB_ANGLE = 120.0
HPHOB_LO, HPHOB_HI = 3.5, 4.5
PIPI_LO, PIPI_HI = 3.5, 5.5
OCC_CUT = 5.0
HPHOB_RES = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR"}
# protein donor atom names when no H are present
INFERRED_DONORS = {
    "N",  # backbone
    "OG", "OG1", "OH", "SG", "NZ", "NE", "NH1", "NH2", "ND1", "NE2", "ND2", "NE1",
}


def parse_pdb_atoms(path, chain="A"):
    atoms = []
    with open(path) as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            ch = line[21]
            if ch.strip() and ch != chain:
                continue
            name = line[12:16].strip()
            resn = line[17:20].strip()
            resi = int(line[22:26])
            elem = line[76:78].strip() if len(line) >= 78 else name[0]
            if not elem:
                elem = name[0]
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            atoms.append(dict(name=name, resn=resn, resi=resi, chain=ch or "A", elem=elem.upper()[:1], xyz=np.array([x, y, z])))
    return atoms


def load_xtal_xyz(pdb_path=None, sdf_path=None):
    mol = None
    if pdb_path and Path(pdb_path).exists():
        mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=True, sanitize=False)
    if mol is None and sdf_path:
        suppl = SDMolSupplier(str(sdf_path), removeHs=True)
        mol = next((m for m in suppl if m is not None), None)
    if mol is None or mol.GetNumConformers() == 0:
        raise RuntimeError(f"cannot load co-crystal ligand from {pdb_path} / {sdf_path}")
    return heavy_xyz(mol), mol


def heavy_xyz(mol):
    conf = mol.GetConformer()
    pts = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() > 1:
            p = conf.GetAtomPosition(a.GetIdx())
            pts.append([p.x, p.y, p.z])
    return np.asarray(pts, dtype=float)


def ligand_atoms(mol):
    conf = mol.GetConformer()
    out = []
    for a in mol.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        out.append(dict(idx=a.GetIdx(), elem=a.GetSymbol(), xyz=np.array([p.x, p.y, p.z]), atom=a))
    return out


def ligand_acceptors(mol, latoms):
    acc = []
    for rec in latoms:
        a = rec["atom"]
        if a.GetAtomicNum() not in (7, 8):
            continue
        # skip clearly cationic N with 4 neighbors
        if a.GetAtomicNum() == 7 and a.GetTotalDegree() >= 4 and a.GetTotalNumHs() == 0:
            continue
        acc.append(rec)
    return acc


def ligand_donors(mol, latoms):
    dons = []
    conf = mol.GetConformer()
    for rec in latoms:
        a = rec["atom"]
        if a.GetAtomicNum() not in (7, 8, 16):
            continue
        hs = []
        for n in a.GetNeighbors():
            if n.GetAtomicNum() == 1:
                p = conf.GetAtomPosition(n.GetIdx())
                hs.append(np.array([p.x, p.y, p.z]))
        # implicit Hs: no coordinates; distance-only later
        if a.GetTotalNumHs() > 0 or hs:
            rec = dict(rec)
            rec["h_xyz"] = hs
            dons.append(rec)
    return dons


def angle_deg(p1, p2, p3):
    v1, v3 = p1 - p2, p3 - p2
    n1, n3 = np.linalg.norm(v1), np.linalg.norm(v3)
    if n1 < 1e-8 or n3 < 1e-8:
        return float("nan")
    c = np.clip(np.dot(v1, v3) / (n1 * n3), -1, 1)
    return float(np.degrees(np.arccos(c)))


def aromatic_rings_ligand(mol):
    rings = []
    conf = mol.GetConformer()
    ri = mol.GetRingInfo()
    for ring in ri.AtomRings():
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if all(a.GetIsAromatic() for a in atoms) and len(ring) >= 5:
            pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in ring])
            rings.append(pts)
    return rings


def aromatic_rings_protein(atoms):
    # group by residue; collect CG/CD/CE/CZ/ND/NE/CH2 etc. roughly by known rings
    by_res = defaultdict(list)
    for a in atoms:
        if a["resn"] in {"PHE", "TYR", "TRP", "HIS"}:
            by_res[(a["resn"], a["resi"])].append(a)
    rings = []
    ring_atoms = {
        "PHE": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
        "TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
        "HIS": {"CG", "ND1", "CD2", "CE1", "NE2"},
        "TRP": [  # two rings
            {"CG", "CD1", "NE1", "CE2", "CD2"},
            {"CD2", "CE2", "CE3", "CZ3", "CH2", "CZ2"},
        ],
    }
    for (resn, resi), al in by_res.items():
        names = {a["name"]: a for a in al}
        specs = ring_atoms.get(resn)
        if specs is None:
            continue
        if resn != "TRP":
            specs = [specs]
        for spec in specs:
            pts = [names[n]["xyz"] for n in spec if n in names]
            if len(pts) >= 5:
                rings.append((resn, resi, np.vstack(pts)))
    return rings


def ring_normal(pts):
    c = pts.mean(axis=0)
    # SVD
    _, _, vh = np.linalg.svd(pts - c, full_matrices=False)
    n = vh[-1]
    n = n / (np.linalg.norm(n) + 1e-12)
    return c, n


def analyze_pose(mol, prot_atoms, xtal_xyz):
    # add Hs if missing, preserving heavy coords
    molH = Chem.Mol(mol)
    try:
        molH = Chem.AddHs(molH, addCoords=True)
    except Exception:
        molH = Chem.Mol(mol)
    latoms = ligand_atoms(molH)
    lig_heavy = [a for a in latoms if a["elem"] != "H"]
    lig_xyz = np.vstack([a["xyz"] for a in lig_heavy])
    dmat = np.linalg.norm(lig_xyz[:, None, :] - xtal_xyz[None, :, :], axis=2)
    min_xtal = float(dmat.min())
    n_occ = int((dmat.min(axis=1) <= OCC_CUT).sum())

    # protein acceptors / donors
    # Protein acceptors: oxygen (backbone carbonyl, side-chain O) and histidine side-chain N.
    # Backbone amide N is treated as a donor, not an acceptor.
    prot_acc = [
        a for a in prot_atoms
        if a["elem"] == "O" or (a["resn"] == "HIS" and a["name"] in {"ND1", "NE2"})
    ]
    prot_don = [a for a in prot_atoms if a["name"] in INFERRED_DONORS or a["name"] == "N"]

    hb = []
    lacc = ligand_acceptors(molH, latoms)
    ldon = ligand_donors(molH, latoms)

    def rec_hb(d_atom, a_atom, role, dist, angle):
        # d_atom/a_atom may be protein dict or ligand rec
        def label(atom, is_prot):
            if is_prot:
                return f"{atom['resn']}{atom['resi']} {atom['name']}"
            return f"LIG {atom['elem']}{atom['idx']}"
        if role == "prot_donor_lig_acc":
            prot, lig = d_atom, a_atom
            typ = "protein donor – ligand acceptor"
        else:
            prot, lig = a_atom, d_atom
            typ = "ligand donor – protein acceptor"
        hb.append(
            dict(
                type=typ,
                protein=f"{prot['resn']}{prot['resi']} {prot['name']}",
                residue=f"{prot['resn']}{prot['resi']}",
                ligand_atom=f"{lig['elem']}{lig['idx']}",
                distance_A=round(dist, 2),
                angle_DHA_deg=("" if angle is None or (isinstance(angle, float) and math.isnan(angle)) else round(angle, 1)),
            )
        )

    # protein donor – ligand acceptor
    for pd_ in prot_don:
        for la in lacc:
            dist = float(np.linalg.norm(pd_["xyz"] - la["xyz"]))
            if dist <= HB_DIST:
                rec_hb(pd_, la, "prot_donor_lig_acc", dist, None)
    # ligand donor – protein acceptor
    for ld in ldon:
        for pa in prot_acc:
            dist = float(np.linalg.norm(ld["xyz"] - pa["xyz"]))
            if dist > HB_DIST:
                continue
            ang = None
            if ld.get("h_xyz"):
                angs = [angle_deg(ld["xyz"], h, pa["xyz"]) for h in ld["h_xyz"]]
                ang = max(angs)
                if ang < HB_ANGLE:
                    continue
            rec_hb(ld, pa, "lig_donor_prot_acc", dist, ang)

    # unique H-bonds by residue+ligand atom+type keeping shortest
    uniq = {}
    for h in hb:
        key = (h["type"], h["protein"], h["ligand_atom"])
        if key not in uniq or h["distance_A"] < uniq[key]["distance_A"]:
            uniq[key] = h
    hb = list(uniq.values())

    # hydrophobic
    hphob_raw = []
    prot_c = [a for a in prot_atoms if a["elem"] == "C" and a["resn"] in HPHOB_RES and a["name"] not in {"C", "CA"}]
    lig_c = [a for a in lig_heavy if a["elem"] == "C"]
    best = {}
    for pc in prot_c:
        for lc in lig_c:
            dist = float(np.linalg.norm(pc["xyz"] - lc["xyz"]))
            if HPHOB_LO <= dist <= HPHOB_HI:
                key = (pc["resn"], pc["resi"])
                if key not in best or dist < best[key][0]:
                    best[key] = (dist, pc, lc)
    hphob = [
        dict(
            type="hydrophobic",
            protein=f"{pc['resn']}{pc['resi']}",
            residue=f"{pc['resn']}{pc['resi']}",
            ligand_atom=f"C{lc['idx']}",
            distance_A=round(dist, 2),
        )
        for dist, pc, lc in best.values()
    ]

    # pi-pi
    pipi = []
    lrings = aromatic_rings_ligand(molH)
    prings = aromatic_rings_protein(prot_atoms)
    for lpts in lrings:
        lc, ln = ring_normal(lpts)
        for resn, resi, ppts in prings:
            pc, pn = ring_normal(ppts)
            dist = float(np.linalg.norm(lc - pc))
            if not (PIPI_LO <= dist <= PIPI_HI):
                continue
            ang = float(np.degrees(np.arccos(np.clip(abs(np.dot(ln, pn)), 0, 1))))
            # ang is 0 if parallel, 90 if T
            if ang <= 30:
                cls = "parallel"
            elif ang >= 60:
                cls = "T-shaped"
            else:
                cls = "intermediate"
            pipi.append(
                dict(
                    type="pi-pi",
                    protein=f"{resn}{resi}",
                    residue=f"{resn}{resi}",
                    ligand_atom="aromatic_centroid",
                    distance_A=round(dist, 2),
                    angle_normals_deg=round(ang, 1),
                    geometry=cls,
                )
            )

    return dict(
        min_xtal_A=round(min_xtal, 2),
        n_heavy=len(lig_heavy),
        n_heavy_within_5A=n_occ,
        occupancy_pass=int(min_xtal <= OCC_CUT),
        hbond=hb,
        hydrophobic=hphob,
        pipi=pipi,
    )


def main():
    # BRAF selected poses
    pose_sdf = ROOT / "frozen_source" / "selected_poses" / "braf_selected_poses.sdf"
    prot = parse_pdb_atoms(FROZEN / "braf/data/protein_only.pdb", chain="A")
    xtal_xyz, _ = load_xtal_xyz(FROZEN / "braf/data/ligand_032_biopython.pdb", FROZEN / "braf/data/vemurafenib_Apo2Mol_1C.sdf")
    sel = list(csv.DictReader(open(OUT / "representative_molecules_selected.csv")))
    braf_sel = [r for r in sel if str(r.get("source_id", "")).startswith("enrich200_rl_D")]
    suppl = [m for m in SDMolSupplier(str(pose_sdf), removeHs=False) if m is not None]
    # map by slot
    by_slot = {}
    for m in suppl:
        by_slot[m.GetProp("slot")] = m

    rows = []
    summaries = []
    for r in braf_sel:
        m = by_slot.get(r["slot"])
        if m is None:
            print("missing pose", r["slot"])
            continue
        ann = analyze_pose(m, prot, xtal_xyz)
        summaries.append(
            dict(
                target="BRAF",
                slot=r["slot"],
                source_id=r["source_id"],
                smiles=r["canonical_smiles"],
                vina=r["vina"],
                min_xtal_A=ann["min_xtal_A"],
                occupancy_pass=ann["occupancy_pass"],
                n_hbonds=len(ann["hbond"]),
                n_hydrophobic_residues=len(ann["hydrophobic"]),
                n_pipi=len(ann["pipi"]),
                hbond_residues="; ".join(sorted({h["residue"] for h in ann["hbond"]})),
                hydrophobic_residues="; ".join(sorted({h["protein"] for h in ann["hydrophobic"]})),
                pipi_residues="; ".join(sorted({f"{p['protein']} ({p['geometry']})" for p in ann["pipi"]})),
            )
        )
        for kind, items in (("hbond", ann["hbond"]), ("hydrophobic", ann["hydrophobic"]), ("pi-pi", ann["pipi"])):
            for it in items:
                rows.append(dict(target="BRAF", slot=r["slot"], smiles=r["canonical_smiles"], vina=r["vina"], **it))
        print(r["slot"], "HB", len(ann["hbond"]), "hphob", len(ann["hydrophobic"]), "pipi", len(ann["pipi"]), "xtal", ann["min_xtal_A"])

    if summaries:
        def w(path, data):
            fields=[]
            for row in data:
                for k in row:
                    if k not in fields:
                        fields.append(k)
            with open(path, "w", newline="") as f:
                wr = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
                wr.writeheader(); wr.writerows(data)
        w(OUT / "TableS13_binding_interactions_summary.csv", summaries)
        if rows:
            w(OUT / "TableS14_binding_interactions_detail.csv", rows)
    print("wrote interaction tables")


if __name__ == "__main__":
    main()
