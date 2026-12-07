#!/usr/bin/env python3
"""Chemical-space and molecular-reasonableness analysis for pose-gated corpora.

Primary contrast: frozen transfer-learning corpora C_all.smi (ungated) vs D_all.smi
(PoseBusters 22/22). On both pockets D is a subset of C; C-only molecules are the
PB-rejected (or RDKit-dropped) complement after cleaning.

Do not treat sampling seeds as training-run replicates. A complementary seed-42
TL-sampled analysis is written separately.

All numbers are computed from frozen SMILES. No values are invented.
"""
from __future__ import annotations

import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import (
    Descriptors,
    FilterCatalog,
    rdFingerprintGenerator,
    rdMolDescriptors,
)
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.decomposition import PCA

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "frozen_source" / "pose_gated_frozen_20261204"
OUT = ROOT / "tables_and_plot_data"
OUT.mkdir(parents=True, exist_ok=True)

# Morgan / ECFP4-like
FP_RADIUS = 2
FP_BITS = 2048
FPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=FP_RADIUS, fpSize=FP_BITS)

# Lipinski (1997/2001) thresholds. logP is Wildman–Crippen MolLogP, not ClogP.
LIPINSKI = dict(mw=500.0, slogp=5.0, hbd=5, hba=10)

# PAINS: RDKit FilterCatalog PAINS A+B+C (Baell & Holloway 2010 filters).
_params = FilterCatalog.FilterCatalogParams()
_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
PAINS_CATALOG = FilterCatalog.FilterCatalog(_params)


def load_smi(path: Path) -> list[str]:
    smis = []
    for line in path.read_text().splitlines():
        s = line.strip().split()[0] if line.strip() else ""
        if s:
            smis.append(s)
    return smis


def load_sample_csv(path: Path) -> list[str]:
    smis = []
    with path.open() as f:
        reader = csv.DictReader(f)
        for row in reader:
            s = (row.get("SMILES") or row.get("Smiles") or "").strip()
            state = row.get("SMILES_state", "1")
            if not s:
                continue
            if state not in ("", "1", "1.0", 1):
                # keep only valid/state=1 when the column exists and is not 1
                try:
                    if int(float(state)) != 1:
                        continue
                except ValueError:
                    pass
            smis.append(s)
    return smis


def parse_mol(smi: str):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None, None
    can = Chem.MolToSmiles(mol, canonical=True)
    return mol, can


def morgan_fp(mol):
    return FPGEN.GetFingerprint(mol)


def murcko_smi(mol) -> str:
    try:
        scaf = MurckoScaffold.GetScaffoldForMol(mol)
        if scaf is None or scaf.GetNumAtoms() == 0:
            return "NO_SCAFFOLD"
        return Chem.MolToSmiles(scaf, canonical=True)
    except Exception:
        return "NO_SCAFFOLD"


def pains_alerts(mol) -> list[str]:
    names = []
    for match in PAINS_CATALOG.GetMatches(mol):
        desc = match.GetDescription() or match.GetFilterMatch() or "PAINS"
        names.append(str(desc))
    # unique, stable order
    seen = []
    for n in names:
        if n not in seen:
            seen.append(n)
    return seen


def descriptors(mol) -> dict:
    mw = Descriptors.MolWt(mol)
    slogp = Descriptors.MolLogP(mol)
    hbd = rdMolDescriptors.CalcNumLipinskiHBD(mol)
    hba = rdMolDescriptors.CalcNumLipinskiHBA(mol)
    rings = rdMolDescriptors.CalcNumRings(mol)
    rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    arings = rdMolDescriptors.CalcNumAromaticRings(mol)
    lip_mw = int(mw <= LIPINSKI["mw"])
    lip_logp = int(slogp <= LIPINSKI["slogp"])
    lip_hbd = int(hbd <= LIPINSKI["hbd"])
    lip_hba = int(hba <= LIPINSKI["hba"])
    n_viol = 4 - (lip_mw + lip_logp + lip_hbd + lip_hba)
    return dict(
        mw=mw,
        slogp=slogp,
        hbd=hbd,
        hba=hba,
        rings=rings,
        rotatable_bonds=rotb,
        tpsa=tpsa,
        aromatic_rings=arings,
        lipinski_mw=lip_mw,
        lipinski_slogp=lip_logp,
        lipinski_hbd=lip_hbd,
        lipinski_hba=lip_hba,
        lipinski_violations=n_viol,
        lipinski_pass=int(n_viol == 0),
    )


def pairwise_stats(fps) -> dict:
    n = len(fps)
    if n < 2:
        return dict(
            n_pairs=0,
            mean_pairwise=math.nan,
            median_pairwise=math.nan,
            q25_pairwise=math.nan,
            q75_pairwise=math.nan,
            mean_nn=math.nan,
            median_nn=math.nan,
            q25_nn=math.nan,
            q75_nn=math.nan,
        )
    # all unique pairs + NN
    nn = np.empty(n, dtype=float)
    # accumulate pairwise in chunks to limit memory of a full matrix if needed
    # 468^2 is tiny; allocate full matrix for clarity
    mat = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        mat[i, :] = np.asarray(sims, dtype=np.float64)
        mat[i, i] = 0.0  # exclude self for NN
        nn[i] = mat[i, :].max() if n > 1 else math.nan
    iu = np.triu_indices(n, k=1)
    pairs = mat[iu]
    # restore diagonal conceptually not needed
    return dict(
        n_pairs=int(pairs.size),
        mean_pairwise=float(pairs.mean()),
        median_pairwise=float(np.median(pairs)),
        q25_pairwise=float(np.quantile(pairs, 0.25)),
        q75_pairwise=float(np.quantile(pairs, 0.75)),
        mean_nn=float(nn.mean()),
        median_nn=float(np.median(nn)),
        q25_nn=float(np.quantile(nn, 0.25)),
        q75_nn=float(np.quantile(nn, 0.75)),
    ), mat, nn


def summarize_numeric(values: list[float]) -> dict:
    arr = np.asarray(values, dtype=float)
    if arr.size == 0:
        return {k: math.nan for k in ("n", "mean", "sd", "median", "q25", "q75", "min", "max")}
    sd = float(arr.std(ddof=1)) if arr.size > 1 else 0.0
    return dict(
        n=int(arr.size),
        mean=float(arr.mean()),
        sd=sd,
        median=float(np.median(arr)),
        q25=float(np.quantile(arr, 0.25)),
        q75=float(np.quantile(arr, 0.75)),
        min=float(arr.min()),
        max=float(arr.max()),
    )


def build_set(name: str, smis: list[str]) -> dict:
    mols, cans, fps, scafs, rows = [], [], [], [], []
    n_input = len(smis)
    n_parse_fail = 0
    seen_can = set()
    for smi in smis:
        mol, can = parse_mol(smi)
        if mol is None:
            n_parse_fail += 1
            continue
        if can in seen_can:
            # keep first occurrence only for uniqueness in this set
            continue
        seen_can.add(can)
        alerts = pains_alerts(mol)
        desc = descriptors(mol)
        scaf = murcko_smi(mol)
        fp = morgan_fp(mol)
        rec = dict(
            set=name,
            input_smiles=smi,
            canonical_smiles=can,
            murcko_scaffold=scaf,
            pains_n=len(alerts),
            pains_any=int(len(alerts) > 0),
            pains_names="|".join(alerts),
            **desc,
        )
        rows.append(rec)
        mols.append(mol)
        cans.append(can)
        fps.append(fp)
        scafs.append(scaf)
    pw, mat, nn = pairwise_stats(fps)
    scaf_counts = Counter(scafs)
    n = len(rows)
    n_scaf = len(scaf_counts)
    n_singleton_scaf = sum(1 for v in scaf_counts.values() if v == 1)
    n_singleton_mols = sum(v for v in scaf_counts.values() if v == 1)
    out = dict(
        name=name,
        n_input=n_input,
        n_parse_fail=n_parse_fail,
        n_unique_parsed=n,
        **{f"sim_{k}": v for k, v in pw.items()},
        n_unique_scaffolds=n_scaf,
        scaffolds_per_mol=(n_scaf / n) if n else math.nan,
        singleton_scaffold_fraction=(n_singleton_scaf / n_scaf) if n_scaf else math.nan,
        singleton_mol_fraction=(n_singleton_mols / n) if n else math.nan,
        pains_any_n=sum(r["pains_any"] for r in rows),
        pains_any_frac=(sum(r["pains_any"] for r in rows) / n) if n else math.nan,
        lipinski_pass_n=sum(r["lipinski_pass"] for r in rows),
        lipinski_pass_frac=(sum(r["lipinski_pass"] for r in rows) / n) if n else math.nan,
        mean_lipinski_violations=(sum(r["lipinski_violations"] for r in rows) / n) if n else math.nan,
        rows=rows,
        fps=fps,
        cans=cans,
        scafs=scafs,
        scaf_counts=scaf_counts,
        nn=nn,
        sim_mat=mat,
    )
    for key in ("mw", "slogp", "hbd", "hba", "rings", "rotatable_bonds", "tpsa", "aromatic_rings"):
        stats = summarize_numeric([r[key] for r in rows])
        for sk, sv in stats.items():
            out[f"{key}_{sk}"] = sv
    return out


def bit_matrix(fps) -> np.ndarray:
    n = len(fps)
    arr = np.zeros((n, FP_BITS), dtype=np.float64)
    for i, fp in enumerate(fps):
        on = list(fp.GetOnBits())
        if on:
            arr[i, on] = 1.0
    return arr


def write_csv(path: Path, rows: list[dict], fieldnames=None):
    if not rows:
        path.write_text("")
        return
    fieldnames = fieldnames or list(rows[0].keys())
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def flatten_set_summary(pocket: str, kind: str, s: dict) -> dict:
    skip = {"rows", "fps", "cans", "scafs", "scaf_counts", "nn", "sim_mat", "name"}
    rec = dict(pocket=pocket, kind=kind, set=s["name"])
    for k, v in s.items():
        if k in skip:
            continue
        rec[k] = v
    return rec


def top_scaffolds(pocket: str, kind: str, s: dict, top_n=15) -> list[dict]:
    rows = []
    n = s["n_unique_parsed"]
    for rank, (scaf, cnt) in enumerate(s["scaf_counts"].most_common(top_n), 1):
        rows.append(
            dict(
                pocket=pocket,
                kind=kind,
                set=s["name"],
                rank=rank,
                murcko_scaffold=scaf,
                count=cnt,
                fraction=(cnt / n) if n else math.nan,
            )
        )
    return rows


def run_pocket(pocket: str, c_path: Path, d_path: Path, sample_c=None, sample_d=None):
    C_smis = load_smi(c_path)
    D_smis = load_smi(d_path)
    set_C = build_set("C_all", C_smis)
    set_D = build_set("D_all", D_smis)
    # C-only: in C but not in D, by canonical SMILES
    d_cans = set(set_D["cans"])
    c_only_smis = [smi for smi, can in zip(C_smis, [])]  # placeholder, rebuild from C rows
    c_only_smis = [r["canonical_smiles"] for r in set_C["rows"] if r["canonical_smiles"] not in d_cans]
    set_Conly = build_set("C_only", c_only_smis)

    # Membership flags on C rows
    for r in set_C["rows"]:
        r["in_D"] = int(r["canonical_smiles"] in d_cans)
        r["pocket"] = pocket
        r["kind"] = "corpus"

    # PCA on the C corpus (union; D is a subset). Unstandardized binary Morgan bits.
    X = bit_matrix(set_C["fps"])
    n_comp = min(10, X.shape[0] - 1, X.shape[1])
    pca = PCA(n_components=n_comp, svd_solver="full")
    Z = pca.fit_transform(X)
    evr = pca.explained_variance_ratio_
    pca_rows = []
    for i, r in enumerate(set_C["rows"]):
        pca_rows.append(
            dict(
                pocket=pocket,
                kind="corpus",
                canonical_smiles=r["canonical_smiles"],
                in_D=r["in_D"],
                murcko_scaffold=r["murcko_scaffold"],
                pc1=float(Z[i, 0]),
                pc2=float(Z[i, 1]) if Z.shape[1] > 1 else math.nan,
                pc3=float(Z[i, 2]) if Z.shape[1] > 2 else math.nan,
            )
        )
    evr_rows = [
        dict(pocket=pocket, kind="corpus", component=i + 1, explained_variance_ratio=float(v))
        for i, v in enumerate(evr)
    ]

    # Cross-set mean Tanimoto: D vs C-only
    def mean_cross(fps_a, fps_b):
        if not fps_a or not fps_b:
            return math.nan
        acc = []
        for fp in fps_a:
            acc.extend(DataStructs.BulkTanimotoSimilarity(fp, fps_b))
        return float(np.mean(acc))

    cross = dict(
        pocket=pocket,
        mean_tanimoto_D_vs_Conly=mean_cross(set_D["fps"], set_Conly["fps"]),
        mean_tanimoto_within_D=set_D["sim_mean_pairwise"],
        mean_tanimoto_within_Conly=set_Conly["sim_mean_pairwise"],
        mean_tanimoto_within_C=set_C["sim_mean_pairwise"],
        mean_nn_D=set_D["sim_mean_nn"],
        mean_nn_Conly=set_Conly["sim_mean_nn"],
        mean_nn_C=set_C["sim_mean_nn"],
        pca_pc1_var=float(evr[0]) if len(evr) else math.nan,
        pca_pc2_var=float(evr[1]) if len(evr) > 1 else math.nan,
        pca_pc1_pc2_cum=float(evr[:2].sum()) if len(evr) >= 2 else math.nan,
    )

    summaries = [
        flatten_set_summary(pocket, "corpus", set_C),
        flatten_set_summary(pocket, "corpus", set_D),
        flatten_set_summary(pocket, "corpus", set_Conly),
    ]
    scaf_rows = (
        top_scaffolds(pocket, "corpus", set_C)
        + top_scaffolds(pocket, "corpus", set_D)
        + top_scaffolds(pocket, "corpus", set_Conly)
    )

    tl_summaries, tl_scafs, tl_mols, tl_pca = [], [], [], []
    if sample_c and sample_d and sample_c.exists() and sample_d.exists():
        # Complementary: seed-42 TL samples. Validity already filtered when SMILES_state==1
        # if present; still parse. Do not mix seeds.
        sC = build_set("TL_C_seed42", load_sample_csv(sample_c))
        sD = build_set("TL_D_seed42", load_sample_csv(sample_d))
        for s in (sC, sD):
            tl_summaries.append(flatten_set_summary(pocket, "tl_sample_seed42", s))
            tl_scafs.extend(top_scaffolds(pocket, "tl_sample_seed42", s))
            for r in s["rows"]:
                r["pocket"] = pocket
                r["kind"] = "tl_sample_seed42"
                r["in_D"] = int(s["name"] == "TL_D_seed42")
            tl_mols.extend(s["rows"])
        # PCA of the concatenated TL samples (separate from corpus PCA)
        fps = sC["fps"] + sD["fps"]
        labels = [("C", i) for i in range(len(sC["fps"]))] + [("D", i) for i in range(len(sD["fps"]))]
        X2 = bit_matrix(fps)
        n_comp2 = min(10, X2.shape[0] - 1, X2.shape[1])
        pca2 = PCA(n_components=n_comp2, svd_solver="full")
        Z2 = pca2.fit_transform(X2)
        evr2 = pca2.explained_variance_ratio_
        for i, (arm, j) in enumerate(labels):
            src = sC if arm == "C" else sD
            r = src["rows"][j]
            tl_pca.append(
                dict(
                    pocket=pocket,
                    kind="tl_sample_seed42",
                    arm=arm,
                    canonical_smiles=r["canonical_smiles"],
                    murcko_scaffold=r["murcko_scaffold"],
                    pc1=float(Z2[i, 0]),
                    pc2=float(Z2[i, 1]) if Z2.shape[1] > 1 else math.nan,
                )
            )
        evr_rows.extend(
            dict(pocket=pocket, kind="tl_sample_seed42", component=i + 1, explained_variance_ratio=float(v))
            for i, v in enumerate(evr2)
        )
        cross[f"tl_seed42_mean_pairwise_C"] = sC["sim_mean_pairwise"]
        cross[f"tl_seed42_mean_pairwise_D"] = sD["sim_mean_pairwise"]
        cross[f"tl_seed42_mean_nn_C"] = sC["sim_mean_nn"]
        cross[f"tl_seed42_mean_nn_D"] = sD["sim_mean_nn"]
        cross[f"tl_seed42_n_unique_C"] = sC["n_unique_parsed"]
        cross[f"tl_seed42_n_unique_D"] = sD["n_unique_parsed"]
        cross[f"tl_seed42_n_scaffolds_C"] = sC["n_unique_scaffolds"]
        cross[f"tl_seed42_n_scaffolds_D"] = sD["n_unique_scaffolds"]
        cross[f"tl_seed42_pca_pc1_pc2_cum"] = float(evr2[:2].sum()) if len(evr2) >= 2 else math.nan

    return dict(
        summaries=summaries,
        scaf_rows=scaf_rows,
        mol_rows=set_C["rows"],  # C union with in_D flag covers D and C-only
        pca_rows=pca_rows,
        evr_rows=evr_rows,
        cross=cross,
        tl_summaries=tl_summaries,
        tl_scafs=tl_scafs,
        tl_mols=tl_mols,
        tl_pca=tl_pca,
        set_C=set_C,
        set_D=set_D,
        set_Conly=set_Conly,
    )


def main():
    jobs = [
        (
            "BRAF",
            FROZEN / "braf/tl/C_all.smi",
            FROZEN / "braf/tl/D_all.smi",
            FROZEN / "braf/tl/sample_C_1000.csv",
            FROZEN / "braf/tl/sample_D_1000.csv",
        ),
        (
            "EGFR",
            FROZEN / "egfr/tl/C_all.smi",
            FROZEN / "egfr/tl/D_all.smi",
            FROZEN / "egfr/tl/sample_C_1000.csv",
            FROZEN / "egfr/tl/sample_D_1000.csv",
        ),
    ]
    all_sum, all_scaf, all_mol, all_pca, all_evr, all_cross = [], [], [], [], [], []
    all_tl_sum, all_tl_scaf, all_tl_mol, all_tl_pca = [], [], [], []
    meta = dict(
        fingerprint="Morgan",
        radius=FP_RADIUS,
        n_bits=FP_BITS,
        generator="rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator",
        tanimoto="RDKit DataStructs.TanimotoSimilarity on Morgan bit vectors",
        scaffold="RDKit MurckoScaffold.GetScaffoldForMol; canonical SMILES; empty graph recorded as NO_SCAFFOLD",
        pca="sklearn.decomposition.PCA(svd_solver='full') on unstandardized binary Morgan bit vectors of the pocket-specific C corpus (D is a subset of C)",
        pains="RDKit FilterCatalog PAINS (A+B+C), Baell & Holloway 2010 filters as implemented in RDKit",
        lipinski="Classic Rule of Five: MW<=500, Wildman-Crippen SlogP<=5, Lipinski HBD<=5, Lipinski HBA<=10 (N and O as acceptors; NH/OH as donors). Wildman-Crippen logP is used in place of Moriguchi/ClogP.",
        rings="rdMolDescriptors.CalcNumRings",
        rotatable_bonds="rdMolDescriptors.CalcNumRotatableBonds (RDKit default)",
        tpsa="rdMolDescriptors.CalcTPSA",
        aromatic_rings="rdMolDescriptors.CalcNumAromaticRings",
        primary_sets="C_all (ungated cleaned corpus), D_all (PB 22/22 subset), C_only (C_all minus D_all)",
        complementary="TL_C_seed42 / TL_D_seed42 are 1000-draw samples from one selected checkpoint per arm (seed 42); not training-run replicates",
    )
    for pocket, c, d, sc, sd in jobs:
        print(f"=== {pocket} ===")
        res = run_pocket(pocket, c, d, sc, sd)
        all_sum.extend(res["summaries"])
        all_scaf.extend(res["scaf_rows"])
        all_mol.extend(res["mol_rows"])
        all_pca.extend(res["pca_rows"])
        all_evr.extend(res["evr_rows"])
        all_cross.append(res["cross"])
        all_tl_sum.extend(res["tl_summaries"])
        all_tl_scaf.extend(res["tl_scafs"])
        all_tl_mol.extend(res["tl_mols"])
        all_tl_pca.extend(res["tl_pca"])
        print(
            pocket,
            "C",
            res["set_C"]["n_unique_parsed"],
            "D",
            res["set_D"]["n_unique_parsed"],
            "C-only",
            res["set_Conly"]["n_unique_parsed"],
            "mean_pw D/C-only/C",
            f"{res['set_D']['sim_mean_pairwise']:.3f}",
            f"{res['set_Conly']['sim_mean_pairwise']:.3f}",
            f"{res['set_C']['sim_mean_pairwise']:.3f}",
            "scaffolds D/C-only/C",
            res["set_D"]["n_unique_scaffolds"],
            res["set_Conly"]["n_unique_scaffolds"],
            res["set_C"]["n_unique_scaffolds"],
            "lipinski_pass D/C-only",
            f"{res['set_D']['lipinski_pass_frac']:.3f}",
            f"{res['set_Conly']['lipinski_pass_frac']:.3f}",
            "pains D/C-only",
            f"{res['set_D']['pains_any_frac']:.3f}",
            f"{res['set_Conly']['pains_any_frac']:.3f}",
        )

    write_csv(OUT / "TableS9_chemspace_summary.csv", all_sum)
    write_csv(OUT / "TableS10_murcko_top_scaffolds.csv", all_scaf)
    write_csv(OUT / "TableS11_reasonableness_and_descriptors.csv", all_sum)
    write_csv(OUT / "chemspace_cross_comparisons.csv", all_cross)
    write_csv(OUT / "pca_explained_variance.csv", all_evr)
    write_csv(OUT / "pca_corpus_coordinates.csv", all_pca)
    write_csv(OUT / "corpus_molecule_descriptors.csv", all_mol)
    write_csv(OUT / "TableS12_tl_sample_seed42_chemspace.csv", all_tl_sum)
    write_csv(OUT / "tl_sample_seed42_top_scaffolds.csv", all_tl_scaf)
    write_csv(OUT / "pca_tl_sample_seed42_coordinates.csv", all_tl_pca)
    # molecule-level TL samples can be large; still write for audit
    write_csv(OUT / "tl_sample_seed42_molecule_descriptors.csv", all_tl_mol)
    (OUT / "chemspace_methods.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("wrote tables to", OUT)


if __name__ == "__main__":
    main()
