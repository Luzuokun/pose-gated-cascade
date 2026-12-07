#!/usr/bin/env python3
"""REINVENT4 ExternalProcess oracle: batch AutoDock Vina docking for 3OG7.

Reads SMILES from stdin (one per line). Writes JSON:
  {"version": 1, "payload": {"vina_score": [float, ...]}}
More negative = better. Failures return 0.0 (neutral/bad after reverse_sigmoid).
"""
from __future__ import annotations
import json, os, sys, subprocess, tempfile
from pathlib import Path

# Force unbuffered-ish prints
sys.stdout.reconfigure(line_buffering=True) if hasattr(sys.stdout, 'reconfigure') else None

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')

HOME = Path.home()
RECEPTOR = '/home/luzuokun/aidrug/cascade-phaseA-egfr/dock/receptor.pdbqt'
VINA = HOME / 'miniforge3/envs/apo2mol/bin/vina'
MK = HOME / 'miniforge3/envs/apo2mol/bin/mk_prepare_ligand.py'
OBABEL = HOME / 'miniforge3/envs/apo2mol/bin/obabel'
CENTER = (1.457, 194.208, 20.413)
SIZE = (22.0, 22.0, 22.7)
EXHAUST = int(os.environ.get('VINA_EXHAUST', '2'))
CPU = int(os.environ.get('VINA_CPU', '4'))
TIMEOUT = int(os.environ.get('VINA_TIMEOUT', '90'))

def parse_vina_score(stdout: str):
    for line in stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == '1':
            try:
                return float(parts[1])
            except ValueError:
                pass
    return None

def dock_one(smi: str, work: Path) -> float:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return 0.0
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, AllChem.ETKDGv3()) != 0:
        if AllChem.EmbedMolecule(m, useRandomCoords=True) != 0:
            return 0.0
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=100)
    except Exception:
        pass
    lig_sdf = work / 'lig.sdf'
    lig_pdbqt = work / 'lig.pdbqt'
    out_pdbqt = work / 'out.pdbqt'
    w = Chem.SDWriter(str(lig_sdf)); w.write(m); w.close()
    r = subprocess.run([str(MK), '-i', str(lig_sdf), '-o', str(lig_pdbqt)],
                       capture_output=True, text=True, timeout=60)
    if r.returncode != 0 or not lig_pdbqt.exists():
        return 0.0
    cmd = [str(VINA), '--receptor', str(RECEPTOR), '--ligand', str(lig_pdbqt),
           '--out', str(out_pdbqt),
           '--center_x', str(CENTER[0]), '--center_y', str(CENTER[1]), '--center_z', str(CENTER[2]),
           '--size_x', str(SIZE[0]), '--size_y', str(SIZE[1]), '--size_z', str(SIZE[2]),
           '--exhaustiveness', str(EXHAUST), '--num_modes', '1', '--cpu', str(CPU)]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return 0.0
    aff = parse_vina_score(r.stdout)
    return float(aff) if aff is not None else 0.0

def main():
    smiles = [ln.strip() for ln in sys.stdin if ln.strip()]
    scores = []
    with tempfile.TemporaryDirectory(prefix='vina_oracle_') as td:
        base = Path(td)
        for i, smi in enumerate(smiles):
            wdir = base / f'{i:04d}'; wdir.mkdir()
            try:
                scores.append(dock_one(smi, wdir))
            except Exception:
                scores.append(0.0)
    print(json.dumps({"version": 1, "payload": {"vina_score": scores}}))

if __name__ == '__main__':
    main()
