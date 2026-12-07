#!/usr/bin/env python
"""Dock SMILES with Vina; write chemically valid SDF poses for PoseBusters.

obabel PDBQT->SDF + RDKit AssignBondOrdersFromTemplate (template = input SMILES).
"""
import os, sys, csv, subprocess
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')

CSV, OUTDIR, N, RECEPTOR = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
CENTER = (1.87, -2.64, -19.92)
SIZE = (22.0, 22.0, 22.0)
EXHAUST = 4
VINA = os.path.expanduser('~/miniforge3/envs/apo2mol/bin/vina')
MK = os.path.expanduser('~/miniforge3/envs/apo2mol/bin/mk_prepare_ligand.py')
OBABEL = os.path.expanduser('~/miniforge3/envs/apo2mol/bin/obabel')
OUTDIR.mkdir(parents=True, exist_ok=True)
work = OUTDIR / 'work'; work.mkdir(exist_ok=True)

def parse_vina_score(stdout):
    for line in stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == '1':
            try: return float(parts[1])
            except: pass
    return None

smis = []
with open(CSV) as f:
    for row in csv.DictReader(f):
        s = (row.get('SMILES') or row.get('Smiles') or list(row.values())[0] or '').strip()
        if not s: continue
        m = Chem.MolFromSmiles(s)
        if m is None: continue
        smis.append(Chem.MolToSmiles(m))
        if len(smis) >= N: break

print(f"docking {len(smis)} molecules -> {OUTDIR} exhaust={EXHAUST}", flush=True)
writer = Chem.SDWriter(str(OUTDIR / 'docked.sdf'))
scores_f = open(OUTDIR / 'scores.csv', 'w'); scores_f.write('idx,smiles,vina_kcal,ok\n')
ok = fail = 0
for i, smi in enumerate(smis):
    tag = f'{i:04d}'
    lig_sdf = work / f'{tag}.sdf'
    lig_pdbqt = work / f'{tag}.pdbqt'
    out_pdbqt = work / f'{tag}_out.pdbqt'
    ob_sdf = work / f'{tag}_ob.sdf'
    try:
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        if AllChem.EmbedMolecule(m, AllChem.ETKDGv3()) != 0:
            AllChem.EmbedMolecule(m, useRandomCoords=True)
        try: AllChem.MMFFOptimizeMolecule(m, maxIters=200)
        except Exception: pass
        w = Chem.SDWriter(str(lig_sdf)); w.write(m); w.close()
        r = subprocess.run([MK, '-i', str(lig_sdf), '-o', str(lig_pdbqt)],
                           capture_output=True, text=True, timeout=60)
        if r.returncode != 0 or not lig_pdbqt.exists():
            fail += 1; scores_f.write(f'{i},{smi},,mk_fail\n'); continue
        cmd = [VINA, '--receptor', str(RECEPTOR), '--ligand', str(lig_pdbqt),
               '--out', str(out_pdbqt),
               '--center_x', str(CENTER[0]), '--center_y', str(CENTER[1]), '--center_z', str(CENTER[2]),
               '--size_x', str(SIZE[0]), '--size_y', str(SIZE[1]), '--size_z', str(SIZE[2]),
               '--exhaustiveness', str(EXHAUST), '--num_modes', '1', '--cpu', '4']
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        aff = parse_vina_score(r.stdout)
        if not out_pdbqt.exists():
            fail += 1; scores_f.write(f'{i},{smi},{aff},vina_fail\n'); continue
        # take first pose only: vina writes MODEL 1; obabel may emit multiple - use -f1 -l1
        subprocess.run([OBABEL, str(out_pdbqt), '-f', '1', '-l', '1', '-O', str(ob_sdf)],
                       capture_output=True, text=True, timeout=30, check=False)
        if not ob_sdf.exists():
            fail += 1; scores_f.write(f'{i},{smi},{aff},obabel_fail\n'); continue
        docked = Chem.SDMolSupplier(str(ob_sdf), sanitize=False, removeHs=False)[0]
        if docked is None:
            fail += 1; scores_f.write(f'{i},{smi},{aff},sdf_none\n'); continue
        ref = Chem.MolFromSmiles(smi)
        d2 = Chem.RemoveHs(docked, sanitize=False)
        try:
            pose = AllChem.AssignBondOrdersFromTemplate(ref, d2)
        except Exception:
            fail += 1; scores_f.write(f'{i},{smi},{aff},assign_fail\n'); continue
        pB = Chem.Mol(pose)
        try: Chem.SanitizeMol(pB)
        except Exception: pass
        match = pB.GetSubstructMatch(ref)
        if len(match) != ref.GetNumAtoms():
            match = pose.GetSubstructMatch(ref)
        if len(match) != ref.GetNumAtoms():
            fail += 1; scores_f.write(f'{i},{smi},{aff},match_fail\n'); continue
        pc = pB.GetConformer() if pB.GetNumConformers() else pose.GetConformer()
        conf = Chem.Conformer(ref.GetNumAtoms())
        for ri, pj in enumerate(match):
            conf.SetAtomPosition(ri, pc.GetAtomPosition(pj))
        out = Chem.Mol(ref)
        out.RemoveAllConformers(); out.AddConformer(conf, assignId=True)
        Chem.SanitizeMol(out)
        out.SetProp('_Name', tag); out.SetProp('SMILES', smi)
        if aff is not None: out.SetDoubleProp('vina_kcal', float(aff))
        writer.write(out); ok += 1
        scores_f.write(f'{i},{smi},{aff},ok\n')
    except Exception as e:
        fail += 1; scores_f.write(f'{i},{smi},,err:{type(e).__name__}\n')
    if (i + 1) % 10 == 0:
        print(f'  progress {i+1}/{len(smis)} ok={ok} fail={fail}', flush=True)
writer.close(); scores_f.close()
print(f'DONE ok={ok} fail={fail} sdf={OUTDIR/"docked.sdf"}', flush=True)
