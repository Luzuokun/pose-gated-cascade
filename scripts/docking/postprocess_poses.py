#!/usr/bin/env python
"""Convert Vina PDBQT poses + SMILES to chemically valid SDF for PoseBusters.
Rebuilds mol from SMILES and copies docked coords via substruct match.
"""
import sys, csv, subprocess
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')

OUTDIR = Path(sys.argv[1])
OBABEL = str(Path.home()/'miniforge3/envs/apo2mol/bin/obabel')
work = OUTDIR/'work'
scores = list(csv.DictReader(open(OUTDIR/'scores.csv')))
writer = Chem.SDWriter(str(OUTDIR/'docked.sdf'))
ok=fail=0
for row in scores:
    if row.get('ok') != 'ok':
        continue
    i = int(row['idx']); smi = row['smiles']; tag=f'{i:04d}'
    out_pdbqt = work/f'{tag}_out.pdbqt'
    ob_sdf = work/f'{tag}_ob.sdf'
    if not out_pdbqt.exists():
        fail+=1; continue
    if not ob_sdf.exists():
        subprocess.run([OBABEL, str(out_pdbqt), '-f','1','-l','1','-O',str(ob_sdf)],
                       capture_output=True, timeout=30)
    try:
        docked = Chem.SDMolSupplier(str(ob_sdf), sanitize=False, removeHs=False)[0]
        if docked is None:
            fail+=1; continue
        ref = Chem.MolFromSmiles(smi)
        d2 = Chem.RemoveHs(docked, sanitize=False)
        pose = AllChem.AssignBondOrdersFromTemplate(ref, d2)
        # rebuild from SMILES with correct chemistry
        pB = Chem.Mol(pose)
        try: Chem.SanitizeMol(pB)
        except Exception: pass
        match = pB.GetSubstructMatch(ref)
        if len(match) != ref.GetNumAtoms():
            # try without sanitize
            match = pose.GetSubstructMatch(ref)
        if len(match) != ref.GetNumAtoms():
            fail+=1; continue
        pc = pB.GetConformer() if pB.GetNumConformers() else pose.GetConformer()
        conf = Chem.Conformer(ref.GetNumAtoms())
        for ri, pj in enumerate(match):
            conf.SetAtomPosition(ri, pc.GetAtomPosition(pj))
        out = Chem.Mol(ref)
        out.RemoveAllConformers(); out.AddConformer(conf, assignId=True)
        Chem.SanitizeMol(out)
        out.SetProp('_Name', tag); out.SetProp('SMILES', smi)
        if row.get('vina_kcal'):
            try: out.SetDoubleProp('vina_kcal', float(row['vina_kcal']))
            except: pass
        writer.write(out); ok+=1
    except Exception as e:
        fail+=1
writer.close()
print(f'postprocess ok={ok} fail={fail} -> {OUTDIR/"docked.sdf"}')
