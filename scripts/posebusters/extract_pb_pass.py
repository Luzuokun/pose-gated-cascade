#!/usr/bin/env python
"""Extract PoseBusters full-pass SDF (22/22 checks, same as BRAF cascade)."""
import csv, sys
from pathlib import Path
from collections import Counter
from rdkit import Chem

sdf, csv_path, out_sdf, summary = map(Path, sys.argv[1:5])
rows = list(csv.DictReader(open(csv_path)))
# BRAF: 22 checks — all boolean cols except identifiers
EXCLUDE = {'file', 'molecule', 'position', 'name', 'mol_pred', 'mol_true', 'mol_cond'}
check_cols = [k for k in rows[0].keys() if k not in EXCLUDE]
pass_idx = []
for i, r in enumerate(rows):
    if all(str(r.get(k, '')).strip().lower() == 'true' for k in check_cols):
        pass_idx.append(i)
supp = list(Chem.SDMolSupplier(str(sdf), sanitize=False, removeHs=False))
w = Chem.SDWriter(str(out_sdf))
kept = 0
for i in pass_idx:
    if i < len(supp) and supp[i] is not None:
        w.write(supp[i]); kept += 1
w.close()
fail = Counter()
ps = set(pass_idx)
for i, r in enumerate(rows):
    if i in ps:
        continue
    for k in check_cols:
        if str(r.get(k, '')).strip().lower() == 'false':
            fail[k] += 1
summary.write_text(
    f'N={len(rows)} checks={len(check_cols)} PB_full_pass={len(pass_idx)} '
    f'rate={len(pass_idx)/max(1,len(rows)):.4f} kept_sdf={kept}\n'
)
fail_path = summary.with_name(summary.stem.replace('summary', 'failures') + '.txt')
if 'summary' in summary.name:
    fail_path = summary.parent / 'n500_failures.txt'
fail_path.write_text('\n'.join(f'{k}\t{v}' for k, v in fail.most_common()) + '\n')
print(summary.read_text().strip())
print('top_failures', fail.most_common(8))
