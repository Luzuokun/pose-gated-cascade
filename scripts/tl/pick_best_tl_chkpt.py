#!/usr/bin/env python
"""Pick lowest Validation Loss epoch from REINVENT4 TB logs; rewrite sample.toml model_file."""
import sys, re
from pathlib import Path
from tensorboard.backend.event_processing.event_accumulator import EventAccumulator

arm_dir, sample_toml, model_stem = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
tb = arm_dir / 'tb_TL'
val_dirs = list(tb.glob('A_Mean NLL loss_Validation Loss'))
best_ep, best_nll = None, 1e18
for vd in val_dirs:
    ea = EventAccumulator(str(vd)); ea.Reload()
    for t in ea.Tags().get('scalars', []):
        for e in ea.Scalars(t):
            if e.value < best_nll:
                best_nll, best_ep = e.value, int(e.step)
if best_ep is None:
    print('WARN: no val NLL found; using final model')
    chk = arm_dir / model_stem
else:
    chk = arm_dir / f'{model_stem}.{best_ep}.chkpt'
    if not chk.exists():
        print('WARN missing', chk)
        chk = arm_dir / model_stem
print(f'best_ep={best_ep} best_val_nll={best_nll:.4f} chk={chk}')
txt = sample_toml.read_text()
txt2 = re.sub(r'model_file\s*=\s*".*"', f'model_file = "{chk}"', txt)
sample_toml.write_text(txt2)
(arm_dir / 'best_chkpt.txt').write_text(f'{chk}\nep={best_ep}\nval_nll={best_nll}\n')
