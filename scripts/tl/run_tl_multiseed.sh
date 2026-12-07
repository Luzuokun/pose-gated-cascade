#!/usr/bin/env bash
set -euo pipefail
ROOT=/home/luzuokun/aidrug/cascade-phaseA-egfr
TL=$ROOT/tl
ENV_R=/home/luzuokun/miniforge3/envs/reinvent4
ENV_D=/home/luzuokun/miniforge3/envs/diffsbdd
REINVENT=$ENV_R/bin/reinvent
PICK=$ROOT/scripts/pick_best_tl_chkpt.py
export PATH="$ENV_R/bin:$PATH"

for SEED in 7 13 99; do
  for ARM in D C; do
    OUT=$TL/${ARM}_s${SEED}
    mkdir -p "$OUT"
    if [[ -f "$OUT/DONE" ]]; then
      echo "[$(date '+%F %T')] skip $ARM seed $SEED"; continue
    fi
    SMILES=$TL/${ARM}_train.smi
    VAL=$TL/${ARM}_valid.smi
    cat > "$OUT/tl.toml" <<TOML
run_type = "transfer_learning"
device = "cuda:0"
seed = $SEED
tb_logdir = "$OUT/tb_TL"
json_out_config = "$OUT/tl_config.json"

[parameters]
input_model_file = "/home/luzuokun/Downloads/reinvent.prior"
smiles_file = "$SMILES"
validation_smiles_file = "$VAL"
output_model_file = "$OUT/tl_${ARM}.model"

num_epochs = 30
save_every_n_epochs = 1
batch_size = 32
sample_batch_size = 128
num_refs = 0
standardize_smiles = true
randomize_smiles = true
shuffle_each_epoch = true
TOML
    cat > "$OUT/sample.toml" <<TOML
run_type = "sampling"
device = "cuda:0"
json_out_config = "$OUT/sample_config.json"

[parameters]
model_file = "$OUT/tl_${ARM}.model"
output_file = "$OUT/sample_1000.csv"
num_smiles = 1000
unique_molecules = false
randomize_smiles = true
TOML
    echo "[$(date '+%F %T')] TL $ARM seed $SEED" | tee -a "$ROOT/logs/tl_multiseed.log"
    (cd "$OUT" && $REINVENT -s $SEED -l tl.log "$OUT/tl.toml") >> "$ROOT/logs/tl_multiseed.log" 2>&1
    $ENV_R/bin/python "$PICK" "$OUT" "$OUT/sample.toml" "tl_${ARM}.model" | tee -a "$ROOT/logs/tl_multiseed.log"
    (cd "$OUT" && $REINVENT -s $SEED -l sample.log "$OUT/sample.toml") >> "$ROOT/logs/tl_multiseed.log" 2>&1
    $ENV_D/bin/python "$TL/metrics.py" "$OUT/sample_1000.csv" "$TL/${ARM}_all.smi" "${ARM}_s${SEED}" \
      | tee "$OUT/metrics.txt" | tee -a "$ROOT/logs/tl_multiseed.log"
    touch "$OUT/DONE"
  done
done

# Aggregate summary
$ENV_D/bin/python - <<'PY'
from pathlib import Path
import re
root=Path('/home/luzuokun/aidrug/cascade-phaseA-egfr/tl')
rows=[]
# seed42
for arm in ('D','C'):
    m=(root/arm/'metrics.txt').read_text() if (root/arm/'metrics.txt').exists() else ''
    b=(root/arm/'best_chkpt.txt').read_text() if (root/arm/'best_chkpt.txt').exists() else ''
    def grab(pat, text, default='NA'):
        m_=re.search(pat, text); return m_.group(1) if m_ else default
    rows.append(dict(arm=arm, seed=42,
        ep=grab(r'ep=(\d+)', b), nll=grab(r'val_nll=([0-9.]+)', b),
        valid=grab(r'validity=([0-9.]+)', m), qed=grab(r'QED: mean=([0-9.]+)', m),
        sa=grab(r'SA: mean=([0-9.]+)', m), mw=grab(r'MW: mean=([0-9.]+)', m)))
for seed in (7,13,99):
  for arm in ('D','C'):
    out=root/f'{arm}_s{seed}'
    m=(out/'metrics.txt').read_text() if (out/'metrics.txt').exists() else ''
    b=(out/'best_chkpt.txt').read_text() if (out/'best_chkpt.txt').exists() else ''
    def grab(pat, text, default='NA'):
        m_=re.search(pat, text); return m_.group(1) if m_ else default
    rows.append(dict(arm=arm, seed=seed,
        ep=grab(r'ep=(\d+)', b), nll=grab(r'val_nll=([0-9.]+)', b),
        valid=grab(r'validity=([0-9.]+)', m), qed=grab(r'QED: mean=([0-9.]+)', m),
        sa=grab(r'SA: mean=([0-9.]+)', m), mw=grab(r'MW: mean=([0-9.]+)', m)))
lines=['# EGFR 4WKQ multi-seed TL summary','',
'| Arm | Seed | Best ep | Val NLL | Validity | QED | SA | MW |',
'|-----|------|---------|---------|----------|-----|----|----|']
for r in rows:
    lines.append(f"| {r['arm']} | {r['seed']} | {r['ep']} | {r['nll']} | {r['valid']} | {r['qed']} | {r['sa']} | {r['mw']} |")
# aggregates
import statistics as st
for arm in ('D','C'):
    vs=[float(r['valid']) for r in rows if r['arm']==arm and r['valid']!='NA']
    qs=[float(r['qed']) for r in rows if r['arm']==arm and r['qed']!='NA']
    ss=[float(r['sa']) for r in rows if r['arm']==arm and r['sa']!='NA']
    if len(vs)>=2:
        lines += ['', f'## {arm} mean±std (n={len(vs)})',
                  f'- validity {st.mean(vs):.3f}±{st.stdev(vs):.3f}',
                  f'- QED {st.mean(qs):.3f}±{st.stdev(qs):.3f}',
                  f'- SA {st.mean(ss):.3f}±{st.stdev(ss):.3f}']
outp=Path('/home/luzuokun/aidrug/cascade-phaseA-egfr/results/tl_multiseed_summary.md')
outp.write_text('\n'.join(lines)+'\n')
print(outp.read_text())
PY
touch $TL/MULTISEED_DONE
echo "[$(date '+%F %T')] MULTISEED DONE" | tee -a "$ROOT/logs/tl_multiseed.log"
