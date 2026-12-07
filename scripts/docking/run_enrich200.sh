#!/usr/bin/env bash
set -euo pipefail
# Larger dock enrichment n=200 — seed42 TL vs RL.
# TL already has dock/pilot200_{D,C}; we symlink/copy summaries and dock RL arms.
export PATH="$HOME/miniforge3/envs/apo2mol/bin:$PATH"
PY="$HOME/miniforge3/envs/apo2mol/bin/python"
DOCK="$HOME/aidrug/cascade-phaseA/dock"
SCRIPT="$DOCK/dock_smiles_pilot.py"
REC="$DOCK/receptor.pdbqt"
POST="$DOCK/postprocess_poses.py"
RL="$HOME/aidrug/cascade-phaseA/rl"
N=200
LOG="$RL/enrich200.log"
echo "=== enrich200 start $(date) ===" | tee -a "$LOG"

summarize() {
  local out="$1"
  "$HOME/miniforge3/envs/diffsbdd/bin/python" - "$out/scores.csv" "$out/vina_summary.txt" <<'PY'
import csv,sys,statistics
vals=[float(r['vina_kcal']) for r in csv.DictReader(open(sys.argv[1])) if r.get('ok')=='ok' and r.get('vina_kcal')]
if not vals:
  open(sys.argv[2],'w').write('n=0\n'); print('n=0'); raise SystemExit
txt=(f'n={len(vals)} mean={statistics.mean(vals):.3f} median={statistics.median(vals):.3f} '
     f'min={min(vals):.3f} pct_lt_neg8={sum(v<-8 for v in vals)/len(vals):.3f} '
     f'pct_lt_neg9={sum(v<-9 for v in vals)/len(vals):.3f}\n')
open(sys.argv[2],'w').write(txt); print(txt)
PY
}

# 1) Reuse TL pilot200 as enrich200_tl_*
for arm in D C; do
  src="$DOCK/pilot200_${arm}"
  dst="$RL/enrich200_tl_${arm}"
  mkdir -p "$dst"
  if [[ -f "$dst/DONE" ]]; then
    echo "[skip] $dst" | tee -a "$LOG"
    continue
  fi
  if [[ -f "$src/DONE" && -f "$src/scores.csv" ]]; then
    echo "[reuse] TL pilot200_$arm -> enrich200_tl_$arm" | tee -a "$LOG"
    ln -sfn "$src/scores.csv" "$dst/scores.csv"
    ln -sfn "$src/docked.sdf" "$dst/docked.sdf" 2>/dev/null || true
    summarize "$dst"
    # also copy pb summary pointer
    [[ -f "$src/pb_summary.txt" ]] && ln -sfn "$src/pb_summary.txt" "$dst/pb_summary.txt"
    touch "$dst/DONE"
  else
    echo "[dock] TL arm=$arm n=$N (pilot missing)" | tee -a "$LOG"
    csv="$HOME/aidrug/cascade-phaseA/tl/${arm}/sample_"
    if [[ "$arm" == "D" ]]; then csv="$HOME/aidrug/cascade-phaseA/tl/D/sample_D_1000.csv"
    else csv="$HOME/aidrug/cascade-phaseA/tl/C/sample_C_1000.csv"; fi
    "$PY" "$SCRIPT" "$csv" "$dst" "$N" "$REC" | tee "$dst/dock.log"
    summarize "$dst"
    touch "$dst/DONE"
  fi
done

# 2) Dock RL seed42 samples
for arm in D C; do
  dst="$RL/enrich200_rl_${arm}"
  csv="$RL/${arm}/sample_1000.csv"
  mkdir -p "$dst"
  if [[ -f "$dst/DONE" ]]; then
    echo "[skip] $dst" | tee -a "$LOG"; continue
  fi
  if [[ ! -f "$csv" ]]; then
    echo "[ERR] missing $csv" | tee -a "$LOG"; continue
  fi
  echo "[dock] RL arm=$arm n=$N $(date)" | tee -a "$LOG"
  "$PY" "$SCRIPT" "$csv" "$dst" "$N" "$REC" | tee "$dst/dock.log"
  # optional postprocess (for PB later)
  "$HOME/miniforge3/envs/diffsbdd/bin/python" "$POST" "$dst" >> "$dst/dock.log" 2>&1 || true
  summarize "$dst"
  touch "$dst/DONE"
  echo "[done] RL arm=$arm $(date)" | tee -a "$LOG"
done

# Combined comparison table
"$HOME/miniforge3/envs/diffsbdd/bin/python" - <<'PY' | tee "$RL/enrich200_summary.txt"
from pathlib import Path
RL=Path.home()/'aidrug/cascade-phaseA/rl'
lines=['# Enrichment n=200 — TL vs RL (seed 42)', '']
for name in ['enrich200_tl_D','enrich200_tl_C','enrich200_rl_D','enrich200_rl_C']:
  p=RL/name/'vina_summary.txt'
  lines.append(f'## {name}')
  lines.append(p.read_text() if p.exists() else 'MISSING')
  lines.append('')
Path(RL/'enrich200_summary.txt').write_text('\n'.join(lines))
print('\n'.join(lines))
PY

echo "=== ENRICH200_DONE $(date) ===" | tee -a "$LOG"
touch "$RL/ENRICH200_DONE"
