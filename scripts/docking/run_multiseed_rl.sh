#!/usr/bin/env bash
set -euo pipefail
RL="$HOME/aidrug/cascade-phaseA/rl"
REINVENT="$HOME/miniforge3/envs/reinvent4/bin/reinvent"
METRICS="$HOME/aidrug/cascade-phaseA/tl/metrics.py"
PY="$HOME/miniforge3/envs/reinvent4/bin/python"
export VINA_EXHAUST=2 VINA_CPU=4
LOG="$RL/multiseed_rl.log"
echo "=== multiseed RL start $(date) ===" | tee -a "$LOG"

run_one() {
  local arm="$1" seed="$2"
  local out="$RL/${arm}_s${seed}"
  if [[ -f "$out/DONE" ]]; then
    echo "[skip] $out DONE" | tee -a "$LOG"
    return 0
  fi
  echo "[run] RL arm=$arm seed=$seed $(date)" | tee -a "$LOG"
  cd "$out"
  # seed via CLI and toml
  nohup "$REINVENT" -s "$seed" rl.toml > rl.log 2>&1 &
  echo $! > rl.pid
  wait $! || true
  if grep -q 'Finished REINVENT' rl.log; then
    touch DONE
    echo "[done] train arm=$arm seed=$seed $(date)" | tee -a "$LOG"
    # sample 1000
    "$REINVENT" -s "$seed" sample.toml > sample.log 2>&1 || true
    # metrics (corpus = TL train for that arm)
    if [[ "$arm" == "D" ]]; then
      corpus="$HOME/aidrug/cascade-phaseA/tl/D_train.smi"
    else
      corpus="$HOME/aidrug/cascade-phaseA/tl/C_train.smi"
    fi
    if [[ -f sample_1000.csv ]]; then
      "$PY" "$METRICS" sample_1000.csv "$corpus" "RL_${arm}_s${seed}" > metrics.txt 2>&1 || true
    fi
    # step score summary
    "$PY" - "$out/summary_1.csv" "$out/train_summary.txt" <<'PY' || true
import csv,sys,statistics as st
rows=list(csv.DictReader(open(sys.argv[1])))
by={}
for r in rows:
  s=int(float(r['step'])); by.setdefault(s,[]).append(float(r['Score']))
lines=[]
for s in sorted(by):
  if s in (1,20,40,60,80) or s==max(by):
    lines.append(f'step={s} mean_score={st.mean(by[s]):.4f} n={len(by[s])}')
open(sys.argv[2],'w').write('\n'.join(lines)+'\n')
print('\n'.join(lines))
PY
  else
    echo "[ERR] arm=$arm seed=$seed did not finish" | tee -a "$LOG"
  fi
}

# order: D then C per seed (match prior full-RL style)
for seed in 7 13; do
  for arm in D C; do
    run_one "$arm" "$seed"
  done
done
echo "=== ALL_MULTISEED_RL_DONE $(date) ===" | tee -a "$LOG"
touch "$RL/MULTISEED_RL_DONE"
