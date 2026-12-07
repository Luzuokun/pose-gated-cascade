#!/usr/bin/env bash
set -euo pipefail
RL="$HOME/aidrug/cascade-phaseA/rl"
REINVENT="$HOME/miniforge3/envs/reinvent4/bin/reinvent"
export VINA_EXHAUST=2 VINA_CPU=4
for arm in D C; do
  out="$RL/$arm"
  if [[ -f "$out/DONE" ]]; then
    echo "[skip] $out DONE"; continue
  fi
  echo "[run] full RL arm=$arm $(date)"
  cd "$out"
  nohup "$REINVENT" -s 42 rl.toml > rl.log 2>&1 &
  echo $! > rl.pid
  wait $! || true
  if grep -q 'Finished REINVENT' rl.log; then
    touch DONE
    echo "[done] arm=$arm $(date)"
  else
    echo "[ERR] arm=$arm did not finish cleanly" | tee -a rl.log
  fi
done
echo ALL_FULL_RL_DONE
