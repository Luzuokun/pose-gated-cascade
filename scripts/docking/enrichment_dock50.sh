#!/usr/bin/env bash
set -euo pipefail
export PATH="$HOME/miniforge3/envs/apo2mol/bin:$PATH"
PY="$HOME/miniforge3/envs/apo2mol/bin/python"
DOCK="$HOME/aidrug/cascade-phaseA/dock"
SCRIPT="$DOCK/dock_smiles_pilot.py"
REC="$DOCK/receptor.pdbqt"
RL="$HOME/aidrug/cascade-phaseA/rl"
POST="$DOCK/postprocess_poses.py"
N=50
for src in \
  "tl_D:$HOME/aidrug/cascade-phaseA/tl/D/sample_D_1000.csv" \
  "tl_C:$HOME/aidrug/cascade-phaseA/tl/C/sample_C_1000.csv" \
  "smoke_D:$RL/smoke_D/sample_1000.csv" \
  "smoke_C:$RL/smoke_C/sample_1000.csv"
do
  name=${src%%:*}; csv=${src#*:}
  out="$RL/enrich50_$name"
  mkdir -p "$out"
  if [[ -f "$out/DONE" ]]; then echo "[skip] $name"; continue; fi
  echo "[dock] $name n=$N $(date)"
  "$PY" "$SCRIPT" "$csv" "$out" "$N" "$REC" | tee "$out/dock.log"
  # postprocess chemistry
  ~/miniforge3/envs/diffsbdd/bin/python "$POST" "$out" | tee -a "$out/dock.log"
  # summarize vina from scores.csv
  ~/miniforge3/envs/diffsbdd/bin/python - "$out/scores.csv" "$out/vina_summary.txt" <<'PY'
import csv,sys,statistics
vals=[float(r['vina_kcal']) for r in csv.DictReader(open(sys.argv[1])) if r.get('ok')=='ok' and r.get('vina_kcal')]
open(sys.argv[2],'w').write(f'n={len(vals)} mean={statistics.mean(vals):.3f} median={statistics.median(vals):.3f} pct_lt_neg8={sum(v<-8 for v in vals)/len(vals):.3f} pct_lt_neg9={sum(v<-9 for v in vals)/len(vals):.3f}\n')
print(open(sys.argv[2]).read())
PY
  touch "$out/DONE"
done
echo ENRICH_DONE
