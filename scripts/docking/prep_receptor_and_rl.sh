#!/usr/bin/env bash
set -euo pipefail
ROOT=/home/luzuokun/aidrug/cascade-phaseA-egfr
ENV_A=/home/luzuokun/miniforge3/envs/apo2mol
DOCK=$ROOT/dock
mkdir -p "$DOCK" "$ROOT/rl/D" "$ROOT/rl/C" "$ROOT/rl/smoke_D" "$ROOT/rl/smoke_C"

# Prepare pdbqt from protein_only if missing
if [[ ! -s $DOCK/receptor.pdbqt ]]; then
  export PATH="$ENV_A/bin:$PATH"
  # Prefer meeko if available; else obabel
  if command -v mk_prepare_receptor.py >/dev/null 2>&1; then
    mk_prepare_receptor.py -i $ROOT/data/4WKQ/protein_only.pdb -o $DOCK/receptor.pdbqt
  else
    obabel $ROOT/data/4WKQ/protein_only.pdb -O $DOCK/receptor.pdbqt -xr
  fi
fi
# Copy vina oracle from BRAF and retarget box
cp /home/luzuokun/aidrug/cascade-phaseA/rl/vina_oracle.py $ROOT/rl/vina_oracle.py
# Patch paths/box in oracle
python3 - <<'PY'
from pathlib import Path
p=Path('/home/luzuokun/aidrug/cascade-phaseA-egfr/rl/vina_oracle.py')
t=p.read_text()
# Read box
box=Path('/home/luzuokun/aidrug/cascade-phaseA-egfr/dock/box.txt').read_text()
# center=1.457,194.208,20.413
# size=22.0,22.0,22.7
import re
c=re.search(r'center=([-\d.]+),([-\d.]+),([-\d.]+)', box)
s=re.search(r'size=([-\d.]+),([-\d.]+),([-\d.]+)', box)
cx,cy,cz=map(float,c.groups()); sx,sy,sz=map(float,s.groups())
# Replace common BRAF constants
t2=t
t2=re.sub(r'RECEPTOR\s*=\s*[^\n]+', "RECEPTOR = '/home/luzuokun/aidrug/cascade-phaseA-egfr/dock/receptor.pdbqt'", t2)
# CENTER / SIZE patterns from BRAF
for pat, rep in [
    (r'CENTER\s*=\s*\([^)]+\)', f'CENTER = ({cx}, {cy}, {cz})'),
    (r'SIZE\s*=\s*\([^)]+\)', f'SIZE = ({sx}, {sy}, {sz})'),
]:
    if re.search(pat, t2):
        t2=re.sub(pat, rep, t2)
# Also try lowercase
t2=re.sub(r"cascade-phaseA/dock", "cascade-phaseA-egfr/dock", t2)
p.write_text(t2)
print('oracle patched')
print('CENTER', cx,cy,cz, 'SIZE', sx,sy,sz)
# show key lines
for line in p.read_text().splitlines():
    if any(k in line for k in ('RECEPTOR','CENTER','SIZE','VINA','exhaust')):
        print(line)
PY

# Write scoring + rl tomls for D and C (mirror BRAF)
for ARM in D C; do
  # Prefer best chkpt
  BEST=$(awk -F= '/^ep=/{print $2}' $ROOT/tl/$ARM/best_chkpt.txt 2>/dev/null || echo '')
  AGENT=$ROOT/tl/$ARM/tl_${ARM}.model
  if [[ -n "$BEST" && -f $ROOT/tl/$ARM/tl_${ARM}.model.${BEST}.chkpt ]]; then
    AGENT=$ROOT/tl/$ARM/tl_${ARM}.model.${BEST}.chkpt
  elif [[ -f $(head -1 $ROOT/tl/$ARM/best_chkpt.txt) ]]; then
    AGENT=$(head -1 $ROOT/tl/$ARM/best_chkpt.txt)
  fi
  mkdir -p $ROOT/rl/$ARM
  cat > $ROOT/rl/$ARM/scoring.toml <<TOML
[[component]]
[component.ExternalProcess]
[[component.ExternalProcess.endpoint]]
name = "Vina docking"
weight = 0.55
params.executable = "/home/luzuokun/miniforge3/envs/apo2mol/bin/python"
params.args = "/home/luzuokun/aidrug/cascade-phaseA-egfr/rl/vina_oracle.py"
params.property = "vina_score"
transform.type = "reverse_sigmoid"
transform.high = -5.0
transform.low = -12.0
transform.k = 0.4

[[component]]
[component.QED]
[[component.QED.endpoint]]
name = "QED"
weight = 0.25

[[component]]
[component.SAScore]
[[component.SAScore.endpoint]]
name = "SA Score"
weight = 0.20
transform.type = "reverse_sigmoid"
transform.high = 6.0
transform.low = 2.0
transform.k = 0.5
TOML
  cat > $ROOT/rl/$ARM/rl.toml <<TOML
run_type = "staged_learning"
device = "cuda:0"
seed = 42
tb_logdir = "$ROOT/rl/$ARM/tb_RL"
json_out_config = "$ROOT/rl/$ARM/rl_config.json"

[parameters]
summary_csv_prefix = "$ROOT/rl/$ARM/summary"
use_checkpoint = false
purge_memories = false
prior_file = "/home/luzuokun/Downloads/reinvent.prior"
agent_file = "$AGENT"
batch_size = 24
randomize_smiles = true

[learning_strategy]
type = "dap"
sigma = 128
rate = 0.0001

[diversity_filter]
type = "IdenticalMurckoScaffold"
bucket_size = 25
minscore = 0.35
minsimilarity = 0.4
penalty_multiplier = 0.5

[[stage]]
chkpt_file = "$ROOT/rl/$ARM/rl_${ARM}.chkpt"
termination = "simple"
max_score = 0.85
min_steps = 20
max_steps = 80

[stage.scoring]
type = "geometric_mean"
filename = "$ROOT/rl/$ARM/scoring.toml"
filetype = "toml"
TOML
  echo "RL $ARM agent=$AGENT"
done
echo RL_CONFIGS_READY
