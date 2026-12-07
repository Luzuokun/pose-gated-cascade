#!/usr/bin/env bash
set -euo pipefail
ROOT=/home/luzuokun/aidrug/cascade-phaseA-egfr
TL=$ROOT/tl
ENV_D=/home/luzuokun/miniforge3/envs/diffsbdd
ENV_R=/home/luzuokun/miniforge3/envs/reinvent4
REINVENT=$ENV_R/bin/reinvent
PICK=$ROOT/scripts/pick_best_tl_chkpt.py
mkdir -p "$TL/D" "$TL/C" "$ROOT/logs"

PASS=$ROOT/gate/n500_PBpass.sdf
ALL=$ROOT/samples/4WKQ_n500.sdf
test -s "$PASS"
test -s "$ALL"

export PATH="$ENV_D/bin:$PATH"
cp /home/luzuokun/aidrug/cascade-phaseA/tl/prep_smiles.py "$TL/prep_smiles.py"
cp /home/luzuokun/aidrug/cascade-phaseA/tl/metrics.py "$TL/metrics.py"
python "$TL/prep_smiles.py" "$PASS" "$TL" D | tee -a "$ROOT/logs/tl_prep.log"
python "$TL/prep_smiles.py" "$ALL"  "$TL" C | tee -a "$ROOT/logs/tl_prep.log"

for ARM in D C; do
  mkdir -p "$TL/$ARM"
  cat > "$TL/tl_${ARM}.toml" <<TOML
run_type = "transfer_learning"
device = "cuda:0"
seed = 42
tb_logdir = "$TL/$ARM/tb_TL"
json_out_config = "$TL/$ARM/tl_${ARM}_config.json"

[parameters]
input_model_file = "/home/luzuokun/Downloads/reinvent.prior"
smiles_file = "$TL/${ARM}_train.smi"
validation_smiles_file = "$TL/${ARM}_valid.smi"
output_model_file = "$TL/$ARM/tl_${ARM}.model"

num_epochs = 30
save_every_n_epochs = 1
batch_size = 32
sample_batch_size = 128
num_refs = 0
standardize_smiles = true
randomize_smiles = true
shuffle_each_epoch = true
TOML
  cat > "$TL/sample_${ARM}.toml" <<TOML
run_type = "sampling"
device = "cuda:0"
json_out_config = "$TL/$ARM/sample_${ARM}_config.json"

[parameters]
model_file = "$TL/$ARM/tl_${ARM}.model"
output_file = "$TL/$ARM/sample_${ARM}_1000.csv"
num_smiles = 1000
unique_molecules = false
randomize_smiles = true
TOML
done

export PATH="$ENV_R/bin:$PATH"
cd "$TL"

run_arm() {
  local ARM=$1
  echo "[$(date '+%F %T')] TL $ARM start" | tee -a "$ROOT/logs/tl_seed42.log"
  (cd "$TL/$ARM" && $REINVENT -s 42 -l tl.log "$TL/tl_${ARM}.toml") 2>&1 | tee -a "$ROOT/logs/tl_seed42.log"
  $ENV_R/bin/python "$PICK" "$TL/$ARM" "$TL/sample_${ARM}.toml" "tl_${ARM}.model" | tee -a "$ROOT/logs/tl_seed42.log"
  echo "[$(date '+%F %T')] sample $ARM" | tee -a "$ROOT/logs/tl_seed42.log"
  (cd "$TL/$ARM" && $REINVENT -s 42 -l sample.log "$TL/sample_${ARM}.toml") 2>&1 | tee -a "$ROOT/logs/tl_seed42.log"
  $ENV_D/bin/python "$TL/metrics.py" "$TL/$ARM/sample_${ARM}_1000.csv" "$TL/${ARM}_all.smi" "$ARM" \
    | tee "$TL/$ARM/metrics.txt" | tee -a "$ROOT/logs/tl_seed42.log"
}

run_arm D
run_arm C

# Comparison summary
{
  echo "# EGFR 4WKQ TL seed42 — D (gated) vs C (ungated)"
  echo "Generated: $(date '+%F %T %Z')"
  echo
  echo "## Corpus"
  wc -l "$TL"/D_*.smi "$TL"/C_*.smi
  echo
  echo "## Best checkpoints"
  cat "$TL/D/best_chkpt.txt" 2>/dev/null || true
  echo '---'
  cat "$TL/C/best_chkpt.txt" 2>/dev/null || true
  echo
  echo "## Metrics D"
  cat "$TL/D/metrics.txt" 2>/dev/null || true
  echo
  echo "## Metrics C"
  cat "$TL/C/metrics.txt" 2>/dev/null || true
} > "$TL/seed42_summary.md"
cp "$TL/seed42_summary.md" "$ROOT/results/tl_seed42_summary.md"
echo "[$(date '+%F %T')] TL D+C seed42 DONE" | tee -a "$ROOT/logs/tl_seed42.log"
touch "$TL/SEED42_DONE"
