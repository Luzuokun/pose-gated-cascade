#!/usr/bin/env bash
# Resumable DiffSBDD N=500 on 3OG7: 10 chunks x 50 mols, batch_size=10 (fits 4060 Ti 16GB).
set -euo pipefail
ENV=/home/luzuokun/miniforge3/envs/diffsbdd
export PATH="$ENV/bin:$PATH"
unset LD_PRELOAD
ROOT=/home/luzuokun/aidrug/DiffSBDD
OUTDIR=/home/luzuokun/aidrug/cascade-phaseA/samples
LOGDIR=/home/luzuokun/aidrug/cascade-phaseA/logs
CHUNKDIR="$OUTDIR/n500_chunks"
PDB=/home/luzuokun/aidrug/cascade-phaseA/data/3OG7/3OG7.pdb
CKPT=$ROOT/checkpoints/crossdocked_fullatom_cond.ckpt
FINAL=$OUTDIR/3OG7_n500.sdf
N_TOTAL=500
CHUNK=50
BATCH=10
mkdir -p "$CHUNKDIR" "$LOGDIR"
cd "$ROOT"
N_CHUNKS=$((N_TOTAL / CHUNK))
echo "[$(date '+%F %T')] start n500 chunked: $N_CHUNKS chunks x $CHUNK (batch=$BATCH)" | tee -a "$LOGDIR/n500_chunked.log"
for i in $(seq -w 1 "$N_CHUNKS"); do
  OUT="$CHUNKDIR/chunk_${i}.sdf"
  if [[ -s "$OUT" ]]; then
    n=$(grep -c '^\$\$\$\$' "$OUT" || true)
    MIN_KEEP=45
    if [[ "$n" -ge "$MIN_KEEP" ]]; then
      echo "[$(date '+%F %T')] skip chunk $i (already $n mols, keep>=$MIN_KEEP)" | tee -a "$LOGDIR/n500_chunked.log"
      continue
    fi
    echo "[$(date '+%F %T')] incomplete chunk $i ($n); regenerating" | tee -a "$LOGDIR/n500_chunked.log"
    rm -f "$OUT"
  fi
  echo "[$(date '+%F %T')] generating chunk $i ..." | tee -a "$LOGDIR/n500_chunked.log"
  python generate_ligands.py "$CKPT" \
    --pdbfile "$PDB" \
    --outfile "$OUT" \
    --ref_ligand A:1 \
    --n_samples "$CHUNK" \
    --batch_size "$BATCH" \
    --sanitize \
    >> "$LOGDIR/n500_chunked.stdout.log" \
    2>> "$LOGDIR/n500_chunked.stderr.log"
  n=$(grep -c '^\$\$\$\$' "$OUT" || true)
  echo "[$(date '+%F %T')] chunk $i done ($n mols)" | tee -a "$LOGDIR/n500_chunked.log"
  cat "$CHUNKDIR"/chunk_*.sdf > "$FINAL.tmp"
  mv "$FINAL.tmp" "$FINAL"
  echo "[$(date '+%F %T')] merged -> $FINAL ($(grep -c '^\$\$\$\$' "$FINAL" || true) mols)" | tee -a "$LOGDIR/n500_chunked.log"
done
echo "[$(date '+%F %T')] ALL DONE: $FINAL" | tee -a "$LOGDIR/n500_chunked.log"
