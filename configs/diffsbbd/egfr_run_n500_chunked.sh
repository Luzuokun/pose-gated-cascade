#!/usr/bin/env bash
# Resumable DiffSBDD N=500 on EGFR 4WKQ: 10 chunks x 50 mols, batch_size=10 (4060 Ti 16GB).
set -euo pipefail
ENV=/home/luzuokun/miniforge3/envs/diffsbdd
export PATH="$ENV/bin:$PATH"
unset LD_PRELOAD
ROOT=/home/luzuokun/aidrug/DiffSBDD
OUTDIR=/home/luzuokun/aidrug/cascade-phaseA-egfr/samples
LOGDIR=/home/luzuokun/aidrug/cascade-phaseA-egfr/logs
CHUNKDIR="$OUTDIR/n500_chunks"
PDB=/home/luzuokun/aidrug/cascade-phaseA-egfr/data/4WKQ/4WKQ.pdb
CKPT=$ROOT/checkpoints/crossdocked_fullatom_cond.ckpt
FINAL=$OUTDIR/4WKQ_n500.sdf
N_TOTAL=500
CHUNK=50
BATCH=10
mkdir -p "$CHUNKDIR" "$LOGDIR"
cd "$ROOT"
N_CHUNKS=$((N_TOTAL / CHUNK))
echo "[$(date '+%F %T')] start n500 chunked EGFR 4WKQ: $N_CHUNKS chunks x $CHUNK (batch=$BATCH)" | tee -a "$LOGDIR/n500_chunked.log"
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
    --ref_ligand A:1101 \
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
# Auto PoseBusters gate after sampling
PROT=/home/luzuokun/aidrug/cascade-phaseA-egfr/data/4WKQ/protein_only.pdb
GATE=/home/luzuokun/aidrug/cascade-phaseA-egfr/gate
mkdir -p "$GATE"
echo "[$(date '+%F %T')] PoseBusters gate start" | tee -a "$LOGDIR/n500_chunked.log"
bust "$FINAL" -p "$PROT" --outfmt csv --output "$GATE/n500_posebusters.csv" \
  >> "$LOGDIR/n500_bust.stdout.log" 2>> "$LOGDIR/n500_bust.stderr.log" || true
bust "$FINAL" -p "$PROT" --outfmt short --output "$GATE/n500_posebusters_short.txt" \
  >> "$LOGDIR/n500_bust.stdout.log" 2>> "$LOGDIR/n500_bust.stderr.log" || true
python - <<'PY'
import csv
from pathlib import Path
from rdkit import Chem
gate=Path('/home/luzuokun/aidrug/cascade-phaseA-egfr/gate')
sdf=Path('/home/luzuokun/aidrug/cascade-phaseA-egfr/samples/4WKQ_n500.sdf')
csv_path=gate/'n500_posebusters.csv'
rows=list(csv.DictReader(open(csv_path)))
if not rows:
    print('empty PB csv'); raise SystemExit(1)
# Match BRAF: 22 PoseBusters checks (exclude loader flags)
EXCLUDE={'file','molecule','position','mol_pred_loaded','mol_cond_loaded','mol_true_loaded','name'}
check_cols=[k for k in rows[0].keys() if k not in EXCLUDE]
pass_idx=[]
for i,r in enumerate(rows):
    ok=True
    for k in check_cols:
        v=str(r.get(k,'')).strip().lower()
        if v in ('true','false'):
            if v!='true':
                ok=False; break
        elif v in ('','nan','none'):
            ok=False; break
    if ok:
        pass_idx.append(i)
print(f'PB rows={len(rows)} checks={len(check_cols)} full_pass={len(pass_idx)} rate={len(pass_idx)/max(1,len(rows)):.3f}')
supp=list(Chem.SDMolSupplier(str(sdf), sanitize=False, removeHs=False))
w=Chem.SDWriter(str(gate/'n500_PBpass.sdf'))
kept=0
for i in pass_idx:
    if i < len(supp) and supp[i] is not None:
        w.write(supp[i]); kept+=1
w.close()
# failure mode counts
from collections import Counter
fail=Counter()
for i,r in enumerate(rows):
    if i in pass_idx: continue
    for k in check_cols:
        v=str(r.get(k,'')).strip().lower()
        if v=='false':
            fail[k]+=1
(gate/'n500_failures.txt').write_text('\n'.join(f'{k}\t{v}' for k,v in fail.most_common())+'\n')
summary=gate/'n500_summary.txt'
summary.write_text(f'EGFR 4WKQ N={len(rows)} checks={len(check_cols)} PB_full_pass={len(pass_idx)} rate={len(pass_idx)/max(1,len(rows)):.4f} kept_sdf={kept}\n')
print('wrote', gate/'n500_PBpass.sdf', 'kept', kept)
print(summary.read_text())
PY
echo "[$(date '+%F %T')] PoseBusters gate done" | tee -a "$LOGDIR/n500_chunked.log"
