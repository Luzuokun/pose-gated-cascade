# DiffSBDD generation parameters (from run_n500_chunked.sh)

Checkpoint (not redistributed): DiffSBDD `checkpoints/crossdocked_fullatom_cond.ckpt`
Env: conda `diffsbdd`
Tool: `python generate_ligands.py` with `--sanitize`

| Pocket | PDB | ref_ligand | n_samples | chunk | batch_size | output |
| --- | --- | --- | --- | --- | --- | --- |
| BRAF | 3OG7 | A:1 | 500 | 50 | 10 | samples/3OG7_n500.sdf |
| EGFR | 4WKQ | A:1101 | 500 | 50 | 10 | samples/4WKQ_n500.sdf |
