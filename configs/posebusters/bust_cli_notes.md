# PoseBusters gate (exact CLI used on the workstation)

- Package: `posebusters==0.6.5` in conda env `diffsbdd`
- CLI: `bust` at `~/miniforge3/envs/diffsbdd/bin/bust`
- Mode: protein-conditioned (`-p protein_only.pdb`), 22 checks

## BRAF (from `~/aidrug/cascade-phaseA/README.md`)

```bash
bust samples/3OG7_n500.sdf -p data/3OG7/protein_only.pdb \
  --outfmt csv --output gate/n500_posebusters.csv
```

Full-pass SDF extraction produced `gate/n500_PBpass.sdf` and `gate/n500_posebusters_fullpass.csv`
(see `gate/n500_summary.txt`: 266/488 = 54.5%).

## EGFR (from `scripts/run_n500_chunked.sh` / `watch_then_tl.sh`)

```bash
bust samples/4WKQ_n500.sdf -p data/4WKQ/protein_only.pdb \
  --outfmt csv --output gate/n500_posebusters.csv
bust samples/4WKQ_n500.sdf -p data/4WKQ/protein_only.pdb \
  --outfmt short --output gate/n500_posebusters_short.txt
python scripts/extract_pb_pass.py samples/4WKQ_n500.sdf gate/n500_posebusters.csv \
  gate/n500_PBpass.sdf gate/n500_summary.txt
```

Pass rate recorded in `gate/n500_summary.txt`: 260/486 = 0.5350.
