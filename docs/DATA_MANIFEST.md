# Data manifest (GitHub ↔ Zenodo)

Paths below refer to the companion Zenodo tree staged at  
`/workspace/pose-gated-cascade-deposit/zenodo/` (zip later for upload).

Use `zenodo/MANIFEST.csv` and `zenodo/SHA256SUMS` as the authoritative file list.

## Present in this staging (from PeerJ frozen pack 20261204)

| Zenodo path pattern | Role | Figures / tables |
| --- | --- | --- |
| `braf/tl_corpora/*.smi`, `egfr/tl_corpora/*.smi` | Frozen TL corpora C_all / D_all | Table 2; S9–S11; Fig. 4 |
| `*/tl_samples/sample_*_1000.csv` | 1000-SMILES TL samples | S1–S2; S12 |
| `braf/docking/enrich200_*_scores.csv` + `*_docked.sdf` | BRAF enrich200 per-ligand scores/poses | Table S5; Fig. 3; Fig. S1; Fig. 5 |
| `egfr/rl_trajectories/summary_*_seed42.csv` | EGFR seed-42 RL summaries (not full traces) | Table S4 |
| `*/selected_poses/*.sdf` | Representative pose SDFs | Fig. 5; Fig. S4; S13–S15 |
| `figure_source/*` | CSV/JSON used to rebuild SI/main tables & plots | S1–S15; Figs 1–5, S1–S4 |
| `proteins/*` | Processed protein / receptor / ligand extracts + PDB copies as used | Methods; Fig. 5 |
| `software_versions.txt` | SI software/hardware snapshot | SI notes |

## Formerly missing — filled 2026-12-07 from workstation

| Zenodo / GitHub path | Status |
| --- | --- |
| `*/generation/*.sdf` | Filled |
| `*/posebusters/*` | Filled (CSV + PBpass SDF) |
| `configs/reinvent4_*` | Filled (TOMLs) |
| `*/rl_trajectories/*/summary_1.csv` | Filled |
| `github/envs/*` | conda/pip freezes + measured versions |

Residual gaps (C-matched, checkpoints, TensorBoard, Vina semver): see deposit-root `DATA_GAPS.md` / `FILL_REPORT.md`.

## Explicitly excluded

- `tl_cmatched` / C-matched controls
- DiffSBDD / REINVENT4 pretrained checkpoints
