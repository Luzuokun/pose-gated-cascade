# pose-gated-cascade

Code and project documentation for:

> **Pose-quality gating improves chemical language model transfer learning from structure-based generated ligand libraries**  
> Zuokun Lu (ORCID [0000-0002-4340-0376](https://orcid.org/0000-0002-4340-0376))  
> Department of Food and Pharmacy, Xuchang University · luzuokun@xcu.edu.cn

This repository holds **code, configs (as available), environment notes, and analysis/plotting scripts**.  
Frozen numerical libraries, PoseBusters tables, RL trajectories, and docking score files belong in the companion **Zenodo** archive (DOI placeholder below).

Public handbook: https://luzuokun.github.io/ai-drug-discovery-lab/

## GitHub vs Zenodo

| Location | Contents |
| --- | --- |
| **This GitHub repo** | DiffSBDD/PoseBusters/REINVENT4/Vina configs and scripts, chemspace / interaction / selection analysis, figure rebuild scripts, conda/pip environment files |
| **Zenodo record** | BRAF/EGFR generated libraries, PoseBusters per-molecule tables, TL corpora and samples, RL trajectories, docking scores, figure/table source CSVs, SHA256 manifests, software version snapshot |

- GitHub: https://github.com/Luzuokun/pose-gated-cascade
- Zenodo (this version): https://doi.org/10.5281/zenodo.24913687
- Zenodo (all versions): https://doi.org/10.5281/zenodo.24913686

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24913687.svg)](https://doi.org/10.5281/zenodo.24913687)

## What this deposit supports

Reproducibility of the **computational** pose-gated cascade study (DiffSBDD → PoseBusters gate → REINVENT4 TL/RL → AutoDock Vina enrich200 on BRAF; matched TL + single-seed RL on EGFR).  
It does **not** claim experimental activity of any generated molecule.

## Repository layout

```
configs/
  diffsbbd/          # run_n500_chunked.sh (BRAF/EGFR) + generation_params.md
  posebusters/       # bust CLI notes (protein-conditioned)
  reinvent4_tl/      # BRAF/EGFR TOMLs (incl. multi-seed)
  reinvent4_rl/      # BRAF/EGFR RL + scoring TOMLs
  vina/              # box definitions
scripts/
  analysis/          # chemspace, interactions, selection, PeerJ helpers
  docking/           # dock_smiles_pilot, vina_oracle, enrich/RL runners
  generation/        # DiffSBDD chunked generation scripts
  plotting/          # fig1–fig5, figS1–S4, style.py, build_all.py
  posebusters/       # extract_pb_pass.py
  tl/                # TL runner helpers
envs/                # conda exports, pip freezes, measured versions
docs/                # DATA_MANIFEST.md, third-party license notes
```

## Software versions (from SI.docx/PDF)

| Component | Version / setting |
| --- | --- |
| Host | Ubuntu workstation, NVIDIA RTX 4060 Ti (16 GB), ~62 GiB RAM |
| DiffSBDD | Official repo + CrossDocked `crossdocked_fullatom_cond.ckpt`; PyTorch 2.0.1+cu118 |
| PoseBusters | 0.6.5 (protein-conditioned, 22 checks) |
| REINVENT4 | 4.8.24 (PyTorch 2.12.0+cu126); public `reinvent.prior` |
| Docking | AutoDock Vina `b87c493-mod` (apo2mol env; measured 2026-12-07) |
| Cheminformatics | RDKit env-specific: apo2mol `2022.09.5`; diffsbdd `2026.09.1`; reinvent4 `2026.03.3` |

See `envs/software_versions.md` and the conda/pip freezes in `envs/`. Paths inside TOML configs are those used on the original workstation and should be edited to local paths before rerunning.

## How to cite

Prefer the PeerJ article once published. Until then, cite this repository and the Zenodo DOI (after minting). See `CITATION.cff`.

## License

- **Code in this repository:** MIT (see `LICENSE`)
- **Zenodo data (intended):** CC BY 4.0
- **Third-party tools / checkpoints:** original licenses only (DiffSBDD/CrossDocked Zenodo checkpoint; REINVENT4 prior; PoseBusters; AutoDock Vina; RDKit). Do not redistribute restricted weights.

## Out of scope / intentionally excluded

- C-matched (`tl_cmatched`) size-matched controls (pending / not part of the public paper deposit)
- Third-party pretrained checkpoints and `reinvent.prior` weights
- Manuscript Word/PDF / cover letter (live in the PeerJ submission pack, not this code repo)

## Related existing GitHub repos under Luzuokun

No existing **pose-gated-cascade** repository was found. Related but distinct:

- https://github.com/Luzuokun/ai-drug-discovery-lab (public handbook)
- https://github.com/Luzuokun/reinvent-agent
- https://github.com/Luzuokun/EGFR-T790M-AI-drug-design (private; different project)
