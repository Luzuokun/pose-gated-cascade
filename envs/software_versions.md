# Software versions

## From Supporting Information (SI.docx/PDF, PeerJ pack 20261204)

| Component | Version / setting |
| --- | --- |
| Host | Ubuntu workstation, NVIDIA RTX 4060 Ti (16 GB), approximately 62 GiB RAM |
| DiffSBDD | Official repository + CrossDocked `crossdocked_fullatom_cond.ckpt`; PyTorch 2.0.1+cu118 |
| PoseBusters | 0.6.5 (protein-conditioned mode, 22 checks) |
| REINVENT4 | 4.8.24 (PyTorch 2.12.0+cu126); public reinvent.prior agent |
| Docking | AutoDock Vina binary used in the local analysis environment |
| Cheminformatics | RDKit |
| FLOWR | Not used in this study (deferred) |

## Measured on workstation (2026-12-07, conda envs)

```
Collected: 2026-12-07T11:18:20+08:00
vina (apo2mol): AutoDock Vina b87c493-mod 
RDKit (apo2mol): 2022.09.5
RDKit (diffsbdd): 2026.09.1
PoseBusters (diffsbdd): 0.6.5
REINVENT (reinvent4): 4.8.24
RDKit (reinvent4): 2026.03.3
torch (reinvent4): 2.12.0+cu126
torch (diffsbdd): 2.0.1+cu118
```

Notes:
- AutoDock Vina reports `AutoDock Vina b87c493-mod` (git/mod build string; not a dotted semver).
- RDKit differs by env: apo2mol docking `2022.09.5`; diffsbdd/PoseBusters `2026.09.1`; reinvent4 `2026.03.3`.
- See also `environment-*.yml` and `pip-freeze-*.txt` in this directory.
