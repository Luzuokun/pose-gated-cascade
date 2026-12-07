# Third-party tools and licenses (notes)

This project **does not relicense** third-party software or weights.

| Tool / asset | Role in study | License note |
| --- | --- | --- |
| DiffSBDD | 3D ligand generation | Follow upstream DiffSBDD repository license; CrossDocked conditional checkpoint is third-party — do not redistribute if upstream forbids |
| CrossDocked / DiffSBDD Zenodo checkpoint (`crossdocked_fullatom_cond.ckpt`) | Generation prior | Original Zenodo/upstream terms; manuscript notes DOI 10.5281/zenodo.4127433 historically returned HTTP 410 — cite current upstream source |
| PoseBusters 0.6.5 | Physical-validity gate | Upstream PoseBusters license |
| REINVENT4 4.8.24 + `reinvent.prior` | TL / RL | AstraZeneca REINVENT4 license; prior weights stay under original terms |
| AutoDock Vina | Docking / RL oracle | Upstream Vina license |
| RDKit | Cheminformatics | BSD-style RDKit license |
| PDB entries 3OG7, 4WKQ | Input structures | wwPDB policies; cite PDB IDs |

Plotting dependencies for manuscript rebuild: see `envs/requirements-plotting.txt`.
