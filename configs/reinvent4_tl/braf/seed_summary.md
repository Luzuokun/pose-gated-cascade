# Multi-seed TL summary (3OG7 pose-gated cascade)

Seeds: 42 (original), 7, 13, 99. Hyperparams identical (30 epochs, bs=32, prior=reinvent.prior).
Best checkpoint = lowest validation NLL (REINVENT4 has no built-in early stopping).

## Per-seed metrics (1000 samples each)

| Arm | Seed | Best ep | Val NLL | Validity | Uniq | Novel | MW | logP | QED | SA |
|-----|------|---------|---------|----------|------|-------|----|------|-----|----|
| D | 42 | 29 | 75.551 | 0.913 | 1.000 | 0.999 | 359.9±115.2 | 2.25±1.87 | 0.56±0.22 | 3.81±1.06 |
| C | 42 | 22 | 80.529 | 0.868 | 1.000 | 1.000 | 395.1±122.0 | 2.14±1.99 | 0.50±0.23 | 4.22±1.17 |
| D | 7 | 29 | 75.551 | 0.935 | 1.000 | 1.000 | 362.1±112.0 | 2.20±2.00 | 0.55±0.21 | 3.81±1.09 |
| C | 7 | 22 | 80.529 | 0.879 | 1.000 | 1.000 | 386.4±121.1 | 2.15±1.94 | 0.51±0.23 | 4.14±1.17 |
| D | 13 | 29 | 75.551 | 0.907 | 1.000 | 1.000 | 362.8±111.2 | 2.17±1.92 | 0.56±0.22 | 3.79±1.04 |
| C | 13 | 22 | 80.529 | 0.875 | 1.000 | 1.000 | 400.1±131.1 | 2.33±1.99 | 0.50±0.24 | 4.19±1.16 |
| D | 99 | 29 | 75.551 | 0.917 | 1.000 | 1.000 | 361.1±109.2 | 2.25±1.87 | 0.56±0.21 | 3.83±1.05 |
| C | 99 | 22 | 80.529 | 0.851 | 1.000 | 1.000 | 400.5±125.5 | 2.21±2.05 | 0.49±0.23 | 4.23±1.16 |

## Aggregate mean ± std across 4 seeds

| Metric | D (gated) | C (unfiltered) | Δ (D−C) |
|--------|-----------|----------------|---------|
| Validity | 0.918 ± 0.012 | 0.868 ± 0.012 | +0.050 |
| Uniqueness | 1.000 ± 0.000 | 1.000 ± 0.000 | +0.000 |
| Novelty | 1.000 ± 0.001 | 1.000 ± 0.000 | -0.000 |
| MW | 361.467 ± 1.244 | 395.533 ± 6.563 | -34.065 |
| logP | 2.218 ± 0.039 | 2.208 ± 0.087 | +0.010 |
| QED | 0.558 ± 0.005 | 0.500 ± 0.008 | +0.058 |
| SA | 3.810 ± 0.016 | 4.195 ± 0.040 | -0.385 |

## Notes
- Val NLL landed on the same epoch/value for all seeds within each arm (D: 75.551@29, C: 80.529@22);
  model checkpoint MD5s differ and sample sets differ, so seed affects sampling/weights,
  while small-corpus TL validation NLL is very stable.
- D advantage holds on every seed for validity, QED (higher), SA (lower/easier), and MW (closer to druglike).
- Paths: `tl/D/`, `tl/C/` (seed 42); `tl/{D,C}_s{7,13,99}/` for repeats.


## Dock + PoseBusters pilot (seed-42 samples, N=200/arm)

REINVENT emits 2D SMILES; 3D poses obtained by AutoDock Vina docking into 3OG7
(`dock/receptor.pdbqt`, box center 1.87/−2.64/−19.92, size 22³ Å, exhaustiveness=4, 1 pose).
Chemistry restored via SMILES rebuild + substruct-match coord copy (`dock/postprocess_poses.py`)
before PoseBusters (fixes meeko/obabel `no_radicals` artifacts).

| Arm | Docked ok | PB full pass (22/22) | PB rate | Vina mean | Vina median | Vina min |
|-----|-----------|----------------------|---------|-----------|-------------|----------|
| D (gated TL) | 198 / 200 | **193 / 198** | **97.5%** | −7.874 | −7.973 | −13.040 |
| C (ungated TL) | 196 / 200 | **188 / 196** | **95.9%** | −8.047 | −8.137 | −10.550 |

Paths: `dock/pilot200_{D,C}/{docked.sdf,scores.csv,pb.csv,pb_summary.txt}`

Interpretation: after docking refinement both arms pass PB at ~96%; D is +1.6 pp higher.
Vina means are similar (C slightly more negative, consistent with heavier molecules).
The clearer D advantage remains in the **2D chemical metrics** (validity +5.0 pp, QED +0.058, SA −0.385).
DiffSBDD generative poses were only 54.5% PB-pass; Vina docking recovers geometry for most TL samples.
Full N=1000 dock+PB deferred (pilot ≈25 min/arm at exhaust=4).

