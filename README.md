# `qmmm-formulation-engine`

Multiscale **Electrostatic QM/MM + Active-Learned MLIP + 3D KMC + Bayesian Calibration** engine for digitizing condensed-phase reactive interfaces—starting with **EUV Metal-Oxo Photoresists (`BuSn₁₂`)** and extensible via swappable trigger modules to **CMP slurries**, **Battery SEI**, and **PFAS destruction**.

## Architecture

1. **Film / Interface Builder (`core/film_builder.py`)**: Builds cluster/solvent/counterion 3D coordinates (`BuSn₁₂` tin-oxo cage or SMILES-based molecules) and packs periodic amorphous boxes to target density.
2. **MM / Surrogate Potential (`core/potentials.py`)**: Uses `MACE` + `AIMNet2` on GPU nodes, with a clean damped electrostatics + UFF/Morse fallback for fast local CPU smoke testing.
3. **Trigger Domain Packs (`triggers/`)**:
   - `euv_cascade.py`: 92 eV photon absorption + 1–20 eV inelastic secondary-electron track seeder.
   - `cmp_electrochem.py`: Applied voltage + mechanical shear stub for Track 2 (CMP inhibitor screening).
4. **Electrostatic QM/MM Oracle (`core/qmmm_oracle.py`)**: Wraps `PySCF` / `gpu4pyscf` (`pyscf.qmmm.mm_charge`) with Gaussian-blurred MM charges (preventing electron spill-out) to compute vertical IP/EA, condensed-phase `Sn–C` cleavage BDEs, and reaction barriers.
5. **Active Learner (`core/active_learner.py`)**: Uncertainty-driven sampling (`ΔF` force variance) exporting training frames to `extxyz`/`jsonl` for MLIP fine-tuning.
6. **3D KMC Percolation (`core/kmc_engine.py`)**: Propagates photon/electron events across a `20×20×20 nm³` resist volume, computing quantum yield (`Φ`), outgassing ratios (`butane : butene : octane`), gelation threshold, and synthetic Line-Edge Roughness (LER) / micro-bridge counts.
7. **Bayesian Lab Calibration (`core/calibration.py`)**: Assimilates 5–8 experimental datapoints to fit systematic DFT/process offsets (`Δ`-learning) with posterior uncertainty bounds.

## Quickstart (Local CPU Smoke Mode)

```bash
cd /home/antigravity/qmmm-formulation-engine
.venv/bin/pytest -v
.venv/bin/python scripts/run_benchmark.py --config configs/busn12_euv.yaml --mode smoke
```

## GPU Production Mode (A100 / H100)

Install the `gpu` extras (`gpu4pyscf`, `mace-torch`, `numba`) and run batch QM/MM data generation:

```bash
python scripts/generate_training_data.py --config configs/busn12_euv.yaml --n-snapshots 100
```
