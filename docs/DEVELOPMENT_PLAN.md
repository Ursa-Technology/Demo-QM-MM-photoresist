# Development Plan: Multiscale QM/MM Platform for EUV Photoresists

**Goal:** Build a physics-first, lab-calibratable simulation engine that predicts condensed-phase EUV photoresist chemistry from molecular structure—validated first on open-source **`BuSn₁₂`** (`[(BuSn)₁₂O₁₄(OH)₆](OH)₂`) data, then packaged for **2-week blind partner bake-offs** and extensible to **CMP slurries, Battery SEI, and PFAS destruction**.

**Philosophy:** Build slowly in **4 strict validation gates**. Never move to the next scale until the current scale reproduces known physics.

---

## 1. System Architecture & Tech Stack

```
[Inputs: Cluster SMILES, Counterion, H2O/CO2, T, Dose]
          │
          ▼
┌──────────────────────────────────────────────────────────┐
│  1. Amorphous Film Builder (RDKit + Packmol + ASE/MACE)  │  ~6,000 atoms (64–128 cages)
└─────────────────────────┬────────────────────────────────┘
                          ▼
┌──────────────────────────────────────────────────────────┐
│  2. Trigger Module (EUV: 92 eV → 1–20 eV e⁻ track)       │  Swappable Domain Pack
└─────────────────────────┬────────────────────────────────┘
                          ▼
┌──────────────────────────────────────────────────────────┐
│  3. Electrostatic QM/MM Oracle (GPU4PySCF + MACE/AIMNet2)│  ~250 QM atoms in damped MM bath
└─────────────────────────┬────────────────────────────────┘
                          ▼
┌──────────────────────────────────────────────────────────┐
│  4. Active-Learned MLIP + 3D KMC (20×20×20 nm³ box)      │  Φ, Outgassing, ~18% Gel Cliff, LER
└─────────────────────────┬────────────────────────────────┘
                          ▼
┌──────────────────────────────────────────────────────────┐
│  5. Bayesian Lab Calibration (PyMC / BoTorch)            │  Assimilates 5–8 partner lab points
└──────────────────────────────────────────────────────────┘
```

| Layer | Recommended Open-Source Stack | Why This Choice |
| :--- | :--- | :--- |
| **Geometry & Packing** | `RDKit`, `ASE`, `Packmol` | Programmatic cluster generation, counterion placement, amorphous density control |
| **MM / Foundation Bath** | `MACE` (`mace-torch`) + `AIMNet2` | Universal equivariant potentials + neural partial charges where classical FFs fail |
| **QM Core (GPU DFT)** | `PySCF` + `gpu4pyscf` (cross-check: `CP2K`) | 10–50× GPU speedup for hybrid DFT (`ωB97X-D` / `PBE0-D3`), native `pyscf.qmmm` hooks |
| **QM/MM Boundary Glue** | Custom Python (`qmmm_core`) | Gaussian-blurred MM charges (prevents electron spill-out) + Sn radical SCF recovery |
| **Kinetics & Mesoscale** | `Numba` / `Cython` 3D KMC + `PLUMED` | Fast stochastic photon-to-gelation simulation across `20×20×20 nm³` features |
| **Lab Calibration** | `PyMC` / `BoTorch` | Learns systematic DFT/process offsets from 5–8 experimental datapoints with error bars |

---

## 2. Phased Roadmap & Validation Gates

### Phase 0 — Repo Setup & Gas-Phase Sanity Benchmark *(Week 1)*
* **Deliverables:**
  * Initialize clean modular repo (`core/`, `triggers/euv/`, `kmc/`, `benchmarks/busn12/`).
  * Construct validated 3D geometries of `[(BuSn)₁₂O₁₄(OH)₆]²⁺` + counterions (`OH⁻`, `TsO⁻`, `CF₃SO₃⁻`).
  * Run baseline DFT (`PBE0-D3` / `ωB97X-D`) on **1 isolated cage** in 3 electronic states: neutral (`0`), photoionized (`+1`), and electron-attached (`-1`).
* **Compute:** Local CPU / 1× entry cloud GPU (< \$50).
* **Gate 0 (Pass Criterion):** Reproduce published ARCNL gas-phase trends: `Sn–C` bond dissociation energy drops dramatically upon ionization or dissociative electron attachment (DEA), matching reference literature within ~0.1–0.2 eV.

### Phase 1 — Amorphous Film + Electrostatic QM/MM Prototype *(Weeks 2–3)*
* **Deliverables:**
  * Pack **64–128 `BuSn₁₂` cages + counterions + trace `H₂O`/`CO₂`** to experimental density (~1.8–1.9 g/cm³) and thermally anneal via `MACE` MD.
  * Build the **Electrostatic-Embedding QM/MM wrapper**: QM zone = hit cage + 2–3 nearest neighbors + counterions (~200–300 atoms); MM zone = surrounding ~5,000 atoms with **Gaussian-damped point charges** (`AIMNet2` / Hirshfeld).
  * Sample 15–20 amorphous local pockets and compute condensed-phase `Sn–C` cleavage barriers and radical H-abstraction vs. recombination (`butane` vs. `octane`) barriers.
* **Compute:** 1× A100/H100 GPU (~ \$150–\$300).
* **Gate 1 (Pass Criterion — First Pitch Plot):** Quantify the **solid-film shift** (0.2–0.6 eV barrier & branching changes caused by counterion fields + cage packing vs. vacuum DFT). Produces our **first partner-ready comparison chart**.

### Phase 2 — Secondary-Electron Cascade & Active-Learned Rates *(Weeks 4–6)*
* **Deliverables:**
  * Implement the **EUV Trigger Module**: sample 92 eV photon absorption → inelastic electron stopping track (1–20 eV secondary electrons) → seed QM/MM ionization/DEA events along the track.
  * Compute reaction probabilities for primary `Sn–C` split, thermal secondary radical propagation, volatile outgassing (`butane : butene : octane`), and PEB cross-linking (`Sn–OH`, `Sn–O–Sn`, `Sn–OCO–Sn`).
  * Train an uncertainty-aware `MACE` committee surrogate on QM/MM snapshots so novel local distortions query QM/MM automatically.
* **Compute:** 2–4× A100/H100 GPUs (~ \$400–\$800).
* **Gate 2 (Pass Criterion):** Predicted **initial quantum yield lands near Φ ≈ 5** per absorbed photon and volatile outgassing product ordering matches ARCNL mass-spectrometry measurements **with zero wafer fitting**.

### Phase 3 — 3D KMC Percolation & Bayesian Lab Calibration *(Weeks 7–9)*
* **Deliverables:**
  * Build the **3D Kinetic Monte Carlo (KMC)** simulator on a `20 × 20 × 20 nm³` film with an optical aerial-image gradient (14 nm half-pitch line/space).
  * Compute macroscopic observables directly: **insolubility percolation threshold**, **dose-to-gel ($E_0$) / contrast ($\gamma$)**, **simulated XPS C 1s / Sn 3d shifts**, and **stochastic LER / micro-bridge probability**.
  * Add the **Bayesian / Δ-ML Calibration Module** so 5–8 experimental datapoints calibrate systematic offsets for any partner's bake/developer recipe.
* **Compute:** ~ \$300–\$500.
* **Gate 3 (Pass Criterion):** Reproduces the **~18% butyl-loss insolubility cliff** and correctly rank-orders counterion / ambient-humidity shifts on open data; runs 1 new candidate molecule end-to-end in **< 24 hours**.

### Phase 4 — Blind Bake-Off & Pilot Packaging *(Weeks 10–12)*
* **Deliverables:**
  * Clean `SMILES → Prediction Report` CLI/API with confidence intervals and PROLITH/TCAD parameter export.
  * Package **Domain Pack #2 stub (`triggers/cmp_electrochem/`)** proving multi-industry extensibility for CMP green-inhibitor screening.
* **Gate 4 (Commercial Milestone):** Execute a **2-week blind 6-molecule rank-order test** with a resist or CMP vendor → convert to **\$60k–\$120k Paid Pilot**.

---

## 3. Target Repository Layout

```text
qmmm-formulation-engine/
├── configs/                  # Molecule, DFT functional, and process YAML configs
├── core/
│   ├── film_builder.py       # RDKit + Packmol + MACE amorphous box annealing
│   ├── qmmm_oracle.py        # GPU4PySCF + Gaussian-damped MM electrostatic embedding
│   ├── active_learner.py     # Committee uncertainty sampling + surrogate updates
│   ├── kmc_engine.py         # 3D percolation, outgassing, and LER/defect simulator
│   └── calibration.py        # Bayesian Δ-ML experimental assimilation
├── triggers/
│   ├── euv_cascade.py        # Domain Pack 1: 92 eV → 1–20 eV electron track seeder
│   └── cmp_electrochem.py    # Domain Pack 2 (future): shear + voltage dissolution
├── benchmarks/
│   └── busn12/               # Reference geometries, ARCNL/LBNL targets, validation plots
└── scripts/
    └── run_benchmark.py      # End-to-end reproducible validation runner
```

---

## 4. Immediate Next Steps (Day 1 Start)

1. **Bootstrap `qmmm-formulation-engine/`** skeleton and verify Python/GPU package availability (`pyscf`, `ase`, `rdkit`, `mace-torch`, `numba`).
2. **Create `BuSn₁₂` reference structure** (`[(BuSn)₁₂O₁₄(OH)₆](OH)₂` coordinate builder + sanity geometry check).
3. **Run Gate 0 baseline**: validate neutral, `+1`, and `-1` `Sn–C` cleavage energetics on a single cage before scaling to the 64-cage solid film.
