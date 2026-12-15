# Detailed Implementation Report: `qmmm-formulation-engine`

**Repository Path:** `/home/antigravity/qmmm-formulation-engine`  
**Total Code Written:** ~1,695 lines across 14 Python modules/scripts/tests + 2 YAML configs + `pyproject.toml`  
**Verification Status:** `8 / 8` unit tests passing (`pytest -v`) and end-to-end CPU smoke pipeline passing (`scripts/run_benchmark.py --mode smoke`).

---

## 1. Honest Status Check: What Is Done vs. What Still Needs Compute/Development

Before diving into module details, here is an exact boundary between what is **fully implemented and running today** versus what **remains for the GPU data-generation & tuning phase**:

| Component | Status | What Actually Runs Today | What Still Needs to Be Built / Run Next |
| :--- | :--- | :--- | :--- |
| **Repo, Configs & Env** | **Done** | Editable Python 3.12 `.venv` (`numpy`, `scipy`, `ase`, `pyscf`, `rdkit`, `yaml`, `pytest`), typed YAML configs for EUV (`BuSn12`) and CMP (`Cu/Ta`). | Install CUDA extras (`gpu4pyscf-cuda12x`, `mace-torch`, `numba`) on an A100/H100 node. |
| **Molecular & Film Builder** | **Done** | Builds full 192-atom `[(BuSn)12O14(OH)6](OH)2` cages + arbitrary SMILES molecules (`RDKit` ETKDGv3/UFF) and packs density-matched periodic amorphous boxes (`1.85 g/cm^3`) with ambient `H2O`/`CO2`. | Run full `MACE` NPT/NVT thermal annealing (currently uses fast `AnalyticalRepulsionCalculator` + `FIRE` on CPU). |
| **Trigger Modules** | **Done (EUV)** / **Stub (CMP)** | `EUVCascadeTrigger` samples 92 eV Beer-Lambert + NILS aerial image absorption and propagates 1–92 eV primary/Auger/secondary electrons via an energy-dependent IMFP cascade. `CMPElectrochemTrigger` provides the Track 2 interface stub. | Tune EUV IMFP/stopping-power curve against experimental `BuSn12` electron-yield curves; implement CMP slab/tip builder. |
| **Electrostatic QM/MM Oracle** | **Done (Single-Point / IP-EA)** | Real `PySCF` RKS/UKS/HF + `def2-ECP` for `Sn` + whole-cluster minimum-image partitioning + **native PySCF Gaussian-blurred MM charges** (`radii=0.85 A`) + Newton SCF fallback. Verified on CPU with `C[Sn](O)(O)O` embedded in a packed `BuSn12` film. | Add **constrained `Sn–C` bond dissociation scans / NEB reaction barriers** and run full 192-atom `BuSn12` cages on `gpu4pyscf` (too slow for 2-CPU VM). |
| **Active Learning Exporter** | **Done (Interface)** | Computes committee force variance, detects uncertainty triggers, and writes labeled snapshots to `extxyz` + `jsonl`. | Hook into `MACE` fine-tuning training loop after generating 100–500 GPU QM/MM frames. |
| **3D KMC Percolation Engine** | **Done (Engine)** | Full 3D cage lattice (`20x20x20 nm^3`), photon-to-cage mapping, multinomial outgassing, `H2O`/`CO2`-assisted PEB cross-linking, `scipy.sparse.csgraph` percolation, LER, and micro-bridge/break metrics. | Currently uses **physically motivated prior `ReactionRates`** (not yet dynamically populated from QM/MM `Sn–C` cleavage barriers). |
| **Bayesian Lab Calibrator** | **Done** | Exact Bayesian ridge `Delta-ML` posterior fitting + predictive `mean ± std` uncertainty intervals. | Fit against real experimental dose-to-gel / outgassing tables or partner blind-test data. |

---

## 2. End-to-End Architecture & Dataflow

```text
  configs/busn12_euv.yaml
           │
           ▼
  [1. Film Builder]  build_busn12_cluster() + pack_amorphous_film()
           │         ─► Periodic ASE Atoms (1.85 g/cm³), cluster_ids, chemical roles
           ▼
  [2. Trigger Pack]  EUVCascadeTrigger.sample_events()
           │         ─► TriggerEvent list (hole_ionization, dea_electron_attachment)
           ▼
  [3. QM/MM Oracle]  partition_qmmm_region() ─► QMMMOracle.evaluate_embedded()
           │         ─► Vacuum vs. Gaussian-blurred MM field (PySCF / GPU4PySCF)
           ├──────────────────────┐
           ▼                      ▼
  [4a. ActiveLearner]    [4b. StochasticKMC]
    extxyz + jsonl         20×20×20 nm³ lattice + PEB connected components
    training shards        ─► Φ, Outgassing, Gel Fraction, LER, Microbridges
                                  │
                                  ▼
                         [5. BayesianProcessCalibrator] + [score_busn12_validation()]
                           Assimilates 5–8 lab points ─► Calibrated Mean ± Std
```

---

## 3. Detailed Module-by-Module Breakdown

### 3.1 Typed Configuration (`src/qmmm_engine/config.py`, `configs/`)
* **Files:** [`config.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/config.py), [`busn12_euv.yaml`](file:///home/antigravity/qmmm-formulation-engine/configs/busn12_euv.yaml), [`cmp_cu_bta.yaml`](file:///home/antigravity/qmmm-formulation-engine/configs/cmp_cu_bta.yaml).
* **Implementation:** Dataclass hierarchy (`SystemConfig`, `QMOracleConfig`, `MLIPSurrogateConfig`, `EUVTriggerConfig`, `KMCConfig`, `EngineConfig`) loaded cleanly via [`load_config`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/config.py#L72-L88).
* **Key parameters captured:** target film density (`1.85 g/cm³`), ambient `H₂O`/`CO₂` fractions (`0.05`/`0.02`), QM radius (`7.5 Å`), MM cutoff (`18.0 Å`), Gaussian MM charge blur radius (`0.85 Å`), EUV dose (`30.0 mJ/cm²`), half-pitch (`14.0 nm`), and NILS (`2.4`).

---

### 3.2 Cluster Geometry & Amorphous Film Builder (`src/qmmm_engine/core/film_builder.py`)
* **Files:** [`film_builder.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/film_builder.py).
* **What it builds:**
  1. [`build_busn12_cluster`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/film_builder.py#L51-L133): Programmatically constructs the `[(BuSn)₁₂O₁₄(OH)₆](OH)₂` football cage without needing external `.xyz` downloads:
     * **12 Sn atoms** in a `3-6-3` symmetry shell (top 3-ring at `z = +2.35 Å`, staggered equatorial 6-ring at `r = 3.15 Å`, bottom 3-ring at `z = -2.35 Å`).
     * **20 bridging oxygens** placed along the 20 shortest `Sn–Sn` edges (`< 3.95 Å`), with 14 `μ-O` oxo bridges and 6 `μ-OH` hydroxo bridges.
     * **12 outward n-butyl chains** (`Sn–C₁ = 2.14 Å`, zig-zag tetrahedral `C–C` backbone, `C–H = 1.09 Å`).
     * **2 axial `OH⁻` counterions** at `z = ±4.45 Å` (optional toggle).
     * Total stoichiometry per cluster: **12 Sn, 48 C, 22 O, 116 H** (verified collision-free > `0.85 Å`).
  2. [`build_molecule_from_smiles`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/film_builder.py#L25-L48): Uses RDKit `ETKDGv3` conformer embedding + `UFFOptimizeMolecule` to convert any SMILES string (e.g., `O` for water, `O=C=O` for CO₂, `c1ccc2[nH]nnc2c1` for CMP inhibitor BTA) into centered `ASE` coordinates.
  3. [`pack_amorphous_film`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/film_builder.py#L152-L240): Computes exact periodic cubic box dimensions from total molecular mass and `target_density_g_cm3`, places `n_cages` on a jittered grid with random `SO(3)` rotations (via QR decomposition), inserts interstitial `H₂O`/`CO₂`, wraps coordinates under PBC, and returns an [`AmorphousFilm`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/film_builder.py#L14-L22) tracking per-atom `cluster_ids` and chemical `roles`.

---

### 3.3 MM Potentials & Partial Charge Estimation (`src/qmmm_engine/core/potentials.py`)
* **Files:** [`potentials.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/potentials.py).
* **Implementation:**
  * [`estimate_mm_charges`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/potentials.py#L26-L40): Assigns role-aware partial charges (`core_sn: +0.85`, `core_o: -0.68`, `counterion_O: -0.95`, `h2o_O: -0.82`, etc.) and enforces strict net charge neutrality across the bath so finite MM shells do not inject artificial monopole shifts into QM vertical IPs/EAs.
  * [`AnalyticalRepulsionCalculator`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/potentials.py#L49-L89): Vectorized minimum-image soft-core repulsive potential (`0.5 * k * (2.2 - r)²` for `r < 2.2 Å`) allowing instant CPU-side steric clash relaxation (`ASE FIRE`) when `mace-torch` is not installed.
  * [`SurrogatePotential`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/potentials.py#L99-L118): Automatically loads `MACECalculator` (`mace_mp`) when `mace-torch` is present on GPU nodes, falling back seamlessly to `AnalyticalRepulsionCalculator` on CPU.

---

### 3.4 Swappable Domain Triggers (`src/qmmm_engine/triggers/`)
* **Files:** [`base.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/triggers/base.py), [`euv_cascade.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/triggers/euv_cascade.py), [`cmp_electrochem.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/triggers/cmp_electrochem.py).
* **`EUVCascadeTrigger` physics:**
  1. Converts macroscopic EUV dose (`mJ/cm²`) to 92 eV photon counts (`E_photon = 92 * 1.602e-19 J`) and samples absorbed photons using `1 - exp(-alpha * L_z)` (`alpha = 0.015 nm⁻¹`).
  2. Samples lateral `x` positions by rejection sampling against a NILS-controlled line/space aerial image `I(x) = 0.5 * (1 + contrast * cos(2πx / pitch))` and depth `z` via Beer-Lambert attenuation.
  3. At each absorption site, creates a primary `hole_ionization` event (`charge_delta=+1`), launches a ~67 eV primary photoelectron (plus a 75%-probability 22–38 eV Auger electron), and propagates each electron along a stochastic 3D inelastic cascade with energy-dependent IMFP `λ(E)`.
  4. Each inelastic collision (`ΔE ~ 8.5–16 eV`) above threshold spawns a secondary electron + `hole_ionization` event until energy drops below `1.5 eV`, where it terminates as a `dea_electron_attachment` (`charge_delta=-1`) event.
* **`CMPElectrochemTrigger` stub:** Generates `asperity_shear` events carrying log-normal GPa contact stresses and applied electrode potential (`V_SHE`) on the exact same [`TriggerProtocol`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/triggers/base.py#L24-L34) interface.

---

### 3.5 Electrostatic-Embedding QM/MM Oracle (`src/qmmm_engine/core/qmmm_oracle.py`)
* **Files:** [`qmmm_oracle.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/qmmm_oracle.py).
* **Core engineering details:**
  1. [`partition_qmmm_region`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/qmmm_oracle.py#L41-L108):
     * Wraps periodic coordinates around the trigger center using minimum-image displacement.
     * **Whole-cluster inclusion rule:** Never slices a covalent `Sn–O` or `C–C` bond—any tin-oxo cage with an atom inside `qm_radius_angstrom` is included whole in the QM region (plus nearby interstitial `H₂O`/`CO₂` inside `4.5 Å`).
     * Surrounding atoms up to `mm_cutoff_angstrom` form the MM electrostatic bath, neutralized to zero net shell charge and assigned Gaussian radii `mm_charge_blur_angstrom = 0.85 Å`.
  2. [`QMMMOracle`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/qmmm_oracle.py#L111-L246):
     * Automatically assigns `def2-ECP` effective core potentials to heavy elements (`Sn`, `Hf`, `Zr`, `Ta`, `Ru`, `Mo`, `In`, `Sb`) when `def2-*` basis sets are used.
     * Supports `RKS`/`UKS` (`PBE0`, `wB97X-D`, `PBE`) and `RHF`/`UHF`, calling `.to_gpu()` automatically when `backend="gpu4pyscf"` is available.
     * Uses **`pyscf.qmmm.mm_charge(..., radii=..., unit="Angstrom")`** so MM charges are analytically smeared as Gaussians rather than bare `1/r` singularities (preventing artificial electron spill-out onto nearby MM cations).
     * Includes automatic **second-order Newton SCF fallback** (`mf.newton()`) if DIIS fails to converge.
     * Runs **both vacuum and embedded QM/MM** on every query to compute the exact condensed-phase shift `env_shift_ev`, plus [`compute_vertical_ip_ea`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/qmmm_oracle.py#L228-L246) (`VIP` and `VEA` in vacuum vs. film).

---

### 3.6 Active Learner, 3D KMC, Calibration & Benchmarks
* **Active Learner ([`active_learner.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/active_learner.py)):** Computes max per-atom force variance across an MLIP committee (`should_query_qmmm`) and logs high-uncertainty snapshots into `extxyz` trajectories + `jsonl` metadata shards.
* **3D KMC Percolation ([`kmc_engine.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/kmc_engine.py)):** Builds a `20 × 20 × 20 nm³` cage network (~5,000+ cages), maps `TriggerEvent`s to nearest cages, samples primary + thermal `Sn–C` cleavage, samples multinomial volatile outgassing (`butane`, `butene`, `octane`), runs PEB cross-linking enhanced by ambient `H₂O`/`CO₂`, extracts insoluble gel networks (`≥ 8` connected cages via `scipy.sparse.csgraph.connected_components`), and computes `line_edge_roughness_3sigma_nm`, `microbridge_count`, and `broken_line_count`.
* **Bayesian Calibration ([`calibration.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/core/calibration.py)):** Closed-form Bayesian ridge regression (`BayesianProcessCalibrator`) centered on an identity prior (`w0=0, w1=1`), updating weights with 5–8 partner lab datapoints to return calibrated `mean` and epistemic+aleatoric `std`.
* **Benchmark Scorecard ([`busn12.py`](file:///home/antigravity/qmmm-formulation-engine/src/qmmm_engine/benchmarks/busn12.py)):** Evaluates simulated results against ARCNL/PSI/LBNL `BuSn₁₂` experimental targets (`Φ ≈ 5.0`, `~18%` butyl-loss gelation threshold, `butane > butene > octane` outgassing).

---

## 4. Verified Test & Smoke Benchmark Outputs

### 4.1 Unit Tests (`pytest -v`)
All **8/8 tests** passed in `23.35s`:
1. `test_busn12_cluster_stoichiometry_and_geometry` — verifies `Sn=12, C=48, O=22`, role alignment, and no atomic overlaps `< 0.85 Å`.
2. `test_smiles_builder_works_for_cmp_and_ambient` — verifies `RDKit` 3D generation for `BTA` and `H₂O`.
3. `test_pack_amorphous_film_density_and_charges` — verifies `1.85 g/cm³` periodic box packing, strict charge neutrality (`< 1e-8 e`), and finite steric calculator energy.
4. `test_qmmm_partition_preserves_whole_clusters` — verifies whole-cluster QM boundary selection, neutralized MM bath, and `0.85 Å` Gaussian radii.
5. `test_pyscf_gaussian_blurred_qmmm_runs_and_shifts_energy` — verifies real `PySCF` SCF convergence and non-zero electrostatic field shift.
6. `test_euv_trigger_and_kmc_monotonic_gelation` — verifies monotonic dose response, realistic `Φ` range, and outgassing ordering.
7. `test_cmp_trigger_stub` — verifies Track 2 CMP trigger event generation.
8. `test_active_learner_and_bayesian_calibration` — verifies force-uncertainty flagging, `extxyz`/`jsonl` export, and Bayesian posterior prediction/uncertainty growth out-of-sample.

### 4.2 End-to-End Smoke Run (`scripts/run_benchmark.py --mode smoke`)
Saved in [`busn12_open_benchmark_smoke_summary.json`](file:///home/antigravity/qmmm-formulation-engine/artifacts/busn12_open_benchmark_smoke_summary.json):
* **Film:** 8-cage `BuSn₁₂` amorphous box (`1,584` atoms, `1.85 g/cm³`).
* **Real PySCF QM/MM (`C[Sn](O)(O)O` embedded in film charges, `HF/def2-SVP` + `def2-ECP`):**
  * `VIP`: `10.36 eV` (vacuum) &rarr; `11.98 eV` (film) (`+1.62 eV` shift)
  * `VEA`: `-2.19 eV` (vacuum) &rarr; `-0.59 eV` (film) (`+1.60 eV` stabilization of electron capture!)
* **3D KMC (prior `ReactionRates`):**
  * `quantum_yield_pred = 6.608` (vs. `5.0` target — note `quantum_yield_pass: false` because rate priors have not yet been replaced by GPU QM/MM barrier scans)
  * `outgassing_fractions`: `butane: 0.56`, `butene: 0.28`, `octane: 0.16`
  * `gel_fraction`: rises from `0.3063` (15 mJ/cm²) to `0.7144` (45 mJ/cm²); at 45 mJ/cm² the 20 nm box is saturated past `34.8%` butyl loss, yielding `ler_3sigma_nm = 0.0` at full saturation.
* **Bayesian Calibration:** Predicted `[30.86 ± 0.25, 54.25 ± 0.30]` on unseen doses.

---

## 5. Exact Next Engineering Tasks (Before Heavy GPU Runs)

1. **Add Barrier & Reaction-Rate Extractor to `QMMMOracle`:** Implement constrained `Sn–C` stretch / relaxed bond-dissociation scan and radical H-abstraction transition-state estimation (`eyring` / Marcus-like rate conversion) so `ReactionRates` in KMC comes directly from QM/MM calculations rather than priors.
2. **Add Real `MACE` Committee Training Script:** Pair [`generate_training_data.py`](file:///home/antigravity/qmmm-formulation-engine/scripts/generate_training_data.py) with `mace_run_train` to fine-tune a 4-model committee on `artifacts/training_data/qmmm_training_frames.extxyz`.
3. **Add Dose-Sweep & Percolation Curve Runner:** Sweep doses `5 → 50 mJ/cm²` in `run_benchmark.py` to locate the exact **~18% butyl-loss gelation cliff** and evaluate LER inside the active patterning dose window (rather than single high/low saturation endpoints).
4. **Full-Cage GPU Validation (`Gate 1`):** Run `run_benchmark.py --mode production` on a CUDA A100/H100 node with `gpu4pyscf` (`PBE0-D3BJ/def2-TZVP`) on whole 192-atom `BuSn₁₂` clusters.
