# Run 5: Fab Qualification & Process-Window KMC Summary

**Runtime:** `346.6s` (16 CPUs) | **Optical Model:** Rayleigh NA/defocus MTF (`0.33 Low-NA` NXE & `0.55 High-NA` EXE; PROLITH/Sentaurus 2D aerial import ready) + quenched amorphous pocket heterogeneity (`σ_cage = σ_arm / √12`).
**Open-Frame Blanket Flood (`BuSn₁₂`):** $E_0 = 24.39\text{ mJ/cm}^2$, true contrast slope $\gamma = 0.9$.

## 1. Smallest Defect-Free Resolvable Pitch (`BuSn₁₂`)
- **Lines (0.33 NA → 0.55 High-NA):** **`12.0 nm HP`** → **`8.0 nm HP`**
- **Contact Holes (0.33 NA → 0.55 High-NA):** **`36.0 nm pitch`** → **`24.0 nm pitch`**

### Line/Space Pitch Scaling (`BuSn₁₂`)
| NA | Half-Pitch (nm) | $E_{\text{size}}$ (mJ/cm²) | ASML WPH | CD (nm) | 3σ LER (nm) | 3σ LWR (nm) | Defect-Free ±10% CD |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.33 | 16 | 29.03 | 198.2 | 15.43 | 5.23 | 7.88 | PASS |
| 0.33 | 14 | 27.5 | 202.2 | 14.40 | 4.44 | 6.23 | PASS |
| 0.33 | 12 | 29.23 | 197.6 | 11.25 | 6.13 | 8.82 | PASS |
| 0.33 | 10 | 31.58 | 191.7 | 10.22 | 7.20 | 10.61 | FAIL (defects/CD) |
| 0.33 | 8 | 34.45 | 184.9 | 8.67 | 6.07 | 6.61 | FAIL (defects/CD) |
| 0.55 | 16 | 28.33 | 163.1 | 15.85 | 5.15 | 7.30 | PASS |
| 0.55 | 14 | 27.9 | 164.2 | 14.06 | 4.84 | 6.71 | PASS |
| 0.55 | 12 | 27.52 | 165.1 | 12.30 | 4.04 | 5.44 | PASS |
| 0.55 | 10 | 27.91 | 164.1 | 10.03 | 3.50 | 5.35 | PASS |
| 0.55 | 8 | 27.05 | 166.2 | 8.40 | 4.14 | 5.97 | PASS |

### 2D Contact-Hole Pitch Scaling (`BuSn₁₂`, 4×4 Periodic Array)
| NA | Hole Pitch (nm) | Nominal CD (nm) | $E_{\text{size}}$ (mJ/cm²) | Hole CD (nm) | 3σ LCDU (nm) | Missing / Merged | Defect-Free ±10% CD |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.33 | 36 | 18 | 23.94 | 17.94 | 3.03 | 0 / 0 | PASS |
| 0.33 | 32 | 16 | 22.66 | 14.35 | 3.73 | 0 / 0 | FAIL |
| 0.33 | 28 | 14 | 22.0 | 11.53 | 4.25 | 1 / 0 | FAIL |
| 0.33 | 24 | 12 | 20.35 | 12.42 | 6.22 | 0 / 1 | FAIL |
| 0.55 | 36 | 18 | 25.49 | 18.96 | 2.00 | 0 / 0 | PASS |
| 0.55 | 32 | 16 | 24.41 | 16.25 | 2.79 | 0 / 0 | PASS |
| 0.55 | 28 | 14 | 23.74 | 13.76 | 2.77 | 0 / 0 | PASS |
| 0.55 | 24 | 12 | 24.0 | 12.00 | 2.98 | 0 / 0 | PASS |

## 2. 2D Bossung Focus-Exposure Process Window (`BuSn₁₂`)
| Node / Tool | $E_{\text{size}}$ (mJ/cm²) | ASML WPH | Best-Focus EL% | DoF at EL ≥ 5% (nm) | Best-Focus 3σ LER (nm) | Defect-Free Window Pts |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 14 nm HP (0.33 Low-NA NXE) | 28.62 | 199.2 | **10.5%** | **45.0 nm** | 5.04 | 6/81 |
| 10 nm HP (0.55 High-NA EXE) | 28.31 | 163.2 | **10.6%** | **7.5 nm** | 3.96 | 2/81 |

## 3. Ligand Fab Qualification Scorecard (`14 nm HP 0.33 NA`, `10 nm HP 0.55 NA`, `32 nm Contacts`)
| Ligand | $E_{\text{size}}$ 14 nm (mJ/cm²) | NXE WPH (0.33 NA) | 3σ LER (nm) | 3σ LWR (nm) | $E_{\text{size}}$ 10 nm High-NA | EXE WPH (0.55 NA) | 3σ LCDU (32 nm CH, nm) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `i_propyl` | 20.28 | 224.1 | 4.37 | 6.61 | 20.65 | 183.6 | 3.83 |
| `t_butyl` | 22.27 | 217.6 | 5.15 | 8.22 | 20.62 | 183.7 | 4.41 |
| `n_butyl` | 28.17 | 200.4 | 5.16 | 7.15 | 27.56 | 165.0 | 4.24 |
| `phenyl` | 43.78 | 165.8 | 4.87 | 6.89 | 43.29 | 134.1 | 3.09 |
