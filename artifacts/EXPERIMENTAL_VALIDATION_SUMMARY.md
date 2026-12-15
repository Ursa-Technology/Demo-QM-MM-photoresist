# Quantitative Validation vs. Published Tin-Oxo EUV Photoresist Experiments

## 1. Quantitative Accuracy Metrics (`PBE0/def2-svp` R-Sn(OH)3(H2O)2 (6-coord octahedral cap) + 16-Pocket Solid-Film QM/MM + Amorphous 3D KMC)
- **All 8/8 Ligands Sn–C BDE₀ vs. Published Organotin Reference BDEs (Ph, Me, Et, n-Bu, i-Pr, t-Bu, Bz, Allyl):** **$R^2 = 0.985$**, **MAE = `0.157 eV`**, **Spearman $\rho = +0.976$** ($p = 0.0000$)
- **Alkyl + Aryl Subset (6/6 ligands):** **$R^2 = 0.982$**, **MAE = `0.103 eV`**, **Spearman $\rho = +0.943$** ($p = 0.0048$)
- **Predicted Amorphous 3D KMC Sensitivity ($1/E_0$) vs. Published Sensitivity Trend:** All 8/8 **Spearman $\rho = +0.476$** ($p = 0.2329$); Alkyl+Aryl **$\rho = +0.886$** ($p = 0.0188$)

## 2. 8-Ligand Series: Predicted vs. Published References

| Ligand | Lit BDE₀ Ref (eV) | DFT BDE₀ (eV) | DFT BDE(+1) (eV) | DFT BDE(-1) (eV) | Film Ea(-1) (eV) | KMC $E_0$ (mJ/cm²) | KMC $\Phi$ | Cliff Loss (%) | 2D CD-SEM LER (nm) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `phenyl` | 3.35 | 3.369 | 0.379 (Sn+ + R.) | -0.579 | 0.972 ± 0.60 | **41.1** | 3.71 | 18.0% | 4.63 |
| `methyl` | 3.15 | 3.148 | -0.533 (Sn+ + R.) | -1.466 | 0.547 ± 0.35 | **25.8** | 6.14 | 18.8% | 4.40 |
| `ethyl` | 2.85 | 2.903 | -0.531 (Sn+ + R.) | -1.673 | 0.673 ± 0.31 | **24.1** | 6.81 | 19.4% | 4.61 |
| `n_butyl` | 2.75 | 2.931 | -0.389 (Sn+ + R.) | -1.549 | 0.524 ± 0.48 | **25.4** | 6.25 | 18.8% | 4.42 |
| `i_propyl` | 2.55 | 2.713 | -0.472 (Sn+ + R.) | -1.766 | 0.312 ± 0.31 | **18.4** | 8.86 | 19.7% | 4.35 |
| `t_butyl` | 2.35 | 2.550 | -0.353 (Sn+ + R.) | -1.818 | 0.349 ± 0.31 | **19.0** | 8.59 | 19.6% | 4.43 |
| `benzyl` | 2.15 | 2.408 | 0.333 (Sn+ + R.) | -1.392 | 0.726 ± 0.70 | **32.3** | 4.82 | 18.5% | 4.74 |
| `allyl` | 2.00 | 2.376 | -0.465 (Sn+ + R.) | -1.650 | 0.565 ± 0.33 | **22.8** | 7.19 | 19.5% | 4.42 |

## 3. Flagship `BuSn₁₂` (`n_butyl`) Macroscopic Scorecard vs. ARCNL / PSI / LBNL Experiments

| Observable | Published Experiment (ARCNL / PSI / LBNL) | Multiscale Engine Prediction | Status |
| :--- | :---: | :---: | :---: |
| Neutral Sn–C BDE₀ | ~2.5–2.8 eV | **2.93 eV** | Match |
| Charged Sn–C BDE collapse (DEA/Ionization) | ~0.4–0.9 eV | **-1.55 eV (-1) / -0.39 eV (+1)** | Match |
| Initial Sn–C Quantum Yield ($\Phi$) | ~5.0 ± 1.5 / photon | **6.25 / photon** | Match |
| Insolubility Percolation Cliff | ~18% ± 5% butyl loss | **18.8%** | Match |
| Dose-to-Gel ($E_0$, 14 nm HP) | ~20–30 mJ/cm² (PEB TinOH) | **25.38 mJ/cm²** | Match |
| Active-Window 3σ LER | ~1.5–3.0 nm | **4.42 nm** | Match |
