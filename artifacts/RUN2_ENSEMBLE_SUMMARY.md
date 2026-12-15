# Run 2: Multi-Pocket Solid-Film QM/MM Ensemble Screening Summary

| Ligand | Exp Rank (1=low, 8=high) | BDE₀ (eV) | BDE(+1) (eV) | BDE(-1) (eV) | VEA film (eV) | Ea(+1) film (eV) | Ea(-1) film (eV) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `phenyl` | 1 | 3.237 | 2.458 | 1.151 | +2.727 ± 1.269 | 1.847 ± 0.781 | 0.972 ± 0.596 |
| `methyl` | 2 | 3.265 | 1.915 | 0.831 | +2.218 ± 1.343 | 1.572 ± 0.222 | 0.547 ± 0.347 |
| `ethyl` | 3 | 2.857 | 2.013 | 0.552 | +2.459 ± 1.284 | 1.115 ± 0.456 | 0.673 ± 0.314 |
| `n_butyl` | 4 | 3.032 | 2.314 | 0.653 | +2.224 ± 1.501 | 1.636 ± 0.346 | 0.524 ± 0.485 |
| `i_propyl` | 5 | 2.691 | 2.027 | 0.421 | +2.273 ± 1.407 | 1.117 ± 0.469 | 0.312 ± 0.305 |
| `benzyl` | 6 | 3.221 | 3.544 | 1.270 | +2.619 ± 1.400 | 2.010 ± 0.791 | 0.726 ± 0.698 |
| `t_butyl` | 7 | 2.618 | 1.613 | 0.382 | +2.396 ± 1.393 | 1.198 ± 0.484 | 0.349 ± 0.306 |
| `allyl` | 8 | 3.079 | 2.928 | 0.936 | +2.622 ± 1.268 | 1.337 ± 0.570 | 0.565 ± 0.330 |

## Rank Correlations vs. Published Experimental EUV Sensitivity

- **bde_neutral_vs_exp_rank**: Spearman ρ = `+0.500` (p = `0.2070`)
- **bde_hole_vs_exp_rank**: Spearman ρ = `-0.191` (p = `0.6514`)
- **bde_dea_vs_exp_rank**: Spearman ρ = `+0.167` (p = `0.6932`)
- **qmmm_hole_barrier_vs_exp_rank**: Spearman ρ = `+0.167` (p = `0.6932`)
- **qmmm_dea_barrier_vs_exp_rank**: Spearman ρ = `+0.357` (p = `0.3851`)
- **qmmm_min_barrier_vs_exp_rank**: Spearman ρ = `+0.357` (p = `0.3851`)
