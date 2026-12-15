# PBE0/def2-svp Solid-Film QM/MM Ligand Screening Summary

## Run Metadata
- **Cluster / Queue:** PACE Phoenix (`cpu-small`, `--account=gts-amedford6 --qos=embers`)
- **SLURM Job ID:** `17177229` (`qmmm-pbe0-cpu`)
- **Resources:** 16 CPUs, 32 GB RAM requested (`1.8 GB` peak RAM used)
- **Wall Time:** `00:04:30` (`173.5s` Python/PySCF compute time)
- **Level of Theory:** `PBE0/def2-svp` (`def2-ECP` on Sn), `backend=pyscf`
- **MM Bath:** `602` neutralized point charges from an 8-cage `[(BuSn)12O14(OH)6](OH)2` amorphous film (`1.85 g/cm³`, cutoff `14.0 Å`), Gaussian-blurred (`r = 0.85 Å`)
- **Raw Data:** [`artifacts/ligand_screening_pbe0_def2svp.json`](./ligand_screening_pbe0_def2svp.json)

## Screening Results

| Candidate | SMILES | VIP vac → film (eV) | VEA vac → film (eV) | DEA barrier vac → film (eV) | Env ΔE shift (eV) | Compute Time |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `methyl_sn` | `C[Sn](O)(O)O` | `10.201 → 11.256` | `-0.981 → +0.107` | `0.5631 → 0.3465` | `-0.2167` | `43.3s` |
| `allyl_sn` | `C=CC[Sn](O)(O)O` | `9.003 → 10.159` | `-0.690 → +0.657` | `0.3400 → 0.4077` | `+0.0677` | `72.0s` |
| `ethyl_sn` | `CC[Sn](O)(O)O` | `9.695 → 10.997` | `-0.852 → +0.499` | `0.4655 → 0.5515` | `+0.0861` | `58.2s` |

*(Sorted by condensed-phase DEA Sn–C cleavage barrier `dea_barrier_qmmm_ev`, lowest first; stretch grid `Δr = 0.0, 0.8, 1.8 Å` on the `[M]⁻` doublet anion.)*

## Key Observations
1. **Strong Condensed-Phase Electron-Capture Stabilization (`+1.09` to `+1.35 eV`):** All three Sn(IV) analogs have negative vacuum VEA (`-0.98` to `-0.69 eV`), but the solid-film electrostatic field shifts all three into positive bound VEAs (`+0.11` to `+0.66 eV`), with `allyl_sn` showing the strongest electron affinity (`+0.657 eV`).
2. **Environment-Driven Cleavage Shift:** In vacuum, `allyl_sn` has the lowest DEA `Sn–C` cleavage barrier (`0.340 eV` < `ethyl_sn` `0.466 eV` < `methyl_sn` `0.563 eV`). Inside this single amorphous pocket (`cage_centers_angstrom[0]`), the local electrostatic field stabilizes `methyl_sn` cleavage by `-0.217 eV` (`0.563 → 0.347 eV`) while slightly raising `allyl_sn` (`+0.068 eV`) and `ethyl_sn` (`+0.086 eV`).
3. **Next Steps:** Ensemble-average across 15–20 amorphous pockets (Phase 1), expand the ligand library (`n-butyl`, `isopropyl`, `tert-butyl`, fluorinated analogs), and run full-cage `BuSn12` Gate 0/1 energetics.
