# Run 1: GPU4PySCF vs. CPU PySCF Parity Verification (`PBE0/def2-svp`)

## Verification Summary
- **CPU Reference Job:** `17177229` (`cpu-small`, 16 CPUs, `--account=gts-amedford6 --qos=embers`, wall time `00:04:30`, `173.5s` compute) — [`ligand_screening_pbe0_def2svp.json`](./ligand_screening_pbe0_def2svp.json)
- **GPU Verification Job:** `17190669` (`gpu-h100`, NVIDIA H100 80GB HBM3, `--account=gts-amedford6 --qos=embers`, wall time `00:14:10`, `727.1s` compute) — [`ligand_screening_pbe0_def2svp_gpu.json`](./ligand_screening_pbe0_def2svp_gpu.json)
- **Method:** `PBE0/def2-svp` (`def2-ECP` on Sn), `602` Gaussian-blurred MM charges (`r = 0.85 Å`) via `QMMMOracle._attach_mm_charges` (`_gaussian_energy_nuc` patch for `gpu4pyscf`)
- **Result:** **PASS — `0.0000 eV` maximum absolute deviation** across all VIP, VEA, vacuum, and solid-film QM/MM DEA barriers (target `< 0.001 eV`).

## Exact Parity Table

| Candidate | Metric | CPU `pyscf` (eV) | H100 `gpu4pyscf` (eV) | \|Δ\| (eV) |
| :--- | :--- | :---: | :---: | :---: |
| `methyl_sn` | VIP (vac / film) | `10.201 / 11.256` | `10.201 / 11.256` | `0.000` |
| `methyl_sn` | VEA (vac / film) | `-0.981 / +0.107` | `-0.981 / +0.107` | `0.000` |
| `methyl_sn` | DEA barrier (vac / film) | `0.5631 / 0.3465` | `0.5631 / 0.3465` | `0.0000` |
| `allyl_sn` | VIP (vac / film) | `9.003 / 10.159` | `9.003 / 10.159` | `0.000` |
| `allyl_sn` | VEA (vac / film) | `-0.690 / +0.657` | `-0.690 / +0.657` | `0.000` |
| `allyl_sn` | DEA barrier (vac / film) | `0.3400 / 0.4077` | `0.3400 / 0.4077` | `0.0000` |
| `ethyl_sn` | VIP (vac / film) | `9.695 / 10.997` | `9.695 / 10.997` | `0.000` |
| `ethyl_sn` | VEA (vac / film) | `-0.852 / +0.499` | `-0.852 / +0.499` | `0.000` |
| `ethyl_sn` | DEA barrier (vac / film) | `0.4655 / 0.5515` | `0.4655 / 0.5515` | `0.0000` |

## Hardware Performance Takeaway
- For small 11–17 atom Sn-fragment proxies without RI-DF, 16 CPU cores (`173.5s`) outperform a single H100 (`727.1s`) due to GPU kernel-launch overhead and missing `cutensor`.
- Avoid 1:32 / 1:64 FP64 GPUs (`gpu-rtx6000`, `gpu-l40s`) for hybrid DFT; restrict `gpu4pyscf` jobs strictly to full-FP64 datacenter GPUs (`gpu-h100,gpu-h200,gpu-a100,gpu-v100`) and reserve GPUs for full ~200-atom `BuSn12` cages (Run 3).
