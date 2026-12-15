#!/bin/bash
#SBATCH --job-name=qmmm-gpu-pcm
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --partition=gpu-h100,gpu-h200,gpu-a100
#SBATCH --exclude=atl1-1-03-010-1-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem-per-gpu=48G
#SBATCH --time=00:25:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts

module load cuda/12.6.1 || true
export LD_LIBRARY_PATH="/storage/scratch1/6/skumar845/envs/qmmm/lib/python3.11/site-packages/cutensor/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_MAX_MEMORY=36000
export PYSCF_TMPDIR="/storage/scratch1/6/skumar845/tmp_pyscf/${SLURM_JOB_ID}"
mkdir -p "${PYSCF_TMPDIR}"
trap 'rm -rf "${PYSCF_TMPDIR}"' EXIT

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | Partition: ${SLURM_JOB_PARTITION}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv || true

# 1. Verify CPU vs GPU parity (< 0.002 eV) for C-PCM (eps=2.25) + Gaussian whole-cluster MM charges
/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u -c "
import json, numpy as np
from ase import Atoms
from pathlib import Path
from qmmm_engine.config import QMOracleConfig
from qmmm_engine.core.film_builder import build_busn12_cluster, build_molecule_from_smiles, pack_amorphous_film
from qmmm_engine.core.qmmm_oracle import QMMMOracle, partition_qmmm_region

c, r = build_busn12_cluster(True)
film = pack_amorphous_film(c, r, n_cages=27, target_density_g_cm3=1.85, seed=42)
part = partition_qmmm_region(film, film.cage_centers_angstrom[0], 6.0, 18.0, 0.85, target_cluster_id=0)
me = build_molecule_from_smiles('C[Sn](O)(O)O', seed=42)
part.qm_atoms = Atoms(symbols=me.get_chemical_symbols(), positions=me.get_positions() + film.cage_centers_angstrom[0])

cpu_o = QMMMOracle(QMOracleConfig(backend='pyscf', method='PBE0', basis='def2-svp', enable_pcm_screening=True, dielectric_eps=2.25))
gpu_o = QMMMOracle(QMOracleConfig(backend='gpu4pyscf', method='PBE0', basis='def2-svp', enable_pcm_screening=True, dielectric_eps=2.25))

cpu_r = cpu_o.compute_vertical_ip_ea(part, use_density_fit=True)
gpu_r = gpu_o.compute_vertical_ip_ea(part, use_density_fit=True)
diffs = {k: round(abs(cpu_r[k] - gpu_r[k]), 6) for k in ('vip_vacuum_ev','vip_qmmm_ev','vea_vacuum_ev','vea_qmmm_ev')}
out = {'cpu': cpu_r, 'gpu': gpu_r, 'abs_diff_ev': diffs, 'max_diff_ev': max(diffs.values()), 'pass_lt_0p002_ev': max(diffs.values()) < 0.002}
Path('artifacts/gpu_pcm_qmmm_parity.json').write_text(json.dumps(out, indent=2))
print('GPU vs CPU C-PCM+MM parity:', json.dumps(out, indent=2), flush=True)
assert out['pass_lt_0p002_ev'], f'Parity diff too large: {diffs}'
"

# 2. Run full 198-atom BuSn12-OH dielectric VIP/VEA verification on GPU
/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/verify_dielectric_qmmm.py \
    --config configs/busn12_euv.yaml \
    --backend gpu4pyscf \
    --eps 2.25 \
    --n-pockets 4 \
    --out-json artifacts/dielectric_qmmm_verification_gpu.json
