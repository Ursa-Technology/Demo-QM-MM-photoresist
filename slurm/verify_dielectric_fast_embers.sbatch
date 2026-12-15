#!/bin/bash
#SBATCH --job-name=qmmm-diel-fast
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_TMPDIR="/storage/scratch1/6/skumar845/tmp_pyscf/${SLURM_JOB_ID}"
mkdir -p "${PYSCF_TMPDIR}"
trap 'rm -rf "${PYSCF_TMPDIR}"' EXIT

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/verify_dielectric_qmmm.py \
    --config configs/busn12_euv.yaml \
    --backend pyscf \
    --eps 2.25 \
    --n-pockets 8 \
    --skip-full-cage \
    --out-json artifacts/dielectric_qmmm_methyl_sn.json
