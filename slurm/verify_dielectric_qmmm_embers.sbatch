#!/bin/bash
#SBATCH --job-name=qmmm-diel-gate
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_MAX_MEMORY=72000
export PYSCF_TMPDIR="/storage/scratch1/6/skumar845/tmp_pyscf/${SLURM_JOB_ID}"
mkdir -p "${PYSCF_TMPDIR}"
trap 'rm -rf "${PYSCF_TMPDIR}"' EXIT

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | Partition: ${SLURM_JOB_PARTITION}"
echo "Account: ${SLURM_JOB_ACCOUNT} | QoS: ${SLURM_JOB_QOS} | CPUs: ${OMP_NUM_THREADS}"
echo "Started at: $(date)"

# Fast 8-pocket methyl_sn dielectric gate + DFT partial-charge cache + full 198-atom BuSn12-OH VIP/VEA
/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/verify_dielectric_qmmm.py \
    --config configs/busn12_euv.yaml \
    --backend pyscf \
    --eps 2.25 \
    --n-pockets 8 \
    --out-json artifacts/dielectric_qmmm_verification.json

echo "Finished at: $(date)"
