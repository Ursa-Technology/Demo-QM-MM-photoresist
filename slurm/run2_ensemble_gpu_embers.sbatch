#!/bin/bash
#SBATCH --job-name=qmmm-run2-gpu
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --partition=gpu-h100,gpu-h200,gpu-a100,gpu-v100,gpu-l40s,gpu-rtx6000
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem-per-gpu=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts/ensemble_screening

module load cuda/12.6.1 || true

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_TMPDIR="${TMPDIR:-/tmp}"

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | Partition: ${SLURM_JOB_PARTITION}"
echo "Account: ${SLURM_JOB_ACCOUNT} | QoS: ${SLURM_JOB_QOS}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv || true
echo "Started at: $(date)"

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/screen_ensemble.py \
    --config configs/busn12_euv.yaml \
    --method PBE0 \
    --basis def2-svp \
    --backend gpu4pyscf \
    --n-pockets 16 \
    --ligand-index -1 \
    --use-density-fit \
    --out-dir artifacts/ensemble_screening

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/aggregate_ensemble.py

echo "Finished at: $(date)"
