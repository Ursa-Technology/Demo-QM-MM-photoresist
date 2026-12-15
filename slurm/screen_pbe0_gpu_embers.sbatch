#!/bin/bash
#SBATCH --job-name=qmmm-pbe0-gpu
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
mkdir -p logs artifacts

module load cuda/12.6.1 || true

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_TMPDIR="${TMPDIR:-/tmp}"

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID:-local} | Partition: ${SLURM_JOB_PARTITION:-none} | CPUs: ${OMP_NUM_THREADS}"
echo "QoS: ${SLURM_JOB_QOS:-unknown} | Account: ${SLURM_JOB_ACCOUNT:-unknown}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv || true
echo "Started at: $(date)"

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/screen_candidates.py \
    --config configs/busn12_euv.yaml \
    --method PBE0 \
    --basis def2-svp \
    --backend gpu4pyscf \
    --out artifacts/ligand_screening_pbe0_def2svp_gpu.json

echo "Finished at: $(date)"
