#!/bin/bash
#SBATCH --job-name=qmmm-run3-gpu
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --partition=gpu-h100,gpu-h200,gpu-a100
#SBATCH --exclude=atl1-1-03-010-1-0
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem-per-gpu=96G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts/full_cage_gate01_screened

module load cuda/12.6.1 || true
export LD_LIBRARY_PATH="/storage/scratch1/6/skumar845/envs/qmmm/lib/python3.11/site-packages/cutensor/lib:${LD_LIBRARY_PATH:-}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_MAX_MEMORY=64000
export PYSCF_TMPDIR="/storage/scratch1/6/skumar845/tmp_pyscf/${SLURM_JOB_ID}"
mkdir -p "${PYSCF_TMPDIR}"
trap 'rm -rf "${PYSCF_TMPDIR}"' EXIT

# Copy pre-relaxed MACE geometries into screened output dir if not yet present
cp -n artifacts/full_cage_gate01_cpu/relaxed_busn12_*.xyz artifacts/full_cage_gate01_screened/ 2>/dev/null || true

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | ArrayTask: ${SLURM_ARRAY_TASK_ID} | Partition: ${SLURM_JOB_PARTITION}"
echo "Account: ${SLURM_JOB_ACCOUNT} | QoS: ${SLURM_JOB_QOS}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv || true
echo "Started at: $(date)"

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/run_full_cage_gate01.py \
    --config configs/busn12_euv.yaml \
    --method PBE0 \
    --basis def2-svp \
    --backend gpu4pyscf \
    --variant-index "${SLURM_ARRAY_TASK_ID}" \
    --n-cages-film 64 \
    --dielectric-eps 2.3 \
    --out-dir artifacts/full_cage_gate01_screened

echo "Finished at: $(date)"
