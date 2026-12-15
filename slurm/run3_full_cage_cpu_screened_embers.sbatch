#!/bin/bash
#SBATCH --job-name=qmmm-run3-cpu
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --partition=cpu-medium,cpu-large
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts/full_cage_gate01_screened_cpu

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_MAX_MEMORY=72000
export PYSCF_TMPDIR="/storage/scratch1/6/skumar845/tmp_pyscf/${SLURM_JOB_ID}"
mkdir -p "${PYSCF_TMPDIR}"
trap 'rm -rf "${PYSCF_TMPDIR}"' EXIT

cp -n artifacts/full_cage_gate01_cpu/relaxed_busn12_*.xyz artifacts/full_cage_gate01_screened_cpu/ 2>/dev/null || true

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | ArrayTask: ${SLURM_ARRAY_TASK_ID} | Partition: ${SLURM_JOB_PARTITION}"
echo "Account: ${SLURM_JOB_ACCOUNT} | QoS: ${SLURM_JOB_QOS} | CPUs: ${OMP_NUM_THREADS}"
echo "Started at: $(date)"

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/run_full_cage_gate01.py \
    --config configs/busn12_euv.yaml \
    --method PBE0 \
    --basis def2-svp \
    --backend pyscf \
    --variant-index "${SLURM_ARRAY_TASK_ID}" \
    --n-cages-film 64 \
    --dielectric-eps 2.3 \
    --out-dir artifacts/full_cage_gate01_screened_cpu

echo "Finished at: $(date)"
