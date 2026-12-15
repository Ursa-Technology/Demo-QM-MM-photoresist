#!/bin/bash
#SBATCH --job-name=qmmm-run2-ens
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --array=0-7
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=2G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts/ensemble_screening

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_TMPDIR="${TMPDIR:-/tmp}"

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | ArrayTask: ${SLURM_ARRAY_TASK_ID} | Partition: ${SLURM_JOB_PARTITION}"
echo "Account: ${SLURM_JOB_ACCOUNT} | QoS: ${SLURM_JOB_QOS} | CPUs: ${OMP_NUM_THREADS}"
echo "Started at: $(date)"

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/screen_ensemble.py \
    --config configs/busn12_euv.yaml \
    --method PBE0 \
    --basis def2-svp \
    --backend pyscf \
    --n-pockets 16 \
    --ligand-index "${SLURM_ARRAY_TASK_ID}" \
    --use-density-fit \
    --out-dir artifacts/ensemble_screening

echo "Finished at: $(date)"
