#!/bin/bash
#SBATCH --job-name=qmmm-pbe0-cpu
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=2G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_TMPDIR="${TMPDIR:-/tmp}"

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID:-local} | Partition: ${SLURM_JOB_PARTITION:-none} | CPUs: ${OMP_NUM_THREADS}"
echo "QoS: ${SLURM_JOB_QOS:-unknown} | Account: ${SLURM_JOB_ACCOUNT:-unknown}"
echo "Started at: $(date)"

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/screen_candidates.py \
    --config configs/busn12_euv.yaml \
    --method PBE0 \
    --basis def2-svp \
    --backend pyscf \
    --out artifacts/ligand_screening_pbe0_def2svp.json

echo "Finished at: $(date)"
