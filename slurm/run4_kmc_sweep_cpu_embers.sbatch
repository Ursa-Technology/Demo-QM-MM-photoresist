#!/bin/bash
#SBATCH --job-name=qmmm-run4-kmc
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | Partition: ${SLURM_JOB_PARTITION}"
echo "Account: ${SLURM_JOB_ACCOUNT} | QoS: ${SLURM_JOB_QOS}"
echo "Started at: $(date)"

if ls artifacts/ensemble_screening/ligand_*.json 1>/dev/null 2>&1; then
    /storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/aggregate_ensemble.py
fi

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/run_kmc_dose_sweep.py \
    --config configs/busn12_euv.yaml \
    --n-seeds 4

echo "Finished at: $(date)"
