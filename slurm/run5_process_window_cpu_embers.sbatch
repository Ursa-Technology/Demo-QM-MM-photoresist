#!/bin/bash
#SBATCH --job-name=qmmm-run5-pw
#SBATCH --account=gts-amedford6
#SBATCH --qos=embers
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd /storage/scratch1/6/skumar845/Demo-QM-MM-photoresist
mkdir -p logs artifacts

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "Host: $(hostname) | JobID: ${SLURM_JOB_ID} | Partition: ${SLURM_JOB_PARTITION}"
echo "Account: ${SLURM_JOB_ACCOUNT} | QoS: ${SLURM_JOB_QOS} | CPUs: ${SLURM_CPUS_PER_TASK:-16}"
echo "Started at: $(date)"

/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/run_litho_process_window.py \
    --config configs/busn12_euv.yaml \
    --ensemble-json artifacts/ensemble_screening_summary.json \
    --dft-6coord-dir artifacts/dft_6coord_bdes \
    --workers "${SLURM_CPUS_PER_TASK:-16}" \
    --out-json artifacts/litho_process_window_results.json \
    --out-md artifacts/RUN5_PROCESS_WINDOW_SUMMARY.md \
    --out-fig artifacts/fig_run5_process_window.png

# Refresh Run 4 contrast-curve figure with fixed contrast slope gamma and centered line metrology
/storage/scratch1/6/skumar845/envs/qmmm/bin/python -u scripts/run_kmc_dose_sweep.py

echo "Finished at: $(date)"
