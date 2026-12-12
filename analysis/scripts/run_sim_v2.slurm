#!/bin/bash
#SBATCH --job-name=hww_sim2
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=qCPU120
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --output=logs/sim2_%A_%a.out
#SBATCH --error=logs/sim2_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

## 1040 tasks of 50 replicates. Submit in two halves from the repository's analysis/ folder:
##   mkdir -p logs sim_v2_out
##   sbatch --array=1-520%200    --export=ALL,OFFSET=0   scripts/run_sim_v2.slurm
##   sbatch --array=1-520%200    --export=ALL,OFFSET=520 scripts/run_sim_v2.slurm
## (%200 keeps at most 200 tasks running at once; lower it if the queue is busy.)
module load miniconda3/25.5.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$HOME/a2_env"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ID=$(( ${SLURM_ARRAY_TASK_ID} + ${OFFSET:-0} ))
Rscript scripts/04_simulation_v2.R "${ID}"
