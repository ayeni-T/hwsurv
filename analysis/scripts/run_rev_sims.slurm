#!/bin/bash
#SBATCH --job-name=hww_rev
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=logs/rev_%A_%a.out
#SBATCH --error=logs/rev_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

## 1521 tasks. Submit in two halves from ~/HWW_NPH_project:
##   sbatch --array=1-761%200 --export=ALL,OFFSET=0   scripts/run_rev_sims.slurm
##   sbatch --array=1-760%200 --export=ALL,OFFSET=761 scripts/run_rev_sims.slurm
module load miniconda3/25.5.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$HOME/a2_env"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ID=$(( ${SLURM_ARRAY_TASK_ID} + ${OFFSET:-0} ))
Rscript scripts/07_revision_sims.R "${ID}"
