#!/bin/bash
#SBATCH --job-name=hww_revapp
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=logs/revapp_%A_%a.out
#SBATCH --error=logs/revapp_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

## 5 endpoints:  sbatch --array=1-5 scripts/run_rev_apps.slurm
module load miniconda3/25.5.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$HOME/a2_env"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
Rscript scripts/08_revision_apps.R "${SLURM_ARRAY_TASK_ID}"
