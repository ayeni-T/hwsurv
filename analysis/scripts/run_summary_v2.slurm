#!/bin/bash
#SBATCH --job-name=hww_sum2
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=qCPU120
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/sum2_%j.out
#SBATCH --error=logs/sum2_%j.err

## After all 1040 task files exist:  sbatch scripts/run_summary_v2.slurm
module load miniconda3/25.5.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$HOME/a2_env"
ls sim_v2_out/task_*.rds | wc -l
Rscript scripts/05_summarise_v2.R
