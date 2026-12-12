#!/bin/bash
#SBATCH --job-name=hww_pilot2
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=qCPU120
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=logs/pilot2_%j.out
#SBATCH --error=logs/pilot2_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

## Install hwsurv 0.2.0, then a 2-replicate pilot of every simulation cell (prints a
## run-time estimate) and its summary.  Run from the repository's analysis/ folder:
##   mkdir -p logs && sbatch scripts/run_pilot_v2.slurm
set -e
module load miniconda3/25.5.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$HOME/a2_env"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

echo "== install hwsurv";        R CMD INSTALL ..   # the package is the repository root
echo "== count tasks";           Rscript scripts/04_simulation_v2.R count
echo "== simulation pilot";      Rscript scripts/04_simulation_v2.R pilot 2
echo "== summary of pilot";      Rscript scripts/05_summarise_v2.R pilot
