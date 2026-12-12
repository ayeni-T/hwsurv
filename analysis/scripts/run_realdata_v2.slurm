#!/bin/bash
#SBATCH --job-name=hww_real2
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=qCPU120
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/real2_%j.out
#SBATCH --error=logs/real2_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

## Real-data analyses of the revised paper (about 10 minutes):
##   01_real_data.R              primary model (t_M = 6) and sensitivity analyses -> output/R*.csv
##   01b_figures.R               Figures 1-4                                      -> figures/Fig1-4
##   02_distribution_comparison.R  control-arm comparison (supplement) and baseline swap -> output/D*.csv
## Run from the repository's analysis/ folder after hwsurv is installed (run_pilot_v2.slurm installs it):
##   sbatch scripts/run_realdata_v2.slurm
set -e
module load miniconda3/25.5.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$HOME/a2_env"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p output figures
echo "== real data";               Rscript scripts/01_real_data.R
echo "== figures";                 Rscript scripts/01b_figures.R
echo "== baseline comparison";     REDO_D1=1 Rscript scripts/02_distribution_comparison.R
ls -l output/R*.csv output/D*.csv figures/Fig[1-4]_*.png
