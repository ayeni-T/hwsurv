#!/bin/bash
#SBATCH --job-name=hww_setup
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=qCPU120
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/setup_%j.out
#SBATCH --error=logs/setup_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

## Builds the R environment ~/a2_env (R + packages) and installs hwsurv.
## Run once, from the repository's analysis/ folder:   sbatch scripts/setup_env.slurm
set -e
module load miniconda3/25.5.1
source "$(conda info --base)/etc/profile.d/conda.sh"

if [ ! -d "$HOME/a2_env" ]; then
  conda create -y -p "$HOME/a2_env" -c conda-forge --override-channels \
    r-base=4.4 r-survival r-flexsurv r-ggplot2 r-patchwork r-scales r-testthat
fi
conda activate "$HOME/a2_env"

R CMD INSTALL ..   # the package is the repository root
Rscript -e 'library(hwsurv); library(flexsurv); library(patchwork); cat("R", R.version.string, "- hwsurv", as.character(packageVersion("hwsurv")), "OK\n")'
