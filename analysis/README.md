# Analysis scripts

Run from this folder (`analysis/`) after installing the package from the repository root (`R CMD INSTALL ..`).

| Script | Output |
| --- | --- |
| `scripts/00_common.R` | Shared settings: anchor times (2, 6, 12 months), `t_M = 6`, crossing window, RMST horizon, comparators. |
| `scripts/01_real_data.R` | Applications (five trial endpoints, Rotterdam): `output/R1`–`R12`. |
| `scripts/01b_figures.R` | Figures 1–4 in `figures/`. |
| `scripts/02_distribution_comparison.R` | Distribution comparison (`output/D1`, supplement) and baseline swap (`output/D2`). |
| `scripts/04_simulation_v2.R` | One task of the simulation study (Experiments I–V, 56 cells). |
| `scripts/05_summarise_v2.R` | Simulation summaries `output/P_*.csv`. |
| `scripts/06_usable_coverage.R` | Experiment I: share of replicates both usable and covering (`output/P_expI_usable_cov.csv`, Supplementary Table S6); reads the task files in `sim_v2_out/`. |
| `scripts/*.slurm` | SLURM batch files used on the Georgia State ARCTIC cluster. |

## Real data (about 2 minutes on a laptop)

```r
install.packages(c("survival", "flexsurv", "ggplot2", "patchwork"))
source("scripts/01_real_data.R")
source("scripts/01b_figures.R")
source("scripts/02_distribution_comparison.R")
```

## Simulation (HPC)

The study has 1040 tasks of 50 replicates. On a SLURM cluster, set your account in the `#SBATCH --account=` line of each `.slurm` file (and the partition and conda environment to suit your system), then from this folder:

```bash
mkdir -p logs sim_v2_out output figures
sbatch scripts/run_pilot_v2.slurm             # installs hwsurv, short pilot
sbatch scripts/run_realdata_v2.slurm          # applications
sbatch --array=0-999  scripts/run_sim_v2.slurm
sbatch --array=0-39 --export=ALL,OFFSET=1000 scripts/run_sim_v2.slurm
sbatch scripts/run_summary_v2.slurm           # after all 1040 task files exist
```

The per-task result files are not stored in the repository; `output/` holds the summaries reported in the paper.

## Software versions

All results in the paper were produced with R 4.4.3, `hwsurv` 0.2.0, `survival` 3.8-12, `flexsurv` 2.4.0, `ggplot2` 4.0.5 and `patchwork` 1.3.2; the full session is in `sessionInfo.txt`. Installing from this repository gives `hwsurv` 0.2.1, which differs from 0.2.0 only in returning "inconclusive" rather than an error from the ordering classification when a contrast variance cannot be estimated. The simulation script already recorded such cases as inconclusive, so 0.2.1 reproduces every reported result. The git tag `analysis-v0.2.0` marks the code state used for the paper.
