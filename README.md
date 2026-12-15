# hwsurv

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25217867.svg)](https://doi.org/10.5281/zenodo.25217867)

Hazard-weighted Weibull (HWW) regression for non-proportional hazards in R.

The HWW baseline hazard is

```
h0(t) = lambda (lambda t)^b (1 - exp(-lambda t))^(a - b),   lambda > 0,  a, b > -1
```

where `a` and `b` are the limiting early- and late-time log-hazard slopes (Weibull when `a = b`).

The package provides:

- distribution functions (`dhww`, `phww`, `qhww`, `rhww`, `hhww`, `Hhww`, `shww`), hazard shape and the closed-form turning point;
- regression with right censoring, covariates and time-varying treatment effects (proportional, piecewise, two-regime, three-regime and logistic-switch forms) through `hww_reg()`;
- finite-time hazard ratios with simultaneous intervals, classification of the hazard-ratio ordering, Scheffé bands, crossing-location sets and analytic crossing times;
- survival differences, RMST differences and their interval decomposition;
- the same effect forms on Weibull, gamma, Gompertz, generalized gamma, generalized F, log-normal and log-logistic baselines (`tv_reg()`);
- quadratic-in-log-time and steepness (`rho`) effect forms (`effect = "quadlog"`, `"smoothrho"`), the Holm ordering rule (`hww_classify(rule = "holm")`) and simulated sup-|Z| bands (`hww_band(type = "supz")`, `hww_crossing_set(type = "supz")`) (version 0.3.0);
- companion analyses for the transition time and the baseline: profile likelihood, model averaging and a bootstrap that re-selects the transition time (`hww_tm_profile()`, `hww_tm_average()`, `hww_tm_boot()`), and AIC-weighted baseline averaging (`hww_baseline_average()`) (version 0.3.0);
- simulation tools, including a cure-fraction baseline (`h0_cure_hww()`).

## Installation

```r
# install.packages("remotes")
remotes::install_github("GITHUB_USER/hwsurv")
```

`flexsurv` is needed only for the generalized F baseline; `testthat` for the tests.

## Example

```r
library(hwsurv)
d   <- read.csv(system.file("extdata", "imvigor211_os.csv", package = "hwsurv"))
fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6, times = c(2, 6, 12))
an  <- hww_anchor(fit, c(2, 6, 12))
hww_simultaneous(an)                          # HRs at 2, 6, 12 months, simultaneous intervals
hww_classify(an, rule = "ellipse")            # is their ordering supported?
hww_crossing_set(fit, window = c(1, 18))      # where may a crossing lie?
```

A fuller example is in `inst/scripts/imvigor211_analysis.R`.

## Reproducing the paper

The `analysis/` folder holds the scripts that reproduce every table and figure of

> Ayeni, T. M., Zhao, Y. and Nadarajah, S. Finite-time hazard ratios, ordering and crossing inference under nonproportional hazards: a three-regime regression model with application to immunotherapy trials. (Manuscript in preparation.)

Scripts `01`–`06` produce the original analyses (hwsurv 0.2.0); scripts `07`–`11` and `run_rev_*.slurm` produce the revision simulations (Experiments 1–5 additions), the companion and sensitivity analyses of the applications, and the v9 figures (hwsurv 0.3.0).

See `analysis/README.md`.

## Citation

If you use hwsurv, please cite the archived release:

> Ayeni, T. M., Zhao, Y. and Nadarajah, S. (2026). hwsurv: Hazard-Weighted Weibull Regression for Non-Proportional Hazards (R package), version 0.3.0. Zenodo. https://doi.org/10.5281/zenodo.25217867

## Data

`inst/extdata` contains the analysis datasets: reconstructed individual patient data for IMvigor211 (from `KONPsurv`), CheckMate 057, CheckMate 017 and KEYNOTE-024 (from KMDATA; Fell et al., 2021, *Database*, baab037), and the Rotterdam breast cancer data (from `survival`). Columns: `time` (months), `status`, `z` (1 = immunotherapy).

## License

GPL (>= 3).
