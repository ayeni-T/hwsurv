# hwsurv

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
- simulation tools.

## Installation

```r
# install.packages("remotes")
remotes::install_github("ayeni-T/hwsurv")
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

> Ayeni, T. M., Zhao, Y. and Nadarajah, S. A hazard-weighted Weibull regression model for non-proportional hazards: finite-time hazard ratios, crossing-time inference and application to immunotherapy trials. (Manuscript in preparation.)

See `analysis/README.md`.

## Data

`inst/extdata` contains the analysis datasets: reconstructed individual patient data for IMvigor211 (from `KONPsurv`), CheckMate 057, CheckMate 017 and KEYNOTE-024 (from KMDATA; Fell et al., 2021, *Database*, baab037), and the Rotterdam breast cancer data (from `survival`). Columns: `time` (months), `status`, `z` (1 = immunotherapy).

## License

GPL (>= 3).
