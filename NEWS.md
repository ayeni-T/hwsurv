# hwsurv 0.3.1

* Help pages with runnable examples for all exported functions, and a package overview (`?hwsurv`).
* No changes to computations; results are identical to 0.3.0.

# hwsurv 0.3.0

* New effect forms: quadratic in log time (`effect = "quadlog"`) and a steepness generalization of the transition (`effect = "smoothrho"`).
* `hww_classify()` gains the Holm rule (`rule = "holm"`); `hww_band()` and `hww_crossing_set()` gain simulated sup-|Z| bands (`type = "supz"`).
* Companion analyses for the transition time: `hww_tm_profile()`, `hww_tm_average()` (Akaike-weighted averaging) and `hww_tm_boot()` (stratified bootstrap that re-selects the transition time).
* `hww_baseline_average()`: Akaike-weighted averaging of the anchor hazard ratios over baselines.
* `hww_reg()` gains `multistart`; `h0_cure_hww()` adds a cure-fraction baseline for simulation.
* `analysis/`: revision scripts 07-11, ARCTIC batch files and summary outputs (`analysis/output_revision/`).
* Functions shared with 0.2.x give identical results.

# hwsurv 0.2.1

* `hww_classify()` returns "inconclusive" instead of an error when a contrast variance cannot be estimated.

# hwsurv 0.2.0

* Version used for the original analyses.
