## IMvigor211 overall survival: HWW baseline with a three-regime treatment effect
## time in months; z = 1 atezolizumab, z = 0 chemotherapy
library(hwsurv)
d  <- read.csv(system.file("extdata", "imvigor211_os.csv", package = "hwsurv"))
tt <- c(2, 6, 12)                                            # anchor times
m2 <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6, times = tt)
an <- hww_anchor(m2, tt)
print(hww_simultaneous(an))                                  # simultaneous HR intervals
print(hww_classify(an, rule = "ellipse"))                    # ordering of the HRs
print(hww_crossing_set(m2, window = c(1, 18)))               # crossing-location set
print(hww_rmst_intervals(m2, breaks = c(0, 3, 9, 18)))       # RMST decomposition
