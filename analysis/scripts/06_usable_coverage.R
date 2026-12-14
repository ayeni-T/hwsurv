## Experiment I: share of replicates whose fit is usable AND whose 95% interval covers the truth
## (Supplementary Table S6). Run from analysis/ after 05_summarise_v2.R.
P <- read.csv("output/P_estimands.csv")
P <- P[P$exp == "I", c("cell", "quantity", "truth")]
Q <- c("log_lambda", "a", "b", "S12", "rmst18", "log_turning")
X <- do.call(rbind, lapply(sprintf("sim_v2_out/task_%04d.rds", 1:280), readRDS))
X <- X[X$exp == "I", ]
est <- merge(X[X$quantity %in% Q, c("cell", "scen", "n", "rep", "quantity", "value", "se")], P)
ok <- is.finite(est$value) & is.finite(est$se) & est$se > 0
est$cov <- ifelse(ok, as.numeric(abs(est$value - est$truth) <= qnorm(0.975) * est$se), NA)
us <- X[X$quantity == "usable", c("cell", "rep", "value")]; names(us)[3] <- "usable"
est <- merge(est, us)
out <- do.call(rbind, lapply(split(est, list(est$cell, est$quantity), drop = TRUE), function(d)
  data.frame(cell = d$cell[1], scen = d$scen[1], n = d$n[1], quantity = d$quantity[1],
             cov_fin = mean(d$cov, na.rm = TRUE),
             usable_and_cov = mean(d$usable == 1 & d$cov %in% 1),
             cov_given_usable = mean(d$cov[d$usable == 1], na.rm = TRUE),
             usable_rate = mean(d$usable == 1))))
write.csv(out[order(out$cell, out$quantity), ], "output/P_expI_usable_cov.csv", row.names = FALSE)
