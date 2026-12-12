## =====================================================================
## 01_real_data.R  -  applications of the HWW regression (revision 2)
## Primary analysis: three-regime smooth model (M2) with t_M = 6 months fixed,
## the same procedure that the simulation validates. Profile-likelihood t_M,
## sandwich SEs, piecewise Cox and Royston-Parmar are sensitivity analyses.
## Run from the project folder:  Rscript scripts/01_real_data.R
## Writes output/R*.csv and output/real_data_fits_v2.rds
## =====================================================================
source("scripts/00_common.R")
ext <- function(f) system.file("extdata", f, package = "hwsurv", mustWork = TRUE)

trials <- data.frame(
  key   = c("imvigor211_os", "checkmate057_os", "checkmate057_pfs", "keynote024_pfs", "checkmate017_os"),
  label = c("IMvigor211, OS", "CheckMate 057, OS", "CheckMate 057, PFS", "KEYNOTE-024, PFS", "CheckMate 017, OS"),
  trt   = c("Atezolizumab", "Nivolumab", "Nivolumab", "Pembrolizumab", "Nivolumab"),
  ctl   = c("Chemotherapy", "Docetaxel", "Docetaxel", "Chemotherapy", "Docetaxel"),
  tau   = c(18, 18, 18, 12, 18), stringsAsFactors = FALSE)

out <- list(); fits <- list()
add <- function(name, df) out[[name]] <<- rbind(out[[name]], df)

for (i in seq_len(nrow(trials))) {
  tr <- trials[i, ]; cat("\n=====", tr$label, "\n")
  d <- read.csv(ext(paste0(tr$key, ".csv")))
  win <- c(CROSS_LOWER, tr$tau)
  ## ---- models (t_M fixed) ----
  m0 <- hww_reg(d$time, d$status, d$z, effect = "ph", times = THETA_TIMES)
  m1 <- hww_reg(d$time, d$status, d$z, effect = "pw", cuts = PW_CUTS, times = THETA_TIMES)
  m2r <- hww_reg(d$time, d$status, d$z, effect = "tworegime", tM = TM_FIXED, times = THETA_TIMES)
  m2 <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = TM_FIXED, times = THETA_TIMES)
  m3 <- hww_reg(d$time, d$status, d$z, effect = "logistic", times = THETA_TIMES)
  ms <- list(M0 = m0, M1 = m1, M2R = m2r, M2 = m2, M3 = m3)
  ## ---- sensitivity: profile t_M, sandwich SE ----
  prof <- lapply(TM_GRID, function(tm) hww_reg(d$time, d$status, d$z, effect = "smooth", tM = tm, times = THETA_TIMES))
  ll <- vapply(prof, `[[`, 0, "logLik"); m2p <- prof[[which.max(ll)]]
  m2s <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = TM_FIXED, times = THETA_TIMES, vcov_type = "sandwich")
  fits[[tr$key]] <- c(ms, list(M2_profile = m2p, M2_sandwich = m2s, profile_ll = data.frame(tM = TM_GRID, logLik = ll)))

  ## ---- fit table and baseline ----
  add("R1_fit", data.frame(trial = tr$label, model = names(ms),
      k = vapply(ms, `[[`, 0, "npar"), logLik = vapply(ms, `[[`, 0, "logLik"),
      AIC = vapply(ms, `[[`, 0, "AIC"),
      usable = vapply(ms, function(m) isTRUE(m$diagnostics$usable), TRUE),
      max_grad = vapply(ms, function(m) m$diagnostics$max_abs_grad, 0),
      lambda = vapply(ms, function(m) hww_baseline(m)[["lambda"]], 0),
      a = vapply(ms, function(m) hww_baseline(m)[["a"]], 0),
      b = vapply(ms, function(m) hww_baseline(m)[["b"]], 0)))
  bl <- hww_baseline(m2); tp <- hww_turning_ci(m2)
  ab <- hwsurv:::.delta(function(p) c(exp(p[2]) - 1, exp(p[3]) - 1), m2$par, m2$vcov)
  add("R2_baseline", data.frame(trial = tr$label, lambda = bl[["lambda"]],
      a = ab$est[1], a_se = sqrt(ab$vcov[1, 1]), b = ab$est[2], b_se = sqrt(ab$vcov[2, 2]),
      shape = tp$shape, turning = tp$t, turning_lower = tp$lower, turning_upper = tp$upper))

  ## ---- anchor hazard ratios: marginal and simultaneous (M2) ----
  an <- hww_anchor(m2, THETA_TIMES); si <- hww_simultaneous(an)
  add("R3_anchor_HR", data.frame(trial = tr$label, time = THETA_TIMES, hr = an$table$hr,
      lower = an$table$lower, upper = an$table$upper,
      sim_lower = si$table$lower, sim_upper = si$table$upper, crit = si$crit))
  ## sensitivity HRs: other models and comparators
  cp <- cox_pw(d); rp <- rp_fit(d)
  sens <- rbind(
    cbind(model = "HWW-M2 (t_M = 6)", m2$theta$table[, c("time", "log_hr", "se")]),
    cbind(model = paste0("HWW-M2 (profile t_M = ", m2p$spec$tM, ")"), m2p$theta$table[, c("time", "log_hr", "se")]),
    cbind(model = "HWW-M2 sandwich SE", m2s$theta$table[, c("time", "log_hr", "se")]),
    cbind(model = "HWW two-regime", m2r$theta$table[, c("time", "log_hr", "se")]),
    cbind(model = "HWW-M1", m1$theta$table[, c("time", "log_hr", "se")]),
    cbind(model = "Cox piecewise", cox_pw_at(cp, THETA_TIMES)),
    cbind(model = "Royston-Parmar", rp_loghr(rp, THETA_TIMES)),
    cbind(model = "HWW-M0 (PH)", m0$theta$table[, c("time", "log_hr", "se")]))
  sens$hr <- exp(sens$log_hr); sens$lower <- exp(sens$log_hr - 1.96 * sens$se); sens$upper <- exp(sens$log_hr + 1.96 * sens$se)
  add("R4_HR_sensitivity", cbind(trial = tr$label, sens))

  ## ---- pattern classification and tests ----
  ce <- hww_classify(an, rule = "ellipse"); cb <- hww_classify(an, rule = "box")
  tz <- cox.zph(coxph(Surv(time, status) ~ z, d))
  k0 <- hww_test_K(m2)
  lr_K <- 2 * (m2$logLik - m2r$logLik)
  add("R5_pattern_tests", data.frame(trial = tr$label,
      C_EM = ce$contrasts$estimate[1], C_EM_lo = ce$contrasts$lower[1], C_EM_hi = ce$contrasts$upper[1],
      C_ML = ce$contrasts$estimate[2], C_ML_lo = ce$contrasts$lower[2], C_ML_hi = ce$contrasts$upper[2],
      pattern_ellipse = ce$pattern, pattern_box = cb$pattern,
      p_const_M2 = hww_contrast(m2$theta)$p.value, p_GT = tz$table["z", "p"],
      p_K_wald = k0$p.value, p_K_LR = pchisq(lr_K, 1, lower.tail = FALSE),
      shape_eta = hww_effect_shape(m2$par[hwsurv:::.psi_idx(m2)], m2$spec$kappa)$shape))

  ## ---- crossing: analytic roots, delta CI, Scheffe crossing set ----
  psi <- m2$par[hwsurv:::.psi_idx(m2)]
  ca <- hww_cross_analytic(psi, m2$spec$kappa, win)
  cr <- hww_crossing(m2, upper = win[2], lower = win[1])
  cs <- hww_crossing_set(m2, window = win)
  iv <- if (nrow(cs$intervals)) paste(sprintf("%.1f-%.1f", cs$intervals$start, cs$intervals$end), collapse = "; ") else "none"
  add("R6_crossing", data.frame(trial = tr$label, n_roots = ca$n,
      first_root = if (length(ca$times)) ca$times[1] else NA,
      delta_lower = cr$lower[1], delta_upper = cr$upper[1],
      set = iv, set_covers_window = cs$covers_window,
      crossing_supported = cs$crossing_supported, direction = cs$direction))

  ## ---- absolute scale: survival differences, RMST and its decomposition ----
  sd_ <- hww_survdiff(m2, THETA_TIMES)
  add("R7_survdiff", cbind(trial = tr$label, sd_))
  ri <- hww_rmst_intervals(m2, c(RMST_BREAKS, tr$tau)); km <- km_rmst_diff(d, tr$tau)
  add("R8_rmst", cbind(trial = tr$label, tau = tr$tau, ri,
      km_total = km["est"], km_se = km["se"]))

  ## ---- follow-up support ----
  add("R9_support", cbind(trial = tr$label, hww_support(d$time, d$status, d$z, THETA_TIMES)))
}

## ---- Rotterdam: covariates and extrapolation -------------------------------
rot <- read.csv(ext("rotterdam.csv")); rot$years <- rot$dtime / 365.25
X <- with(rot, cbind(age10 = (age - 55) / 10, meno = meno, size20_50 = size == "20-50",
                     size50 = size == ">50", grade3 = grade == 3, lnodes = log1p(nodes),
                     lpgr = log1p(pgr), ler = log1p(er), chemo = chemo))
storage.mode(X) <- "double"
rot_a2 <- hww_reg(rot$years, rot$death, rot$hormon, X, effect = "ph", times = c(2, 5, 10))
rot_cox <- coxph(Surv(years, death) ~ hormon + X, rot)
j <- c(4 + ncol(X), 4:(3 + ncol(X)))
out$R10_rotterdam_cov <- data.frame(term = c("hormon", colnames(X)),
  HWW_hr = exp(rot_a2$par[j]), HWW_se = sqrt(diag(rot_a2$vcov))[j],
  Cox_hr = exp(coef(rot_cox)), Cox_se = sqrt(diag(vcov(rot_cox))))
r5 <- transform(rot, t5 = pmin(years, 5), d5 = as.integer(death == 1 & years <= 5))
ex_a2 <- hww_reg(r5$t5, r5$d5, effect = "ph")
ex_tt <- c(5, 10, 15); km_full <- survfit(Surv(years, death) ~ 1, rot)
ex <- data.frame(year = ex_tt, KM_full = summary(km_full, times = ex_tt)$surv, HWW = drop(hww_surv(ex_a2, ex_tt)))
for (dist in c("weibull", "lnorm", "llogis", "gengamma")) {
  fd <- flexsurv::flexsurvreg(Surv(t5, d5) ~ 1, data = r5, dist = dist)
  ex[[dist]] <- summary(fd, t = ex_tt, ci = FALSE)[[1]]$est
}
ex$RP_k1 <- summary(flexsurv::flexsurvspline(Surv(t5, d5) ~ 1, data = r5, k = 1), t = ex_tt, ci = FALSE)[[1]]$est
out$R11_rotterdam_extrap <- ex
out$R12_rotterdam_b <- data.frame(fit = c("covariate model (full follow-up)", "baseline, censored at 5 years"),
  a = c(hww_baseline(rot_a2)[["a"]], hww_baseline(ex_a2)[["a"]]),
  b_plus_1 = c(exp(rot_a2$par[3]), exp(ex_a2$par[3])),
  usable = c(rot_a2$diagnostics$usable, ex_a2$diagnostics$usable))

for (nm in names(out)) write.csv(out[[nm]], file.path("output", paste0(nm, ".csv")), row.names = FALSE)
saveRDS(list(fits = fits, rot_a2 = rot_a2, ex_a2 = ex_a2, trials = trials), "output/real_data_fits_v2.rds")
cat("\nDone.\n")
