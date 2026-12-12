## =====================================================================
## 00_common.R  -  shared helpers for the HWW NPH paper
## Needs: hwsurv (>= 0.2.0), survival, flexsurv, ggplot2, patchwork
## =====================================================================
suppressPackageStartupMessages({
  library(hwsurv); library(survival); library(ggplot2); library(patchwork)
})
has_flexsurv <- requireNamespace("flexsurv", quietly = TRUE)

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

## ---- prespecified analysis constants (months) -------------------------
THETA_TIMES <- c(2, 6, 12)        # early / middle / late log-HR estimands
PW_CUTS     <- c(3, 9)            # piecewise model M1 and Cox comparator
TM_GRID     <- c(1, 1.5, 2, 3, 4, 6, 9, 12)   # profile grid for M2 (sensitivity only)
TM_FIXED    <- 6                  # prespecified transition time for the two- and three-regime models
CROSS_LOWER <- 1                  # crossing window starts at 1 month (estimand: first root in [1, tau])
RMST_BREAKS <- c(3, 9)            # interval decomposition of the RMST difference

## ---- journal figure style (page width 183 mm = 7.2 in; text >= 7 pt) ----
PAL <- c(control = "#7F7F7F", treated = "#0072B2",           # Okabe-Ito
         M0 = "#999999", M1 = "#E69F00", M2 = "#009E73", M3 = "#0072B2",
         Cox = "#000000", RP = "#CC79A7", Weibull = "#D55E00", KM = "#7F7F7F")
theme_paper <- function() {
  theme_classic(base_size = 9) +
    theme(axis.text = element_text(size = 7, colour = "black"),
          axis.title = element_text(size = 9),
          plot.title = element_text(size = 9, hjust = 0, face = "plain"),
          plot.title.position = "plot",
          legend.text = element_text(size = 8), legend.title = element_blank(),
          legend.key.size = unit(3.5, "mm"), legend.background = element_blank(),
          strip.background = element_blank(), strip.text = element_text(size = 8, hjust = 0),
          plot.tag = element_text(size = 10, face = "bold"),
          axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4))
}
save_fig <- function(p, file, width = 7.2, height = 4.6) {
  ggsave(file.path("figures", file), p, width = width, height = height, dpi = 400, bg = "white")
}

## ---- Kaplan-Meier RMST with Greenwood-type variance --------------------
km_rmst <- function(time, status, tau) {
  f <- survfit(Surv(time, status) ~ 1)
  tt <- c(0, f$time[f$time <= tau], tau); S <- c(1, f$surv[f$time <= tau])
  area <- sum(diff(tt) * S)
  ev <- f$time <= tau & f$n.event > 0
  ti <- f$time[ev]; d <- f$n.event[ev]; r <- f$n.risk[ev]
  st <- tt[-length(tt)]; wd <- diff(tt)          # interval starts / widths, S constant on each
  A <- vapply(ti, function(u) sum(wd[st >= u] * S[st >= u]), 0)   # int_u^tau S(t) dt
  v <- sum(ifelse(r > d, A^2 * d / (r * (r - d)), 0))
  c(est = area, se = sqrt(v))
}
km_rmst_diff <- function(d, tau) {
  a <- km_rmst(d$time[d$z == 0], d$status[d$z == 0], tau)
  b <- km_rmst(d$time[d$z == 1], d$status[d$z == 1], tau)
  c(est = unname(b["est"] - a["est"]), se = unname(sqrt(a["se"]^2 + b["se"]^2)))
}

## ---- Cox piecewise log-HRs (constant on intervals) ---------------------
cox_pw <- function(d, cuts = PW_CUTS) {
  dd <- survSplit(Surv(time, status) ~ z, d, cut = cuts, episode = "ep")
  f <- coxph(Surv(tstart, time, status) ~ z:strata(ep), dd)
  data.frame(from = c(0, cuts), to = c(cuts, Inf), log_hr = unname(coef(f)),
             se = unname(sqrt(diag(vcov(f)))))
}
cox_pw_at <- function(cp, times) {
  k <- findInterval(times, cp$to, left.open = TRUE) + 1
  data.frame(time = times, log_hr = cp$log_hr[k], se = cp$se[k])
}

## ---- Royston-Parmar spline with time-varying treatment effect ----------
## log H(t | z) = s(log t; gamma) + beta z + delta z log t  (k internal knots)
rp_fit <- function(d, k = 2) {
  if (!has_flexsurv) return(NULL)
  tryCatch(flexsurv::flexsurvspline(Surv(time, status) ~ z, data = d, k = k,
                                    scale = "hazard", anc = list(gamma1 = ~ z)),
           error = function(e) NULL)
}
rp_loghr <- function(fit, times) {
  if (is.null(fit)) return(data.frame(time = times, log_hr = NA, se = NA))
  cf <- coef(fit); V <- vcov(fit); nm <- names(cf)
  g <- grep("^gamma[0-9]+$", nm)
  f <- function(cc) {
    g0 <- cc[g]; g1 <- g0; g1[1] <- g1[1] + cc["z"]; g1[2] <- g1[2] + cc["gamma1(z)"]
    log(flexsurv::hsurvspline(times, gamma = g1, knots = fit$knots, scale = "hazard")) -
      log(flexsurv::hsurvspline(times, gamma = g0, knots = fit$knots, scale = "hazard"))
  }
  dl <- hwsurv:::.delta(f, cf, V)
  data.frame(time = times, log_hr = dl$est, se = sqrt(pmax(diag(dl$vcov), 0)))
}

## ---- HWW fits: M0-M3 -------------------------------------------------------
fit_all_hww <- function(d, times = THETA_TIMES, cuts = PW_CUTS, tM = NULL, tM_grid = TM_GRID) {
  m0 <- hww_reg(d$time, d$status, d$z, effect = "ph", times = times)
  m1 <- hww_reg(d$time, d$status, d$z, effect = "pw", cuts = cuts, times = times)
  if (is.null(tM)) {
    m2s <- lapply(tM_grid, function(tm) hww_reg(d$time, d$status, d$z, effect = "smooth", tM = tm, times = times))
    m2 <- m2s[[which.max(vapply(m2s, `[[`, 0, "logLik"))]]
  } else m2 <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = tM, times = times)
  m3 <- hww_reg(d$time, d$status, d$z, effect = "logistic", times = times)
  list(M0 = m0, M1 = m1, M2 = m2, M3 = m3)
}
