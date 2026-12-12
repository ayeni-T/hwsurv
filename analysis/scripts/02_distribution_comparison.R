## =====================================================================
## 02_distribution_comparison.R
##  Stage I: HWW against eight established lifetime distributions, fitted to
##           the control arm of each trial endpoint and to the Rotterdam cohort.
##           Log-likelihood, AIC, BIC; 5-fold cross-validated integrated Brier
##           score (IPCW, Graf et al. 1999); survival at fixed times and RMST
##           against Kaplan-Meier; usable-fit flag.
##  Stage II: the same three-regime treatment effect (t_M = 6) on eight
##           baselines for each trial (baseline ablation on real data).
## Run from the project folder:  Rscript scripts/02_distribution_comparison.R
## Writes output/D1_distributions.csv, output/D2_baseline_ablation.csv
## =====================================================================
source("scripts/00_common.R")
ext <- function(f) system.file("extdata", f, package = "hwsurv", mustWork = TRUE)
DISTS <- c("exp", "weibull", "gamma", "gompertz", "lnorm", "llogis", "gengamma", "genf")
LAB <- c(exp = "Exponential", weibull = "Weibull", gamma = "Gamma", gompertz = "Gompertz", lnorm = "Log-normal",
         llogis = "Log-logistic", gengamma = "Generalized gamma", genf = "Generalized F", hww = "HWW")

## survival function of a fitted one-sample model, as a closure
fit_one <- function(time, status, dist) {
  if (dist == "hww") {
    f <- hww_reg(time, status)
    bl <- hww_baseline(f)
    return(list(logLik = f$logLik, k = 3, usable = f$diagnostics$usable,
                S = function(t) shww(t, bl[["lambda"]], bl[["a"]], bl[["b"]]), fit = f))
  }
  f <- flexsurv::flexsurvreg(Surv(time, status) ~ 1, dist = dist)
  V <- f$cov; ok <- !is.null(V) && all(is.finite(V)) && all(eigen(V, only.values = TRUE)$values > 0)
  list(logLik = f$loglik, k = f$npars, usable = ok,
       S = function(t) summary(f, t = t, ci = FALSE, tidy = TRUE)$est, fit = f)
}

## IPCW Brier score on a test set for a common predicted survival S(t) (no covariates)
ibs <- function(Sfun, test, cens_km, tau, ngrid = 100) {
  tt <- seq(tau / ngrid, tau, length.out = ngrid)
  G <- function(x) { s <- summary(cens_km, times = pmin(x, max(cens_km$time)), extend = TRUE)$surv; pmax(s, 0.05) }
  St <- Sfun(tt); Gt <- G(tt); GTi <- G(pmax(test$time - 1e-8, 0))
  bs <- vapply(seq_along(tt), function(k) {
    ev <- test$time <= tt[k] & test$status == 1; al <- test$time > tt[k]
    mean(ev * St[k]^2 / GTi + al * (1 - St[k])^2 / Gt[k])
  }, 0)
  sum(bs) * (tt[2] - tt[1]) / tau
}

cv_ibs <- function(d, dist, tau, K = 5, seed = 2026) {
  set.seed(seed); fold <- sample(rep(seq_len(K), length.out = nrow(d)))
  mean(vapply(seq_len(K), function(k) {
    tr <- d[fold != k, ]; te <- d[fold == k, ]
    ck <- survfit(Surv(time, 1 - status) ~ 1, tr)
    Sf <- if (dist == "km") { km <- survfit(Surv(time, status) ~ 1, tr)
      function(t) summary(km, times = pmin(t, max(km$time)), extend = TRUE)$surv }
      else tryCatch(fit_one(tr$time, tr$status, dist)$S, error = function(e) NULL)
    if (is.null(Sf)) return(NA_real_)
    ibs(Sf, te, ck, tau)
  }, 0))
}

trials <- data.frame(key = c("imvigor211_os", "checkmate057_os", "checkmate057_pfs", "keynote024_pfs", "checkmate017_os"),
  label = c("IMvigor211, OS", "CheckMate 057, OS", "CheckMate 057, PFS", "KEYNOTE-024, PFS", "CheckMate 017, OS"),
  tau = c(18, 18, 18, 12, 18), stringsAsFactors = FALSE)
rot <- read.csv(ext("rotterdam.csv"))
sets <- c(lapply(seq_len(nrow(trials)), function(i) {
  d <- read.csv(ext(paste0(trials$key[i], ".csv")))
  list(label = paste0(trials$label[i], ", control arm"), d = d[d$z == 0, c("time", "status")],
       tau = trials$tau[i], times = THETA_TIMES)
}), list(list(label = "Rotterdam (years)", d = data.frame(time = rot$dtime / 365.25, status = rot$death),
              tau = 10, times = c(2, 5, 10))))

## ---- Stage I (skipped if its output exists; set REDO_D1=1 to redo) ------------------------
D1 <- list()
if (!file.exists("output/D1_distributions.csv") || Sys.getenv("REDO_D1") == "1") {
for (s in sets) {
  cat("==", s$label, "\n"); d <- s$d; n <- nrow(d)
  km <- survfit(Surv(time, status) ~ 1, d)
  Skm <- summary(km, times = s$times, extend = TRUE)$surv
  rm_km <- km_rmst(d$time, d$status, s$tau)["est"]
  ibs_km <- cv_ibs(d, "km", s$tau)
  for (dist in c(DISTS, "hww")) {
    f <- tryCatch(fit_one(d$time, d$status, dist), error = function(e) NULL)
    if (is.null(f)) { D1[[length(D1) + 1]] <- data.frame(data = s$label, dist = LAB[[dist]], k = NA); next }
    S <- f$S(s$times)
    rm <- stats::integrate(function(t) f$S(t), 0, s$tau, subdivisions = 500, rel.tol = 1e-6)$value
    D1[[length(D1) + 1]] <- data.frame(data = s$label, n = n, events = sum(d$status), dist = LAB[[dist]], k = f$k,
      logLik = f$logLik, AIC = -2 * f$logLik + 2 * f$k, BIC = -2 * f$logLik + log(n) * f$k,
      IBS_cv = cv_ibs(d, dist, s$tau), IBS_km = ibs_km,
      max_abs_S_minus_KM = max(abs(S - Skm)), RMST = rm, RMST_KM = rm_km, usable = f$usable,
      hww_a = if (dist == "hww") hww_baseline(f$fit)[["a"]] else NA,
      hww_b = if (dist == "hww") hww_baseline(f$fit)[["b"]] else NA)
  }
}
D1 <- do.call(rbind, D1)
D1$dAIC <- ave(D1$AIC, D1$data, FUN = function(x) x - min(x, na.rm = TRUE))
D1$dBIC <- ave(D1$BIC, D1$data, FUN = function(x) x - min(x, na.rm = TRUE))
write.csv(D1, "output/D1_distributions.csv", row.names = FALSE)
}

## ---- Stage II: baseline ablation on the trials -------------------------------------------
BASES <- c("weibull", "gamma", "gompertz", "lnorm", "llogis", "gengamma", "genf")
D2 <- list()
for (i in seq_len(nrow(trials))) {
  tr <- trials[i, ]; cat("== ablation", tr$label, "\n")
  d <- read.csv(ext(paste0(tr$key, ".csv")))
  fits <- c(list(hww = hww_reg(d$time, d$status, d$z, effect = "smooth", tM = TM_FIXED)),
            setNames(lapply(BASES, function(b) tryCatch(tv_reg(d$time, d$status, d$z, baseline = b, effect = "smooth", tM = TM_FIXED),
                                                        error = function(e) NULL)), BASES))
  for (b in names(fits)) {
    f <- fits[[b]]; if (is.null(f)) next
    ok <- isTRUE(f$diagnostics$usable)
    an <- hww_anchor(f, THETA_TIMES)
    si <- tryCatch(hww_simultaneous(an, nsim = 5e4), error = function(e) NULL)
    cs <- tryCatch(hww_crossing_set(f, window = c(CROSS_LOWER, tr$tau)), error = function(e) NULL)
    rm <- tryCatch(hww_rmst(f, tr$tau), error = function(e) NULL)
    if (is.null(si) || is.null(cs) || is.null(rm)) {
      D2[[length(D2) + 1]] <- data.frame(trial = tr$label, baseline = LAB[[b]], k = f$npar, AIC = f$AIC,
        hr2 = an$table$hr[1], hr6 = an$table$hr[2], hr12 = an$table$hr[3], sim_lo2 = NA, sim_hi2 = NA,
        sim_lo12 = NA, sim_hi12 = NA, pattern = NA, crossing_supported = NA, rmst_diff = NA, rmst_se = NA, usable = FALSE)
      next
    }
    D2[[length(D2) + 1]] <- data.frame(trial = tr$label, baseline = LAB[[b]], k = f$npar, AIC = f$AIC,
      hr2 = an$table$hr[1], hr6 = an$table$hr[2], hr12 = an$table$hr[3],
      sim_lo2 = si$table$lower[1], sim_hi2 = si$table$upper[1], sim_lo12 = si$table$lower[3], sim_hi12 = si$table$upper[3],
      pattern = hww_classify(an)$pattern, crossing_supported = cs$crossing_supported,
      rmst_diff = rm$estimate[3], rmst_se = rm$se[3], usable = f$diagnostics$usable)
  }
}
D2 <- do.call(rbind, D2)
D2$dAIC <- ave(D2$AIC, D2$trial, FUN = function(x) x - min(x))
write.csv(D2, "output/D2_baseline_ablation.csv", row.names = FALSE)
cat("done\n")
