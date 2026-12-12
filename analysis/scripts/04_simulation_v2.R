## =====================================================================
## 04_simulation_v2.R  -  revised simulation study (five experiments)
##   I   baseline-only HWW fits: parameter recovery under seven hazard shapes
##   II  same three-regime effect on seven baselines (isolates the baseline)
##   III/IV treatment-effect forms incl. non-monotone ones; joint coverage,
##       pattern classification, crossing inference (the main experiment)
##   V   sparse data and robustness (n, dropout, follow-up, covariate)
## Usage (ARCTIC array):  Rscript scripts/04_simulation_v2.R <task_id>
##   task ids 1..N_TASKS (printed by:  Rscript scripts/04_simulation_v2.R count)
## Local pilot:           Rscript scripts/04_simulation_v2.R pilot 2
## Output: sim_v2_out/task_<id>.rds  (long table, one row per replicate x
##         method x quantity) and sim_v2_out/truth.rds
## =====================================================================
source("scripts/00_common.R")
args <- commandArgs(trailingOnly = TRUE)
task <- if (length(args)) args[1] else "pilot"
dir.create("sim_v2_out", showWarnings = FALSE)
BLOCK <- 50L                                       # replicates per array task
ACCRUAL <- 12; STUDY_END <- 24; DROPOUT <- -log(0.9) / 12; TAU <- 18
WINDOW <- c(CROSS_LOWER, TAU)                      # crossing estimand window [1, 18] months

## ---- data-generating mechanisms --------------------------------------------
HWW_BASE <- h0_hww(lambda = 0.21, a = 0.9, b = -0.6)          # unimodal, control median ~8 months
EFF <- list(
  PH       = eta_ph(0.70),
  Null     = eta_ph(1.00),
  Crossing = eta_logistic(1.6, 0.60, tau = 3, r = 4),
  Delayed  = eta_logistic(1.0, 0.55, tau = 3, r = 4),
  Waning   = eta_logistic(0.55, 0.95, tau = 6, r = 3),
  TempBen  = eta_anchor3(c(1.0, 0.4, 1.0), THETA_TIMES, TM_FIXED),   # inside the M2 family
  TempHarm = eta_anchor3(c(0.8, 1.5, 0.8), THETA_TIMES, TM_FIXED),
  DoubleRev = eta_anchor3(c(1.4, 0.5, 1.3), THETA_TIMES, TM_FIXED),
  BumpBen  = eta_bump(1.0, 0.4, centre = 6, width = 0.6),            # outside the family
  BumpRev  = eta_bump(1.35, 0.5, centre = 5, width = 0.7))
SCEN <- list(
  S1 = list(name = "PH (HR 0.7)",               h0 = HWW_BASE, eta = EFF$PH),
  S2 = list(name = "Crossing",                  h0 = HWW_BASE, eta = EFF$Crossing),
  S3 = list(name = "Delayed",                   h0 = HWW_BASE, eta = EFF$Delayed),
  S4 = list(name = "Waning",                    h0 = HWW_BASE, eta = EFF$Waning),
  S5 = list(name = "Crossing, Weibull baseline (nested)", h0 = h0_weibull(1.3, 11.9), eta = EFF$Crossing),
  S6 = list(name = "Crossing, log-logistic baseline",     h0 = h0_loglogistic(2.0, 9), eta = EFF$Crossing),
  N0 = list(name = "No treatment difference",   h0 = HWW_BASE, eta = EFF$Null),
  N1 = list(name = "Temporary benefit (M2 family)",       h0 = HWW_BASE, eta = EFF$TempBen),
  N2 = list(name = "Temporary harm (M2 family)",          h0 = HWW_BASE, eta = EFF$TempHarm),
  N3 = list(name = "Double reversal (M2 family)",         h0 = HWW_BASE, eta = EFF$DoubleRev),
  N4 = list(name = "Temporary benefit (outside family)",  h0 = HWW_BASE, eta = EFF$BumpBen),
  N5 = list(name = "Double reversal (outside family)",    h0 = HWW_BASE, eta = EFF$BumpRev),
  N3L = list(name = "Double reversal, log-normal baseline", h0 = h0_base("lnorm", c(log(8), log(0.9))), eta = EFF$DoubleRev))

## Experiment I: baseline-only configurations; lambda set so the median is 8 months
DIST <- data.frame(cfg = c("constant", "weibull_inc", "increasing", "decreasing", "bathtub", "unimodal", "near_boundary"),
                   a = c(0, 0.8, 0.3, -0.6, -0.5, 1.0, 0.5), b = c(0, 0.8, 1.2, -0.3, 1.0, -0.5, -0.9))
DIST$lambda <- vapply(seq_len(nrow(DIST)), function(i) qhww(0.5, 1, DIST$a[i], DIST$b[i]) / 8, 0)

## ---- design cells ------------------------------------------------------------
mk <- function(exp, scen, n, R, accrual = ACCRUAL, end = STUDY_END, dropout = DROPOUT, x_effect = 0, label = "")
  data.frame(exp = exp, scen = scen, n = n, R = R, accrual = accrual, end = end, dropout = dropout,
             x_effect = x_effect, label = label, stringsAsFactors = FALSE)
CELLS <- rbind(
  do.call(rbind, lapply(c(300, 600), function(n) do.call(rbind, lapply(DIST$cfg, function(s) mk("I", s, n, 1000))))),
  do.call(rbind, lapply(c(300, 600), function(n) do.call(rbind, lapply(c("S2", "S6", "N3", "N3L"), function(s) mk("II", s, n, 500))))),
  do.call(rbind, lapply(c(300, 600), function(n) do.call(rbind, lapply(names(SCEN)[names(SCEN) != "N3L"], function(s) mk("III", s, n, 1000))))),
  do.call(rbind, lapply(c("S2", "N1"), function(s) rbind(
    mk("V", s, 100, 1000, label = "n = 100"),
    mk("V", s, 1000, 1000, label = "n = 1000"),
    mk("V", s, 300, 1000, dropout = -log(0.6) / 12, label = "40% annual dropout"),
    mk("V", s, 300, 1000, end = 15, label = "analysis at 15 months"),
    mk("V", s, 300, 1000, x_effect = 0.7, label = "prognostic covariate (HR 2)")))))
CELLS$cell <- seq_len(nrow(CELLS))
CELLS$blocks <- CELLS$R %/% BLOCK
CELLS$first_task <- cumsum(c(1, head(CELLS$blocks, -1)))
N_TASKS <- sum(CELLS$blocks)

## ---- comparators not in hwsurv ---------------------------------------------------
cox_pw_theta <- function(d, times = THETA_TIMES, cuts = PW_CUTS) {
  dd <- survSplit(Surv(time, status) ~ z, d, cut = cuts, episode = "ep")
  f <- coxph(Surv(tstart, time, status) ~ z:strata(ep), dd)
  k <- findInterval(times, cuts, left.open = TRUE) + 1
  A <- diag(length(coef(f)))[k, , drop = FALSE]
  list(est = drop(A %*% coef(f)), V = A %*% vcov(f) %*% t(A))
}
## Cox model with a natural-spline time-varying effect: eta(t) = beta + ns(log t, df = 2)' delta
cox_spline_theta <- function(d, times = THETA_TIMES) {
  lt <- log(d$time[d$status == 1]); bk <- range(lt); kn <- stats::median(lt)
  B <- function(t) splines::ns(log(t), knots = kn, Boundary.knots = bk)
  f <- coxph(Surv(time, status) ~ z + tt(z), data = d,
             tt = function(x, t, ...) x * B(t))
  A <- cbind(1, B(times)); A <- matrix(A, nrow = length(times))
  list(est = drop(A %*% coef(f)), V = A %*% vcov(f) %*% t(A))
}
## Royston-Parmar with treatment interacting with spline terms (k = 2 knots)
rp_theta <- function(d, times = THETA_TIMES, anc = list(gamma1 = ~ z)) {
  fit <- flexsurv::flexsurvspline(Surv(time, status) ~ z, data = d, k = 2, scale = "hazard", anc = anc)
  cf <- coef(fit); V <- vcov(fit); nm <- names(cf); g <- grep("^gamma[0-9]+$", nm)
  f <- function(cc) {
    g0 <- cc[g]; g1 <- g0; g1[1] <- g1[1] + cc["z"]
    for (j in 1:3) { tn <- paste0("gamma", j, "(z)"); if (tn %in% nm) g1[j + 1] <- g1[j + 1] + cc[tn] }
    log(flexsurv::hsurvspline(times, gamma = g1, knots = fit$knots, scale = "hazard")) -
      log(flexsurv::hsurvspline(times, gamma = g0, knots = fit$knots, scale = "hazard"))
  }
  dl <- hwsurv:::.delta(f, cf, V); list(est = dl$est, V = dl$vcov)
}

## ---- truths -------------------------------------------------------------------
cell_truth <- function(cl) {
  if (cl$exp == "I") {
    k <- match(cl$scen, DIST$cfg); a <- DIST$a[k]; b <- DIST$b[k]; lam <- DIST$lambda[k]
    tp <- hww_turning(lam, a, b)
    return(list(lambda = lam, a = a, b = b, S12 = shww(12, lam, a, b),
                rmst18 = stats::integrate(function(t) shww(t, lam, a, b), 0, 18)$value,
                turning = tp$t, shape = hww_shape(a, b)))
  }
  sc <- SCEN[[cl$scen]]
  hww_truth(sc$h0, sc$eta, THETA_TIMES, TAU, window = WINDOW, breaks = c(RMST_BREAKS, TAU))
}

## ---- output helpers ----------------------------------------------------------------
rows <- function(method, quantity, value, se = NA_real_, txt = NA_character_)
  data.frame(method = method, quantity = quantity, value = as.numeric(value), se = as.numeric(se),
             txt = as.character(txt), stringsAsFactors = FALSE)

## everything that needs theta and its covariance; tr = truth
theta_rows <- function(method, est, V, tr, usable = NA) {
  se <- sqrt(pmax(diag(V), 0)); truth <- tr$log_hr
  ok <- all(is.finite(est)) && all(is.finite(V)) && all(se > 0)
  out <- rows(method, paste0("theta", THETA_TIMES), est, se)
  if (!ok) return(rbind(out, rows(method, "usable", 0)))
  th <- list(table = data.frame(time = THETA_TIMES, log_hr = est), vcov = V)
  si <- tryCatch(hww_simultaneous(th, nsim = 2e4), error = function(e) NULL)
  ce <- tryCatch(hww_classify(th, rule = "ellipse"), error = function(e) NULL); cb <- tryCatch(hww_classify(th, rule = "box"), error = function(e) NULL)
  W <- tryCatch(hww_contrast(th), error = function(e) NULL)
  rbind(out,
    rows(method, "cover_all_marginal", all(abs(est - truth) <= 1.96 * se)),
    rows(method, "cover_simultaneous", if (is.null(si)) NA else all(abs(est - truth) <= si$crit * se)),
    rows(method, "cover_region", if (is.null(si)) NA else si$in_region(truth)),
    rows(method, "pattern_ellipse", NA, NA, if (is.null(ce)) "inconclusive" else ce$pattern),
    rows(method, "pattern_box", NA, NA, if (is.null(cb)) "inconclusive" else cb$pattern),
    rows(method, "p_const", if (is.null(W)) NA else W$p.value),
    rows(method, "usable", if (is.na(usable)) 1 else as.numeric(usable)))
}

## crossing estimand, crossing set and absolute-scale quantities from an HWW fit
hww_extra_rows <- function(method, f, tr, d) {
  out <- list()
  cr <- tryCatch(hww_crossing(f, upper = WINDOW[2], lower = WINDOW[1]), error = function(e) NULL)
  if (!is.null(cr)) out[[1]] <- rows(method, "crossing", cr$crossing[1], cr$se[1])
  if (f$spec$effect %in% c("tworegime", "smooth", "ph", "pw")) {
    cs <- tryCatch(hww_crossing_set(f, window = WINDOW), error = function(e) NULL)
    if (!is.null(cs)) {
      bd <- cs$band; inset <- bd$lower <= 0 & bd$upper >= 0
      z <- tr$zeros
      covz <- if (!length(z)) NA else all(vapply(z, function(t0) {
        j <- which.min(abs(log(bd$time) - log(t0))); inset[j] }, TRUE))
      len <- sum(diff(log(bd$time))[inset[-1] & inset[-length(inset)]])
      out[[2]] <- rbind(rows(method, "cset_covers_zeros", covz),
                        rows(method, "cset_loglength", len),
                        rows(method, "cset_supported", cs$crossing_supported, NA, cs$direction))
    }
  }
  rm <- tryCatch(hww_rmst_intervals(f, c(RMST_BREAKS, TAU), x0 = if (f$p > 0) 0 else NULL), error = function(e) NULL)
  if (!is.null(rm)) out[[3]] <- rows(method, c("rmst_0_3", "rmst_3_9", "rmst_9_18", "rmst_diff"), rm$estimate, rm$se)
  sd_ <- tryCatch(hww_survdiff(f, THETA_TIMES, x0 = if (f$p > 0) 0 else NULL), error = function(e) NULL)
  if (!is.null(sd_)) out[[4]] <- rows(method, paste0("sdiff", THETA_TIMES), sd_$diff, sd_$se)
  do.call(rbind, out)
}

hww_theta_rows <- function(method, f, tr, Vtype = "vcov") {
  th <- hww_theta(f, THETA_TIMES); V <- th$vcov
  if (Vtype == "model") { idx <- hwsurv:::.psi_idx(f); A <- f$spec$basis(THETA_TIMES)
    V <- A %*% f$vcov_model[idx, idx] %*% t(A) }
  rbind(theta_rows(method, th$table$log_hr, V, tr, f$diagnostics$usable),
        rows(method, "AIC", f$AIC), rows(method, "max_grad", f$diagnostics$max_abs_grad),
        rows(method, "posdef", f$diagnostics$posdef))
}

safe <- function(expr) tryCatch(expr, error = function(e) NULL)

## ---- one replicate of each experiment ----------------------------------------------
rep_I <- function(d, tr) {
  f <- safe(hww_reg(d$time, d$status))
  if (is.null(f)) return(rows("HWW", "usable", 0))
  ab <- hwsurv:::.delta(function(p) c(p[1], exp(p[2]) - 1, exp(p[3]) - 1), f$par, f$vcov)
  se <- sqrt(pmax(diag(ab$vcov), 0))
  zc <- 1.96; lo <- ab$est - zc * se; hi <- ab$est + zc * se
  shp <- if (lo[2] > 0 && lo[3] > 0) "increasing" else if (hi[2] < 0 && hi[3] < 0) "decreasing" else
         if (hi[2] < 0 && lo[3] > 0) "bathtub" else if (lo[2] > 0 && hi[3] < 0) "unimodal" else "inconclusive"
  S12 <- safe(hwsurv:::.delta(function(p) shww(12, exp(p[1]), exp(p[2]) - 1, exp(p[3]) - 1), f$par, f$vcov))
  rm <- safe(hwsurv:::.delta(function(p) stats::integrate(function(t) shww(t, exp(p[1]), exp(p[2]) - 1, exp(p[3]) - 1), 0, 18)$value, f$par, f$vcov))
  tp <- safe(hww_turning_ci(f))
  rbind(rows("HWW", c("log_lambda", "a", "b"), ab$est, se),
        if (!is.null(S12)) rows("HWW", "S12", S12$est, sqrt(S12$vcov[1, 1])),
        if (!is.null(rm)) rows("HWW", "rmst18", rm$est, sqrt(rm$vcov[1, 1])),
        if (!is.null(tp) && is.finite(tp$t)) rows("HWW", "log_turning", log(tp$t), tp$se_log),
        rows("HWW", "shape_ci", NA, NA, shp),
        rows("HWW", "usable", f$diagnostics$usable), rows("HWW", "posdef", f$diagnostics$posdef),
        rows("HWW", "b_near_minus1", f$diagnostics$boundary[["b_near_minus1"]]))
}

rep_II <- function(d, tr) {
  out <- list()
  f <- safe(hww_reg(d$time, d$status, d$z, effect = "smooth", tM = TM_FIXED))
  if (!is.null(f)) out$h <- rbind(hww_theta_rows("HWW-M2", f, tr),
    rows("HWW-M2", "rmst_diff", hww_rmst(f, TAU)$estimate[3], hww_rmst(f, TAU)$se[3]))
  for (bl in c("weibull", "gamma", "gengamma", "genf", "lnorm", "llogis")) {
    g <- safe(tv_reg(d$time, d$status, d$z, baseline = bl, effect = "smooth", tM = TM_FIXED))
    if (is.null(g)) { out[[bl]] <- rows(paste0(bl, "-M2"), "usable", 0); next }
    r <- safe(hww_rmst(g, TAU))
    out[[bl]] <- rbind(hww_theta_rows(paste0(bl, "-M2"), g, tr),
                       if (!is.null(r)) rows(paste0(bl, "-M2"), "rmst_diff", r$estimate[3], r$se[3]))
  }
  do.call(rbind, out)
}

rep_III <- function(d, tr, cl) {
  out <- list(); x <- if (cl$x_effect != 0) cbind(x = d$x) else NULL
  fit <- function(effect, ...) safe(hww_reg(d$time, d$status, d$z, x = x, effect = effect, ...))
  m0 <- fit("ph"); m1 <- fit("pw", cuts = PW_CUTS); m2r <- fit("tworegime", tM = TM_FIXED)
  m2 <- fit("smooth", tM = TM_FIXED, vcov_type = "sandwich")
  if (!is.null(m0)) out$m0 <- rbind(hww_theta_rows("HWW-M0", m0, tr), hww_extra_rows("HWW-M0", m0, tr, d))
  if (!is.null(m1)) out$m1 <- hww_theta_rows("HWW-M1", m1, tr)
  if (!is.null(m2r)) out$m2r <- rbind(hww_theta_rows("HWW-2R", m2r, tr), hww_extra_rows("HWW-2R", m2r, tr, d))
  if (!is.null(m2)) {
    out$m2 <- rbind(hww_theta_rows("HWW-M2", m2, tr, Vtype = "model"), hww_extra_rows("HWW-M2", m2, tr, d),
                    rows("HWW-M2", "p_K", hww_test_K(m2)$p.value),
                    rows("HWW-M2", "n_roots", hww_cross_analytic(m2$par[hwsurv:::.psi_idx(m2)], m2$spec$kappa, WINDOW)$n))
    out$m2s <- hww_theta_rows("HWW-M2 sandwich", m2, tr)
    if (!is.null(m2r)) out$lr <- rows("HWW-M2", "p_K_LR", stats::pchisq(2 * (m2$logLik - m2r$logLik), 1, lower.tail = FALSE))
  }
  if (cl$exp == "V") {           # robustness experiment: the main methods only
    if (cl$x_effect != 0) {      # also the unadjusted fit
      u <- safe(hww_reg(d$time, d$status, d$z, effect = "smooth", tM = TM_FIXED))
      if (!is.null(u)) out$u <- hww_theta_rows("HWW-M2 unadjusted", u, tr)
    }
  } else {
    m2t3 <- fit("smooth", tM = 3); m3 <- fit("logistic")
    if (!is.null(m2t3)) out$m2t3 <- hww_theta_rows("HWW-M2 (t_M = 3)", m2t3, tr)
    if (!is.null(m3)) {
      out$m3 <- hww_theta_rows("HWW-M3", m3, tr)
      cr <- safe(hww_crossing(m3, upper = WINDOW[2], lower = WINDOW[1]))
      if (!is.null(cr)) out$m3c <- rows("HWW-M3", "crossing", cr$crossing[1], cr$se[1])
    }
    cs <- safe(cox_spline_theta(d)); if (!is.null(cs)) out$cs <- theta_rows("Cox-spline", cs$est, cs$V, tr)
    rp <- safe(rp_theta(d)); if (!is.null(rp)) out$rp <- theta_rows("RP-tvc", rp$est, rp$V, tr)
    rs <- safe(rp_theta(d, anc = list(gamma1 = ~ z, gamma2 = ~ z, gamma3 = ~ z)))
    if (!is.null(rs)) out$rs <- theta_rows("RP-spline-tvc", rs$est, rs$V, tr)
  }
  cp <- safe(cox_pw_theta(d)); if (!is.null(cp)) out$cp <- theta_rows("Cox-PW", cp$est, cp$V, tr)
  pz <- safe(cox.zph(coxph(Surv(time, status) ~ z, d))$table["z", "p"])
  out$gt <- rows("Cox-zph", "p_const", if (is.null(pz)) NA else pz)
  km <- km_rmst_diff(d, TAU); out$km <- rows("KM", "rmst_diff", km["est"], km["se"])
  do.call(rbind, out)
}

## ---- run one design cell over a block of replicates ------------------------------------
run_cell <- function(cell, reps) {
  cl <- CELLS[cell, ]; tr <- cell_truth(cl)
  if (cl$exp == "I") {
    k <- match(cl$scen, DIST$cfg); h0 <- h0_hww(DIST$lambda[k], DIST$a[k], DIST$b[k]); eta <- eta_ph(1)
  } else { h0 <- SCEN[[cl$scen]]$h0; eta <- SCEN[[cl$scen]]$eta }
  tabs <- list(hwsurv:::.H_table(h0), hwsurv:::.H_table(h0, eta))
  res <- lapply(reps, function(r) {
    set.seed(20261210L + 100000L * cell + r)
    d <- hww_sim_data(cl$n, h0, eta, accrual = cl$accrual, study_end = cl$end,
                      dropout_rate = cl$dropout, tables = tabs, x_effect = cl$x_effect)
    x <- switch(cl$exp, I = rep_I(d, tr), II = rep_II(d, tr), rep_III(d, tr, cl))
    cbind(exp = cl$exp, cell = cell, scen = cl$scen, n = cl$n, label = cl$label, rep = r,
          events = sum(d$status), events_late = sum(d$status[d$time > 12]), x)
  })
  do.call(rbind, res)
}

## ---- true values (written once) ----------------------------------------------------------
if (!file.exists("sim_v2_out/truth.rds") && task != "count") {
  truth <- lapply(seq_len(nrow(CELLS)), function(i) cell_truth(CELLS[i, ]))
  saveRDS(list(cells = CELLS, truth = truth, dist = DIST,
               scen = vapply(SCEN, `[[`, "", "name")), "sim_v2_out/truth.rds")
}

## ---- dispatch ---------------------------------------------------------------------------------
if (task == "count") {
  cat(N_TASKS, "\n"); print(aggregate(blocks ~ exp, CELLS, sum))
} else if (task == "pilot") {
  nrep <- if (length(args) > 1) as.integer(args[2]) else 2L
  t0 <- Sys.time(); timing <- list()
  res <- do.call(rbind, lapply(seq_len(nrow(CELLS)), function(cl) {
    t1 <- Sys.time(); x <- run_cell(cl, seq_len(nrep))
    timing[[cl]] <<- data.frame(cell = cl, exp = CELLS$exp[cl], scen = CELLS$scen[cl], n = CELLS$n[cl],
                                sec_per_rep = as.numeric(Sys.time() - t1, units = "secs") / nrep)
    x }))
  saveRDS(res, "sim_v2_out/task_pilot.rds")
  tm <- do.call(rbind, timing); print(tm)
  hrs <- sum(tm$sec_per_rep * CELLS$R) / 3600
  cat("estimated total CPU hours:", round(hrs, 1), " per task (", BLOCK, " reps): max",
      round(max(tm$sec_per_rep) * BLOCK / 60, 1), "min\n")
} else {
  id <- as.integer(task)
  cell <- max(which(CELLS$first_task <= id)); b <- id - CELLS$first_task[cell]
  reps <- b * BLOCK + seq_len(BLOCK)
  t0 <- Sys.time()
  res <- run_cell(cell, reps)
  saveRDS(res, sprintf("sim_v2_out/task_%04d.rds", id))
  cat("task", id, "exp", CELLS$exp[cell], "cell", cell, CELLS$scen[cell], "n", CELLS$n[cell],
      "reps", range(reps), "done in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")
}
