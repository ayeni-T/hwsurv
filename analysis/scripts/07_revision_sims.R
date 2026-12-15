## =====================================================================
## 07_revision_sims.R  -  additional simulations for the SiM revision
##   A  all effect scenarios (S1-S6, N0-N5), n = 300, 600: HWW-3R with Scheffe and
##      sup-|Z| bands, ellipse / max-|Z| / Holm ordering rules, quadratic-in-log-t
##      comparator (same anchors, rules and bands), Yang-Prentice model (YPmodel),
##      model averaging over t_M; anchor estimates and covariances stored
##   B  t_M misspecified in both directions (true t_M = 3, 6, 9 for N1 and N3,
##      analysis t_M = 6) with model averaging and a bootstrap over t_M selection
##   C  design conditions: cure fraction (30%), heavy administrative censoring,
##      2:1 allocation (S2, N1, N3)
##   D  constancy test and anchor coverage under misspecified baselines (PH effect,
##      true log-normal / log-logistic / Weibull baselines)
##   E  large-sample information for design-stage event requirements
##   F  baseline selection and averaging with a correctly specified effect (N3 family
##      under HWW, log-normal, log-logistic and Weibull baselines)
##   G  crossing stress tests: exact tangency, a close pair of roots, a near miss,
##      roots near either window edge, and a milder double crossing
## Usage:  Rscript scripts/07_revision_sims.R count | pilot [nrep] | <task_id>
## Output: sim_rev_out/task_<id>.rds and sim_rev_out/truth.rds
## =====================================================================
suppressPackageStartupMessages({ library(hwsurv); library(survival) })
has_yp <- requireNamespace("YPmodel", quietly = TRUE)
args <- commandArgs(trailingOnly = TRUE)
task <- if (length(args)) args[1] else "pilot"
OUT <- "sim_rev_out"; dir.create(OUT, showWarnings = FALSE)

THETA_TIMES <- c(2, 6, 12); TM_FIXED <- 6; TAU <- 18; RMST_BREAKS <- c(3, 9)
WINDOWS <- list(w1 = c(1, TAU), w05 = c(0.5, TAU), w2 = c(2, TAU))
TM_GRID <- c(2, 3, 4.5, 6, 9)
ACCRUAL <- 12; STUDY_END <- 24; DROPOUT <- -log(0.9) / 12
NGRID <- 500                                  # band grid (log-spaced) for crossing sets

HWW_BASE <- h0_hww(lambda = 0.21, a = 0.9, b = -0.6)
EFF <- list(
  PH = eta_ph(0.70), Null = eta_ph(1.00),
  Crossing = eta_logistic(1.6, 0.60, tau = 3, r = 4),
  Delayed  = eta_logistic(1.0, 0.55, tau = 3, r = 4),
  Waning   = eta_logistic(0.55, 0.95, tau = 6, r = 3),
  BumpBen  = eta_bump(1.0, 0.4, centre = 6, width = 0.6),
  BumpRev  = eta_bump(1.35, 0.5, centre = 5, width = 0.7))
tb <- function(tm) eta_anchor3(c(1.0, 0.4, 1.0), THETA_TIMES, tm)   # temporary benefit
th <- function(tm) eta_anchor3(c(0.8, 1.5, 0.8), THETA_TIMES, tm)   # temporary harm
dr <- function(tm) eta_anchor3(c(1.4, 0.5, 1.3), THETA_TIMES, tm)   # double reversal
## eta = -a (q - 1/2)^2 + eps on the three-regime transition scale (q = 1/2 at 6 months):
## eps = 0 tangency at 6 months, eps > 0 two close roots, eps < 0 a near miss
eta_quadq <- function(a, eps) {
  sp <- hwsurv:::.effect_spec("smooth", tM = 6)
  function(t) { q <- sp$basis(t)[, 2]; -a * (q - 0.5)^2 + eps }
}
SCEN <- list(
  S1 = list(h0 = HWW_BASE, eta = EFF$PH), S2 = list(h0 = HWW_BASE, eta = EFF$Crossing),
  S3 = list(h0 = HWW_BASE, eta = EFF$Delayed), S4 = list(h0 = HWW_BASE, eta = EFF$Waning),
  S5 = list(h0 = h0_weibull(1.3, 11.9), eta = EFF$Crossing),
  S6 = list(h0 = h0_loglogistic(2.0, 9), eta = EFF$Crossing),
  N0 = list(h0 = HWW_BASE, eta = EFF$Null),
  N1 = list(h0 = HWW_BASE, eta = tb(6)), N2 = list(h0 = HWW_BASE, eta = th(6)),
  N3 = list(h0 = HWW_BASE, eta = dr(6)),
  N4 = list(h0 = HWW_BASE, eta = EFF$BumpBen), N5 = list(h0 = HWW_BASE, eta = EFF$BumpRev),
  N1_tM3 = list(h0 = HWW_BASE, eta = tb(3)), N1_tM9 = list(h0 = HWW_BASE, eta = tb(9)),
  N3_tM3 = list(h0 = HWW_BASE, eta = dr(3)), N3_tM9 = list(h0 = HWW_BASE, eta = dr(9)),
  S2_cure = list(h0 = h0_cure_hww(0.21, 0.9, -0.6, 0.3), eta = EFF$Crossing),
  N1_cure = list(h0 = h0_cure_hww(0.21, 0.9, -0.6, 0.3), eta = tb(6)),
  N3_cure = list(h0 = h0_cure_hww(0.21, 0.9, -0.6, 0.3), eta = dr(6)),
  PH_lnorm  = list(h0 = h0_base("lnorm", c(log(8), log(0.9))), eta = EFF$PH),
  PH_llogis = list(h0 = h0_loglogistic(2.0, 9), eta = EFF$PH),
  PH_weib   = list(h0 = h0_weibull(1.3, 11.9), eta = EFF$PH),
  N3_lnorm  = list(h0 = h0_base("lnorm", c(log(8), log(0.9))), eta = dr(6)),
  N3_llogis = list(h0 = h0_loglogistic(2.0, 9), eta = dr(6)),
  N3_weib   = list(h0 = h0_weibull(1.3, 11.9), eta = dr(6)),
  T_tangent = list(h0 = HWW_BASE, eta = eta_quadq(3.84, 0), zeros = 6),
  T_pair    = list(h0 = HWW_BASE, eta = eta_quadq(3.84, 0.03)),
  T_miss    = list(h0 = HWW_BASE, eta = eta_quadq(3.84, -0.03)),
  E_early   = list(h0 = HWW_BASE, eta = eta_logistic(1.3, 0.7, tau = 1.4, r = 4)),
  E_late    = list(h0 = HWW_BASE, eta = eta_logistic(0.7, 1.3, tau = 14.8, r = 4)),
  N3_mild   = list(h0 = HWW_BASE, eta = eta_anchor3(c(1.15, 0.8, 1.15), THETA_TIMES, 6)))

mk <- function(exp, scen, n, R, block, accrual = ACCRUAL, end = STUDY_END, dropout = DROPOUT,
               p_treat = 0.5, label = "")
  data.frame(exp = exp, scen = scen, n = n, R = R, block = block, accrual = accrual, end = end,
             dropout = dropout, p_treat = p_treat, label = label, stringsAsFactors = FALSE)
MAIN <- c("S1", "S2", "S3", "S4", "S5", "S6", "N0", "N1", "N2", "N3", "N4", "N5")
CELLS <- rbind(
  do.call(rbind, lapply(c(300, 600), function(n) do.call(rbind, lapply(MAIN, function(s) mk("A", s, n, 500, 25))))),
  do.call(rbind, lapply(c("N1", "N1_tM3", "N1_tM9", "N3", "N3_tM3", "N3_tM9"), function(s) mk("B", s, 300, 200, 4))),
  do.call(rbind, lapply(c("S2", "N1", "N3"), function(s) rbind(
    mk("C", paste0(s, "_cure"), 300, 500, 25, label = "cure fraction 30%"),
    mk("C", s, 300, 500, 25, accrual = 18, end = 21, dropout = -log(0.8) / 12, label = "heavy censoring"),
    mk("C", s, 300, 500, 25, p_treat = 2 / 3, label = "2:1 allocation")))),
  do.call(rbind, lapply(c(300, 600), function(n) do.call(rbind, lapply(c("PH_lnorm", "PH_llogis", "PH_weib"),
    function(s) mk("D", s, n, 500, 25))))),
  mk("E", "info", 20000, 1, 1),
  do.call(rbind, lapply(c(300, 600), function(n) do.call(rbind, lapply(c("N3", "N3_lnorm", "N3_llogis", "N3_weib"),
    function(s) mk("F", s, n, 500, 20))))),
  do.call(rbind, lapply(c(300, 600), function(n) do.call(rbind, lapply(
    c("T_tangent", "T_pair", "T_miss", "E_early", "E_late", "N3_mild"), function(s) mk("G", s, n, 500, 25))))))
CELLS$cell <- seq_len(nrow(CELLS))
CELLS$blocks <- ceiling(CELLS$R / CELLS$block)
CELLS$first_task <- cumsum(c(1, head(CELLS$blocks, -1)))
N_TASKS <- sum(CELLS$blocks)

cell_truth <- function(cl) {
  if (cl$exp == "E") return(NULL)
  sc <- SCEN[[cl$scen]]
  hww_truth(sc$h0, sc$eta, THETA_TIMES, TAU, window = WINDOWS$w1, breaks = c(RMST_BREAKS, TAU))
}
zeros_in <- function(sc, w) {
  if (!is.null(sc$zeros)) return(sc$zeros[sc$zeros >= w[1] & sc$zeros <= w[2]])   # tangency
  tt <- exp(seq(log(w[1]), log(w[2]), length.out = 20000)); e <- sc$eta(tt)
  tt[which(diff(sign(e)) != 0)]
}

## ---- output helpers -----------------------------------------------------------
rows <- function(method, quantity, value, se = NA_real_, txt = NA_character_)
  data.frame(method = method, quantity = quantity, value = as.numeric(value), se = as.numeric(se),
             txt = as.character(txt), stringsAsFactors = FALSE)
safe <- function(expr) tryCatch(expr, error = function(e) NULL)
vrows <- function(method, V) rows(method, c("v11", "v12", "v13", "v22", "v23", "v33"), V[upper.tri(V, TRUE)][c(1, 2, 4, 3, 5, 6)])

## anchors, covariance and every rule computed from (est, V)
theta_block <- function(method, est, V, truth) {
  se <- sqrt(pmax(diag(V), 0))
  ok <- all(is.finite(est)) && all(is.finite(V)) && all(se > 0)
  out <- rows(method, paste0("theta", THETA_TIMES), est, se)
  if (!ok) return(rbind(out, rows(method, "finite", 0)))
  thl <- list(table = data.frame(time = THETA_TIMES, log_hr = est), vcov = V)
  si <- safe(hww_simultaneous(thl, nsim = 2e4))
  pats <- vapply(c("ellipse", "box", "holm"), function(r) {
    x <- safe(hww_classify(thl, rule = r)); if (is.null(x)) "inconclusive" else x$pattern }, "")
  W <- safe(hww_contrast(thl))
  rbind(out, vrows(method, V), rows(method, "finite", 1),
        rows(method, "cover_marginal", all(abs(est - truth) <= 1.96 * se)),
        rows(method, "cover_simultaneous", if (is.null(si)) NA else all(abs(est - truth) <= si$crit * se)),
        rows(method, paste0("pattern_", names(pats)), NA, NA, pats),
        rows(method, "p_const", if (is.null(W)) NA else W$p.value))
}

## crossing sets (Scheffe, sup-|Z|) on three windows for a linear-in-psi fit
cset_block <- function(method, f, sc) {
  out <- list()
  for (wn in names(WINDOWS)) for (ty in c("scheffe", "supz")) {
    w <- WINDOWS[[wn]]
    cs <- safe(hww_crossing_set(f, window = w, ngrid = NGRID, type = ty))
    if (is.null(cs)) next
    bd <- cs$band; inset <- bd$lower <= 0 & bd$upper >= 0
    z <- zeros_in(sc, w)
    covz <- if (!length(z)) NA else all(vapply(z, function(t0) inset[which.min(abs(log(bd$time) - log(t0)))], TRUE))
    len <- sum(diff(log(bd$time))[inset[-1] & inset[-length(inset)]]) / diff(log(w))
    tag <- paste(ty, wn, sep = "_")
    out[[tag]] <- rbind(rows(method, paste0("cset_cover_", tag), covz),
                        rows(method, paste0("cset_frac_", tag), len),
                        rows(method, paste0("cset_supp_", tag), cs$crossing_supported, NA, cs$direction),
                        rows(method, paste0("crit_", tag), bd$crit[1]))
  }
  do.call(rbind, out)
}

fit_block <- function(method, f, truth, sc, extra = TRUE) {
  th <- hww_theta(f, THETA_TIMES)
  dg <- f$diagnostics
  out <- rbind(theta_block(method, th$table$log_hr, th$vcov, truth),
               rows(method, "usable", dg$usable), rows(method, "max_grad", dg$max_abs_grad),
               rows(method, "min_eigen", dg$min_eigen), rows(method, "max_se", dg$max_se),
               rows(method, "boundary_any", any(dg$boundary)), rows(method, "posdef", dg$posdef),
               rows(method, "AIC", f$AIC))
  if (!extra) return(out)
  cr <- safe(hww_crossing(f, upper = TAU, lower = 1))
  rm <- safe(hww_rmst_intervals(f, c(RMST_BREAKS, TAU)))
  fine <- safe(hww_crossing_set(f, window = WINDOWS$w1, ngrid = 10000))
  rbind(out, cset_block(method, f, sc),
        if (!is.null(fine)) rows(method, "cset_supp_scheffe_w1_fine", fine$crossing_supported),
        rows(method, "n_roots", if (is.null(cr) || is.na(cr$crossing[1])) 0 else nrow(cr)),
        if (!is.null(cr)) rows(method, "crossing", cr$crossing[1], cr$se[1]),
        if (!is.null(rm)) rows(method, c("rmst_0_3", "rmst_3_9", "rmst_9_18", "rmst_diff"), rm$estimate, rm$se))
}

## ---- Yang-Prentice (2005) semiparametric model via YPmodel -----------------------
yp_block <- function(d, truth, sc) {
  if (!has_yp) return(NULL)
  dd <- data.frame(V1 = d$time, V2 = d$status, V3 = d$z)
  e <- safe(suppressWarnings(YPmodel::YPmodel.estimate(dd)))
  if (is.null(e)) return(rows("YP", "finite", 0))
  ib <- safe(suppressWarnings(YPmodel::YPmodel.IntervalBands(dd, Estimate = e)))
  if (is.null(ib)) return(rows("YP", "finite", 0))
  X <- sort(d$time); hr <- drop(ib$hr); lo <- drop(ib$low22); up <- drop(ib$upp22)
  lp <- drop(ib$low3); upw <- drop(ib$upp3); rng <- c(X[ib$ld2], X[ib$ud2])
  at <- function(v, t) v[pmax(findInterval(t, X), 1)]
  est <- log(at(hr, THETA_TIMES)); se <- (log(at(upw, THETA_TIMES)) - log(at(lp, THETA_TIMES))) / (2 * 1.96)
  inb <- THETA_TIMES >= rng[1] & THETA_TIMES <= rng[2]
  cov_band <- all(inb) && all(truth >= log(at(lo, THETA_TIMES)) & truth <= log(at(up, THETA_TIMES)))
  out <- list(rows("YP", paste0("theta", THETA_TIMES), est, se), rows("YP", "finite", all(is.finite(est))),
              rows("YP", "cover_marginal", all(abs(est - truth) <= 1.96 * se)),
              rows("YP", "cover_simultaneous", cov_band), rows("YP", "band_range", rng),
              rows("YP", "beta", e$beta))
  for (wn in names(WINDOWS)) {
    w <- c(max(WINDOWS[[wn]][1], rng[1]), min(WINDOWS[[wn]][2], rng[2]))
    if (w[2] <= w[1]) next
    tt <- exp(seq(log(w[1]), log(w[2]), length.out = NGRID))
    L <- log(at(lo, tt)); U <- log(at(up, tt)); inset <- L <= 0 & U >= 0
    z <- zeros_in(sc, WINDOWS[[wn]])
    covz <- if (!length(z)) NA else all(vapply(z, function(t0) {
      if (t0 < w[1] || t0 > w[2]) return(FALSE); inset[which.min(abs(log(tt) - log(t0)))] }, TRUE))
    above <- which(L > 0); below <- which(U < 0)
    supp <- length(above) && length(below) && (min(above) < max(below) || min(below) < max(above))
    len <- sum(diff(log(tt))[inset[-1] & inset[-length(inset)]]) / diff(log(WINDOWS[[wn]]))
    out[[wn]] <- rbind(rows("YP", paste0("cset_cover_band_", wn), covz), rows("YP", paste0("cset_frac_band_", wn), len),
                       rows("YP", paste0("cset_supp_band_", wn), supp))
  }
  do.call(rbind, out)
}

## ---- one replicate ------------------------------------------------------------------
rep_A <- function(d, tr, sc, cl, boot = FALSE) {
  out <- list(); truth <- tr$log_hr
  prof <- safe(hww_tm_profile(d$time, d$status, d$z, grid = TM_GRID))
  m2 <- if (!is.null(prof)) prof$fits[[match(TM_FIXED, TM_GRID)]] else NULL
  if (!is.null(m2)) out$m2 <- fit_block("HWW-3R", m2, truth, sc)
  for (s in c(3, 9)) { fs <- if (!is.null(prof)) prof$fits[[match(s, TM_GRID)]] else NULL
    if (!is.null(fs)) out[[paste0("s", s)]] <- fit_block(paste0("HWW-3R (s = ", s, ")"), fs, truth, sc,
                                                          extra = cl$exp == "G") }
  if (cl$exp %in% c("A", "C")) {
    q <- safe(hww_reg(d$time, d$status, d$z, effect = "quadlog", tM = TM_FIXED))
    if (!is.null(q)) out$q <- fit_block("QuadLog", q, truth, sc)
    out$yp <- safe(yp_block(d, truth, sc))
  }
  if (!is.null(prof) && !is.na(prof$best)) {
    ma <- safe(hww_tm_average(prof, THETA_TIMES))
    if (!is.null(ma)) out$ma <- rbind(theta_block("HWW-3R MA", ma$table$log_hr, ma$vcov, truth),
                                      rows("HWW-3R MA", "w_tM6", ma$weights[as.character(TM_FIXED)]))
    sel <- prof$fits[[prof$best]]
    out$sel <- rbind(fit_block("HWW-3R selected", sel, truth, sc, extra = FALSE),
                     rows("HWW-3R selected", "tM", TM_GRID[prof$best]))
  }
  if (boot) {
    bt <- safe(hww_tm_boot(d$time, d$status, d$z, THETA_TIMES, grid = TM_GRID, B = 200, seed = sum(d$time * 1e3) %% 1e6))
    if (!is.null(bt)) out$bt <- rbind(
      rows("HWW-3R boot", paste0("theta", THETA_TIMES), bt$estimate, bt$sd),
      rows("HWW-3R boot", "cover_marginal", all(truth >= bt$percentile[, 1] & truth <= bt$percentile[, 2])),
      rows("HWW-3R boot", "cover_simultaneous", all(truth >= bt$simultaneous[, 1] & truth <= bt$simultaneous[, 2])),
      rows("HWW-3R boot", "tM", bt$tM), rows("HWW-3R boot", "B_ok", bt$B_ok),
      vrows("HWW-3R boot", bt$vcov))
  }
  if (cl$exp == "F") {
    fl <- list(HWW = m2)
    for (bl in c("weibull", "gamma", "lnorm", "llogis", "gengamma"))
      fl[[bl]] <- safe(tv_reg(d$time, d$status, d$z, baseline = bl, effect = "smooth", tM = TM_FIXED))
    fl <- fl[!vapply(fl, is.null, TRUE)]
    ths <- lapply(fl, function(g) hww_theta(g, THETA_TIMES))
    aic <- vapply(fl, function(g) g$AIC, 0)
    for (bl in names(fl)) out[[paste0("b_", bl)]] <- rbind(
      theta_block(paste0("base ", bl), ths[[bl]]$table$log_hr, ths[[bl]]$vcov, truth),
      rows(paste0("base ", bl), "AIC", aic[[bl]]))
    w <- exp(-(aic - min(aic)) / 2); w <- w / sum(w)
    M <- vapply(ths, function(x) x$table$log_hr, numeric(3)); bar <- drop(M %*% w)
    V <- Reduce(`+`, lapply(seq_along(ths), function(j) w[j] * (ths[[j]]$vcov + tcrossprod(M[, j] - bar))))
    out$bma <- rbind(theta_block("base AIC-average", bar, V, truth), rows("base AIC-average", paste0("w_", names(w)), w))
    b <- names(which.min(aic))
    out$bsel <- rbind(theta_block("base AIC-selected", ths[[b]]$table$log_hr, ths[[b]]$vcov, truth),
                      rows("base AIC-selected", "selected", NA, NA, b))
  }
  if (cl$exp == "D") {
    for (bl in c("weibull", "llogis", "lnorm", "gengamma")) {
      g <- safe(tv_reg(d$time, d$status, d$z, baseline = bl, effect = "smooth", tM = TM_FIXED))
      if (is.null(g)) { out[[bl]] <- rows(paste0(bl, "-3R"), "finite", 0); next }
      thg <- hww_theta(g, THETA_TIMES)
      out[[bl]] <- rbind(theta_block(paste0(bl, "-3R"), thg$table$log_hr, thg$vcov, truth),
                         rows(paste0(bl, "-3R"), "AIC", g$AIC))
    }
    pz <- safe(cox.zph(coxph(Surv(time, status) ~ z, d))$table["z", "p"])
    out$gt <- rows("Cox-zph", "p_const", if (is.null(pz)) NA else pz)
  }
  do.call(rbind, out)
}

## large-sample information: n * Var(contrasts) for design-stage event counts
rep_E <- function() {
  res <- list()
  for (s in c("S2", "S3", "S4", "N1", "N2", "N3", "N4", "N5")) {
    sc <- SCEN[[s]]; set.seed(7)
    d <- hww_sim_data(20000, sc$h0, sc$eta, dropout_rate = DROPOUT)
    f <- safe(hww_reg(d$time, d$status, d$z, effect = "smooth", tM = TM_FIXED))
    if (is.null(f)) next
    thv <- hww_theta(f, THETA_TIMES); L <- rbind(c(-1, 1, 0), c(0, -1, 1))
    VC <- L %*% thv$vcov %*% t(L) * sum(d$status)
    res[[s]] <- data.frame(scen = s, events = sum(d$status), n = nrow(d),
                           C_EM = sum(L[1, ] * sc$eta(THETA_TIMES)), C_ML = sum(L[2, ] * sc$eta(THETA_TIMES)),
                           eV11 = VC[1, 1], eV12 = VC[1, 2], eV22 = VC[2, 2])
  }
  do.call(rbind, res)
}

run_cell <- function(cell, reps) {
  cl <- CELLS[cell, ]
  if (cl$exp == "E") return(rep_E())
  tr <- cell_truth(cl); sc <- SCEN[[cl$scen]]
  tabs <- list(hwsurv:::.H_table(sc$h0), hwsurv:::.H_table(sc$h0, sc$eta))
  res <- lapply(reps, function(r) {
    set.seed(20261214L + 100000L * cell + r)
    d <- hww_sim_data(cl$n, sc$h0, sc$eta, p_treat = cl$p_treat, accrual = cl$accrual,
                      study_end = cl$end, dropout_rate = cl$dropout, tables = tabs)
    x <- rep_A(d, tr, sc, cl, boot = cl$exp == "B")
    if (is.null(x)) return(NULL)
    cbind(exp = cl$exp, cell = cell, scen = cl$scen, n = cl$n, label = cl$label, rep = r,
          events = sum(d$status), events_late = sum(d$status[d$time > 12]), x)
  })
  do.call(rbind, res)
}

if (!file.exists(file.path(OUT, "truth.rds")) && task != "count") {
  truth <- lapply(seq_len(nrow(CELLS)), function(i) cell_truth(CELLS[i, ]))
  saveRDS(list(cells = CELLS, truth = truth, has_yp = has_yp), file.path(OUT, "truth.rds"))
}

if (task == "count") {
  cat(N_TASKS, "tasks\n"); print(aggregate(blocks ~ exp, CELLS, sum))
} else if (task == "pilot") {
  nrep <- if (length(args) > 1) as.integer(args[2]) else 1L
  pick <- if (length(args) > 2) as.integer(strsplit(args[3], ",")[[1]]) else
    CELLS$cell[!duplicated(CELLS$exp)]
  tm <- do.call(rbind, lapply(pick, function(cl) {
    t1 <- Sys.time(); x <- run_cell(cl, seq_len(if (CELLS$exp[cl] == "E") 1 else nrep))
    saveRDS(x, file.path(OUT, sprintf("pilot_cell%03d.rds", cl)))
    data.frame(cell = cl, exp = CELLS$exp[cl], scen = CELLS$scen[cl], n = CELLS$n[cl],
               sec_per_rep = as.numeric(Sys.time() - t1, units = "secs") / nrep)
  }))
  print(tm); cat("YPmodel available:", has_yp, "\n")
} else {
  id <- as.integer(task)
  cell <- max(which(CELLS$first_task <= id)); b <- id - CELLS$first_task[cell]
  reps <- b * CELLS$block[cell] + seq_len(CELLS$block[cell]); reps <- reps[reps <= CELLS$R[cell]]
  t0 <- Sys.time()
  res <- run_cell(cell, reps)
  saveRDS(res, file.path(OUT, sprintf("task_%04d.rds", id)))
  cat("task", id, "exp", CELLS$exp[cell], "cell", cell, CELLS$scen[cell], "n", CELLS$n[cell],
      "reps", range(reps), "done in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")
}
