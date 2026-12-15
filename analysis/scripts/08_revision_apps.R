## =====================================================================
## 08_revision_apps.R  -  sensitivity analyses of the applications (SiM revision)
## For each endpoint (array task 1-5):
##   ordering rules (ellipse, max-|Z|, Holm); Scheffe vs sup-|Z| crossing sets on
##   windows starting at 0.5, 1 and 2 months; alternative anchors (1,4,12) and
##   (3,6,18); quadratic-in-log-t and steepness (rho) effect forms; Yang-Prentice
##   model; profile likelihood, model averaging and a bootstrap over t_M selection;
##   reconstruction-time jitter; large-sample information for event requirements;
##   AIC-weighted averaging over seven baselines with the same three-regime effect
## Usage:  Rscript scripts/08_revision_apps.R <1..5>   (writes output/rev_app_<k>.rds)
## =====================================================================
suppressPackageStartupMessages({ library(hwsurv); library(survival) })
has_yp <- requireNamespace("YPmodel", quietly = TRUE)
k <- as.integer(commandArgs(trailingOnly = TRUE)[1]); if (is.na(k)) k <- 1L
B_BOOT <- as.integer(Sys.getenv("B_BOOT", "1000")); N_JIT <- as.integer(Sys.getenv("N_JIT", "200"))
dir.create("output", showWarnings = FALSE)
ext <- function(f) system.file("extdata", f, package = "hwsurv", mustWork = TRUE)
trials <- data.frame(
  key   = c("imvigor211_os", "checkmate057_os", "checkmate057_pfs", "keynote024_pfs", "checkmate017_os"),
  label = c("IMvigor211, OS", "CheckMate 057, OS", "CheckMate 057, PFS", "KEYNOTE-024, PFS", "CheckMate 017, OS"),
  tau   = c(18, 18, 18, 12, 18), stringsAsFactors = FALSE)
tr <- trials[k, ]; d <- read.csv(ext(paste0(tr$key, ".csv")))
ANCH <- c(2, 6, 12); TM <- 6; TM_GRID <- c(1, 1.5, 2, 3, 4, 6, 9, 12)
safe <- function(expr) tryCatch(expr, error = function(e) { message("  ! ", conditionMessage(e)); NULL })
res <- list(trial = tr$label, n = nrow(d), events = sum(d$status))
cat("=====", tr$label, "\n")

rules <- function(th) vapply(c("ellipse", "box", "holm"), function(r) {
  x <- safe(hww_classify(th, rule = r)); if (is.null(x)) NA_character_ else x$pattern }, "")
csets <- function(f) {
  out <- list()
  for (lo in c(0.5, 1, 2)) for (ty in c("scheffe", "supz")) {
    cs <- safe(hww_crossing_set(f, window = c(lo, tr$tau), type = ty))
    if (is.null(cs)) next
    out[[paste(ty, lo)]] <- data.frame(type = ty, lower = lo, supported = cs$crossing_supported,
      direction = cs$direction, crit = cs$band$crit[1],
      set = if (nrow(cs$intervals)) paste(sprintf("%.1f-%.1f", cs$intervals$start, cs$intervals$end), collapse = "; ") else "empty")
  }
  do.call(rbind, out)
}
anch_tab <- function(f, anchors) {
  an <- hww_anchor(f, anchors); si <- hww_simultaneous(an)
  list(table = data.frame(time = anchors, hr = an$table$hr, lower = an$table$lower, upper = an$table$upper,
                          sim_lower = si$table$lower, sim_upper = si$table$upper),
       patterns = rules(an), vcov = an$vcov, crit = si$crit)
}

## ---- primary model and rules ----------------------------------------------------
m2 <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = TM)
res$primary <- anch_tab(m2, ANCH); res$csets <- csets(m2)
for (r in c("ellipse", "box", "holm")) res$contrasts[[r]] <- hww_classify(hww_theta(m2, ANCH), rule = r)$contrasts
## events-scaled contrast covariance (design-stage event requirements)
L <- rbind(c(-1, 1, 0), c(0, -1, 1)); thv <- hww_theta(m2, ANCH)
res$design <- list(C = drop(L %*% thv$table$log_hr), eV = L %*% thv$vcov %*% t(L) * sum(d$status))
cat("primary done\n")

## ---- alternative anchors --------------------------------------------------------
res$anchors_alt <- lapply(list(a1_4_12 = c(1, 4, 12), a3_6_18 = c(3, 6, 18)), function(a) safe(anch_tab(m2, a)))

## ---- other effect forms -----------------------------------------------------------
q <- safe(hww_reg(d$time, d$status, d$z, effect = "quadlog", tM = TM))
if (!is.null(q)) res$quadlog <- c(anch_tab(q, ANCH), list(csets = csets(q), AIC = q$AIC, AIC_3R = m2$AIC,
                                  usable = q$diagnostics$usable))
rh <- safe(hww_reg(d$time, d$status, d$z, effect = "smoothrho", tM = TM, start = c(m2$par, log_rho = 0)))
if (!is.null(rh)) {
  j <- length(rh$par); se <- sqrt(rh$vcov[j, j])
  res$rho <- list(rho = exp(rh$par[j]), lower = exp(rh$par[j] - 1.96 * se), upper = exp(rh$par[j] + 1.96 * se),
                  LR_p = stats::pchisq(2 * (rh$logLik - m2$logLik), 1, lower.tail = FALSE),
                  AIC = rh$AIC, usable = rh$diagnostics$usable,
                  anchors = hww_theta(rh, ANCH)$table, csets = csets(rh))
}
if (has_yp) {
  dd <- data.frame(V1 = d$time, V2 = d$status, V3 = d$z); set.seed(1)
  e <- safe(YPmodel::YPmodel.estimate(dd)); ib <- if (!is.null(e)) safe(YPmodel::YPmodel.IntervalBands(dd, Estimate = e))
  if (!is.null(ib)) {
    X <- sort(d$time); at <- function(v, t) drop(v)[pmax(findInterval(t, X), 1)]
    rng <- c(X[ib$ld2], X[ib$ud2]); tt <- exp(seq(log(max(1, rng[1])), log(min(tr$tau, rng[2])), length.out = 2000))
    Lb <- log(at(ib$low22, tt)); Ub <- log(at(ib$upp22, tt)); above <- which(Lb > 0); below <- which(Ub < 0)
    res$yp <- list(beta = e$beta, anchors = data.frame(time = ANCH, hr = at(ib$hr, ANCH),
                   lower = at(ib$low3, ANCH), upper = at(ib$upp3, ANCH),
                   band_lower = at(ib$low22, ANCH), band_upper = at(ib$upp22, ANCH)),
                   band_range = rng, supported = length(above) && length(below) && min(above) < max(below))
  }
}
cat("effect forms done\n")

## ---- baseline selection and averaging (same three-regime effect) --------------------
fl <- list(HWW = m2)
for (bl in c("weibull", "gamma", "lnorm", "llogis", "gengamma", "gompertz"))
  fl[[bl]] <- safe(tv_reg(d$time, d$status, d$z, baseline = bl, effect = "smooth", tM = TM))
fl <- fl[!vapply(fl, is.null, TRUE)]
aic <- vapply(fl, function(g) g$AIC, 0); w <- exp(-(aic - min(aic)) / 2); w <- w / sum(w)
ths <- lapply(fl, function(g) hww_theta(g, ANCH))
M <- vapply(ths, function(x) x$table$log_hr, numeric(3)); bar <- drop(M %*% w)
V <- Reduce(`+`, lapply(seq_along(ths), function(j) w[j] * (ths[[j]]$vcov + tcrossprod(M[, j] - bar))))
bma <- list(table = data.frame(time = ANCH, log_hr = bar, se = sqrt(diag(V))), vcov = V)
res$baseline_avg <- list(weights = w, AIC = aic,
  usable = vapply(fl, function(g) isTRUE(g$diagnostics$usable), TRUE),
  table = data.frame(time = ANCH, hr = exp(bar), lower = exp(bar - 1.96 * sqrt(diag(V))),
                     upper = exp(bar + 1.96 * sqrt(diag(V)))),
  simultaneous = hww_simultaneous(bma)$table, patterns = rules(bma),
  per_baseline = do.call(rbind, lapply(names(fl), function(b) {
    cs <- safe(hww_crossing_set(fl[[b]], window = c(1, tr$tau)))
    data.frame(baseline = b, weight = w[[b]], AIC = aic[[b]], usable = isTRUE(fl[[b]]$diagnostics$usable),
               supported = if (is.null(cs)) NA else cs$crossing_supported,
               set = if (is.null(cs) || !nrow(cs$intervals)) "empty" else
                 paste(sprintf("%.1f-%.1f", cs$intervals$start, cs$intervals$end), collapse = "; "),
               hr2 = exp(ths[[b]]$table$log_hr[1]), pattern = rules(ths[[b]])[["ellipse"]]) })))
cat("baseline averaging done\n")

## ---- t_M: profile, model averaging, bootstrap with re-selection -------------------
prof <- hww_tm_profile(d$time, d$status, d$z, grid = TM_GRID)
res$profile <- data.frame(tM = TM_GRID, logLik = prof$logLik)
ma <- hww_tm_average(prof, ANCH); res$ma <- list(table = ma$table, weights = ma$weights,
  simultaneous = hww_simultaneous(list(table = ma$table, vcov = ma$vcov))$table, patterns = rules(ma))
t0 <- Sys.time()
bt <- safe(hww_tm_boot(d$time, d$status, d$z, ANCH, grid = TM_GRID, B = B_BOOT, seed = 2026 + k))
if (!is.null(bt)) {
  thb <- list(table = data.frame(time = ANCH, log_hr = bt$estimate), vcov = bt$vcov)
  res$boot <- list(tM = bt$tM, estimate = bt$estimate, sd = bt$sd, percentile = bt$percentile,
                   simultaneous = bt$simultaneous, crit = bt$crit, selected = bt$selected, B_ok = bt$B_ok,
                   patterns = rules(thb), draws = bt$draws)
}
cat("bootstrap done in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")

## ---- reconstruction-time jitter (+/- 0.1 month, about 3 days) ------------------------
set.seed(100 + k)
jit <- do.call(rbind, lapply(seq_len(N_JIT), function(j) {
  tj <- pmax(d$time + stats::runif(nrow(d), -0.1, 0.1), 0.01)
  f <- safe(hww_reg(tj, d$status, d$z, effect = "smooth", tM = TM, start = m2$par, multistart = FALSE))
  if (is.null(f)) return(NULL)
  th <- hww_theta(f, ANCH)$table; cs <- safe(hww_crossing_set(f, window = c(1, tr$tau)))
  cr <- safe(hww_crossing(f, upper = tr$tau, lower = 1))
  data.frame(rep = j, hr2 = th$hr[1], hr6 = th$hr[2], hr12 = th$hr[3],
             supported = if (is.null(cs)) NA else cs$crossing_supported,
             crossing = if (is.null(cr)) NA else cr$crossing[1], pattern = rules(hww_theta(f, ANCH))[["ellipse"]])
}))
res$jitter <- jit
saveRDS(res, sprintf("output/rev_app_%d.rds", k))
cat("saved output/rev_app_", k, ".rds\n", sep = "")
