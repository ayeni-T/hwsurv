## =====================================================================
## hwsurv: data-driven choice of the transition time t_M
##   hww_tm_profile  fits the three-regime model over a grid of t_M values
##   hww_tm_average  AIC-weighted model averaging of the anchor log hazard ratios
##   hww_tm_boot     nonparametric bootstrap that repeats the profile-likelihood
##                   selection of t_M inside every resample
## =====================================================================

hww_tm_profile <- function(time, status, z, x = NULL, grid = c(2, 3, 4.5, 6, 9),
                           effect = "smooth", starts = NULL, multistart = TRUE, ...) {
  fits <- lapply(seq_along(grid), function(k) {
    st <- if (!is.null(starts)) starts[[k]] else NULL
    tryCatch(hww_reg(time, status, z, x = x, effect = effect, tM = grid[k],
                     start = st, multistart = multistart, ...),
             error = function(e) NULL)
  })
  ll <- vapply(fits, function(f) if (is.null(f)) -Inf else f$logLik, 0)
  list(grid = grid, fits = fits, logLik = ll,
       best = if (all(!is.finite(ll))) NA_integer_ else which.max(ll))
}

## AIC weights are likelihood weights here (same number of parameters at every t_M).
## Covariance: mixture covariance  sum_k w_k [V_k + (th_k - th_bar)(th_k - th_bar)'].
hww_tm_average <- function(prof, anchors, level = 0.95) {
  ok <- vapply(prof$fits, function(f) !is.null(f), TRUE) & is.finite(prof$logLik)
  if (!any(ok)) stop("no usable fit on the t_M grid")
  ths <- lapply(prof$fits[ok], function(f) hww_theta(f, anchors, level))
  ll <- prof$logLik[ok]; w <- exp(ll - max(ll)); w <- w / sum(w)
  M <- vapply(ths, function(th) th$table$log_hr, numeric(length(anchors)))
  M <- matrix(M, nrow = length(anchors))
  bar <- drop(M %*% w)
  V <- Reduce(`+`, lapply(seq_along(ths), function(k) {
    d <- M[, k] - bar; w[k] * (ths[[k]]$vcov + tcrossprod(d)) }))
  se <- sqrt(pmax(diag(V), 0)); zc <- stats::qnorm(1 - (1 - level) / 2)
  list(table = data.frame(time = anchors, log_hr = bar, se = se, hr = exp(bar),
                          lower = exp(bar - zc * se), upper = exp(bar + zc * se)),
       vcov = V, weights = stats::setNames(w, prof$grid[ok]), level = level)
}

## Bootstrap with re-selection of t_M. Resampling is stratified by arm.
## Returns the selected t_M, the anchor estimates at the selected t_M, percentile
## intervals, and simultaneous intervals from the bootstrap max-|t| statistic.
hww_tm_boot <- function(time, status, z, anchors, grid = c(2, 3, 4.5, 6, 9), B = 200,
                        level = 0.95, seed = 1, x = NULL) {
  prof <- hww_tm_profile(time, status, z, x = x, grid = grid)
  if (is.na(prof$best)) stop("profile failed")
  f0 <- prof$fits[[prof$best]]
  th0 <- hww_theta(f0, anchors)$table$log_hr
  starts <- lapply(prof$fits, function(f) if (is.null(f)) NULL else unname(f$par))
  if (exists(".Random.seed", envir = globalenv())) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()))
  }
  set.seed(seed)
  i0 <- which(z == 0); i1 <- which(z == 1)
  draws <- matrix(NA_real_, B, length(anchors)); sel <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    ii <- c(i0[sample.int(length(i0), replace = TRUE)], i1[sample.int(length(i1), replace = TRUE)])
    pb <- hww_tm_profile(time[ii], status[ii], z[ii], x = if (is.null(x)) NULL else x[ii, , drop = FALSE],
                         grid = grid, starts = starts, multistart = FALSE)
    if (is.na(pb$best)) next
    sel[b] <- grid[pb$best]
    draws[b, ] <- hww_theta(pb$fits[[pb$best]], anchors)$table$log_hr
  }
  okb <- stats::complete.cases(draws); D <- draws[okb, , drop = FALSE]
  sdb <- apply(D, 2, stats::sd); al <- 1 - level
  pct <- apply(D, 2, stats::quantile, c(al / 2, 1 - al / 2), names = FALSE)
  cmax <- stats::quantile(apply(abs(sweep(D, 2, th0)) / rep(sdb, each = nrow(D)), 1, max), level,
                          names = FALSE)
  list(tM = prof$grid[prof$best], estimate = th0, sd = sdb,
       percentile = t(pct), simultaneous = cbind(th0 - cmax * sdb, th0 + cmax * sdb), crit = cmax,
       vcov = stats::cov(D), selected = table(sel), B_ok = sum(okb), draws = D, profile = prof)
}

## AIC-weighted averaging of the anchor log hazard ratios over baselines, each fitted
## with the same effect form and transition time. `fit` is the HWW fit; the other
## baselines are refitted with tv_reg(). Mixture covariance as in hww_tm_average().
hww_baseline_average <- function(fit, anchors,
                                 baselines = c("weibull", "gamma", "lnorm", "llogis", "gengamma", "gompertz"),
                                 level = 0.95) {
  d <- fit$data
  if (is.null(d)) stop("refit with a current hwsurv version: fit$data is missing")
  fl <- list(HWW = fit)
  for (bl in baselines)
    fl[[bl]] <- tryCatch(tv_reg(d$time, d$status, d$z, x = d$x, baseline = bl,
                                effect = fit$effect, tM = fit$spec$tM),
                         error = function(e) NULL)
  fl <- fl[!vapply(fl, is.null, TRUE)]
  aic <- vapply(fl, function(g) g$AIC, 0)
  w <- exp(-(aic - min(aic)) / 2); w <- w / sum(w)
  ths <- lapply(fl, function(g) hww_theta(g, anchors, level))
  M <- matrix(vapply(ths, function(x) x$table$log_hr, numeric(length(anchors))), nrow = length(anchors))
  bar <- drop(M %*% w)
  V <- Reduce(`+`, lapply(seq_along(ths), function(j) w[j] * (ths[[j]]$vcov + tcrossprod(M[, j] - bar))))
  se <- sqrt(pmax(diag(V), 0)); zc <- stats::qnorm(1 - (1 - level) / 2)
  list(table = data.frame(time = anchors, log_hr = bar, se = se, hr = exp(bar),
                          lower = exp(bar - zc * se), upper = exp(bar + zc * se)),
       vcov = V, weights = w, AIC = aic, fits = fl, level = level)
}
