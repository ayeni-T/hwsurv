## =====================================================================
## hwsurv: joint finite-time inference, pattern classification,
## simultaneous bands, crossing sets and absolute survival summaries
## =====================================================================

## ---- Lambert W, lower branch W_{-1}(x), x in [-1/e, 0) ---------------
#' @rdname hww_q
#' @export
lambertWm1 <- function(x) {
  vapply(x, function(xx) {
    if (!is.finite(xx) || xx < -exp(-1) - 1e-15 || xx >= 0) return(NA_real_)
    if (xx <= -exp(-1) + 1e-15) return(-1)
    p <- -sqrt(2 * (1 + exp(1) * xx))
    w <- if (xx < -0.25) -1 + p - p^2 / 3 + 11 / 72 * p^3 else {
      l1 <- log(-xx); l2 <- log(-l1); l1 - l2 + l2 / l1 }
    for (i in 1:100) {                     # Halley iterations
      ew <- exp(w); f <- w * ew - xx
      wn <- w - f / (ew * (w + 1) - (w + 2) * f / (2 * w + 2))
      if (abs(wn - w) < 1e-15 * (1 + abs(wn))) { w <- wn; break }
      w <- wn
    }
    w
  }, 0)
}

## solve q(z) = r for z > 0, r in (0, 1): z = -W_{-1}(-r e^{-r}) - r
#' @rdname hww_q
#' @export
hww_qinv <- function(r) {
  out <- rep(NA_real_, length(r)); ok <- is.finite(r) & r > 0 & r < 1
  out[ok] <- -lambertWm1(-r[ok] * exp(-r[ok])) - r[ok]
  out
}

## ---- baseline turning point with delta-method SE ----------------------
#' Turning point of the fitted baseline hazard
#'
#' Delta-method interval for the turning point of a bathtub or unimodal HWW
#' baseline hazard, computed for the log turning point and back-transformed.
#'
#' @param fit A fit from \code{\link{hww_reg}}.
#' @param level Confidence level.
#' @return Data frame with the shape, turning time \code{t}, standard error on
#'   the log scale and limits.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' hww_turning_ci(fit)
#' @export
hww_turning_ci <- function(fit, level = 0.95) {
  f <- function(par) {
    th <- .unpack(par, fit$p, fit$spec)
    r <- th$b / (th$b - th$a)
    log(hww_qinv(r) / th$lambda)
  }
  bl <- hww_baseline(fit)
  shape <- hww_shape(bl["a"], bl["b"])
  if (!shape %in% c("bathtub", "unimodal"))
    return(data.frame(shape = shape, t = NA, se = NA, lower = NA, upper = NA))
  d <- .delta(f, fit$par, fit$vcov); zc <- stats::qnorm(1 - (1 - level) / 2)
  se <- sqrt(d$vcov[1, 1])
  data.frame(shape = shape, t = exp(d$est), se_log = se,
             lower = exp(d$est - zc * se), upper = exp(d$est + zc * se))
}

## ---- shape of the smooth (three-regime) log hazard ratio ---------------
## eta = beta0 + D q + 4K q(1 - q); interior extremum iff K != 0 and |D| < 4|K|
#' @rdname hww_crossing
#' @export
hww_effect_shape <- function(psi, kappa, tol = 1e-10) {
  b0 <- psi[1]; D <- psi[2]; K <- if (length(psi) > 2) psi[3] else 0
  if (abs(D) < tol && abs(K) < tol) return(list(shape = "constant", t_ext = NA, eta_ext = NA))
  if (abs(K) > tol && abs(D) < 4 * abs(K)) {
    qs <- 0.5 + D / (8 * K); te <- hww_qinv(qs) / kappa
    return(list(shape = if (K > 0) "interior maximum" else "interior minimum",
                t_ext = te, eta_ext = b0 + D * qs + 4 * K * qs * (1 - qs)))
  }
  ## q falls with t, so d eta/dt has the sign of -(D + 4K - 8Kq)
  list(shape = if (D > 0) "decreasing" else "increasing", t_ext = NA, eta_ext = NA)
}

## ---- analytic crossing roots (two- and three-regime models) ------------
#' @rdname hww_crossing
#' @export
hww_cross_analytic <- function(psi, kappa, window = c(0, Inf), tol = 1e-10) {
  b0 <- psi[1]; D <- psi[2]; K <- if (length(psi) > 2) psi[3] else 0
  qr <- if (abs(K) < tol) {
    if (abs(D) < tol) numeric(0) else -b0 / D
  } else {
    disc <- (D + 4 * K)^2 + 16 * K * b0
    if (disc < -tol) numeric(0)
    else if (abs(disc) <= tol) structure((D + 4 * K) / (8 * K), tangent = TRUE)
    else ((D + 4 * K) + c(-1, 1) * sqrt(disc)) / (8 * K)
  }
  tangent <- isTRUE(attr(qr, "tangent"))
  qr <- as.numeric(qr); qr <- qr[qr > 0 & qr < 1]
  tt <- sort(hww_qinv(qr) / kappa)
  tt <- tt[tt >= window[1] & tt <= window[2]]
  list(times = tt, tangent = tangent, n = if (tangent) 0L else length(tt))
}

## ---- finite-time anchors: theta = A psi and the inverse map -------------
#' @rdname hww_theta
#' @export
hww_anchor <- function(fit, anchors, level = 0.95) {
  th <- hww_theta(fit, anchors, level)
  A <- th$A
  out <- th
  if (!is.null(A) && nrow(A) == ncol(A)) {
    Ainv <- solve(A)
    out$Ainv <- Ainv
    out$cond <- kappa(A, exact = TRUE)
    B <- fit$spec$basis
    ## eta(t) written in terms of the anchor log hazard ratios
    out$eta_from_theta <- function(t, theta = th$table$log_hr) drop(B(t) %*% Ainv %*% theta)
  }
  out
}

## ---- simultaneous intervals for finite-time log hazard ratios ----------
## max-|Z| critical value from the estimated correlation (Monte Carlo with a
## fixed seed that leaves the caller's RNG untouched) and the chi-square region
.maxz_crit <- function(R, level, nsim = 2e5, seed = 20261210) {
  if (exists(".Random.seed", envir = globalenv())) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()))
  } else on.exit(rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  k <- nrow(R)
  ev <- eigen(R, symmetric = TRUE)
  L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), k)
  Z <- matrix(stats::rnorm(nsim * k), nsim) %*% t(L)
  stats::quantile(apply(abs(Z), 1, max), level, names = FALSE)
}

.supz_crit <- function(B, V, se, level, nsim = 1e4, seed = 20261214) {
  if (exists(".Random.seed", envir = globalenv())) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()))
  } else on.exit(rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  ev <- eigen((V + t(V)) / 2, symmetric = TRUE)
  L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), ncol(V))
  P <- matrix(stats::rnorm(nsim * ncol(V)), nsim) %*% t(L)      # draws of psi - psi_hat
  ok <- se > 0
  M <- abs(P %*% t(B[ok, , drop = FALSE])) / rep(se[ok], each = nsim)
  stats::quantile(apply(M, 1, max), level, names = FALSE)
}

#' @rdname hww_theta
#' @export
hww_simultaneous <- function(theta, level = 0.95, nsim = 2e5) {
  est <- theta$table$log_hr; V <- theta$vcov; se <- sqrt(diag(V))
  R <- stats::cov2cor(V)
  cmax <- .maxz_crit(R, level, nsim)
  k <- length(est)
  tab <- data.frame(time = theta$table$time, log_hr = est, se = se, hr = exp(est),
                    lower = exp(est - cmax * se), upper = exp(est + cmax * se))
  region <- function(theta0) {
    d <- est - theta0
    drop(t(d) %*% MASS_ginv(V, 1e-10) %*% d) <= stats::qchisq(level, k)
  }
  list(table = tab, crit = cmax, chisq_crit = stats::qchisq(level, k),
       in_region = region, level = level)
}

## ---- uncertainty-aware classification of the anchor ordering -----------
## C = (theta_M - theta_E, theta_L - theta_M). A definite pattern is reported only
## when the whole confidence region for C lies in one open quadrant.
## rule "ellipse": chi^2_2 region (its projection on axis j is C_j +/- sqrt(c V_jj));
## rule "box": simultaneous max-|Z| intervals for the two contrasts.
## rule "holm": step-down (Holm) directional claims; the larger |Z| is compared with
## z_{1-alpha/4}, the other with z_{1-alpha/2}; a pattern needs both claims.
#' Classification of the ordering of anchor hazard ratios
#'
#' Classifies the ordering of three anchor hazard ratios as decreasing,
#' increasing, intermediate minimum or intermediate maximum from the contrasts
#' \eqn{C_{EM} = \theta_M - \theta_E} and \eqn{C_{ML} = \theta_L - \theta_M}, or
#' reports it as inconclusive. The \code{"ellipse"} rule declares an ordering
#' when the \eqn{\chi^2_2} confidence ellipse lies in one open quadrant; the
#' \code{"box"} rule uses max-|Z| simultaneous intervals for the two contrasts;
#' and the \code{"holm"} rule applies Holm's procedure. The ellipse and box rules
#' asymptotically control the unconditional probability of an incorrect
#' definitive classification; for the Holm rule the control is pointwise.
#' \code{hww_true_pattern} gives the ordering of known log hazard ratios.
#'
#' @param theta For \code{hww_classify}, output of \code{\link{hww_theta}} with
#'   three anchors; for \code{hww_true_pattern}, a numeric vector of three log
#'   hazard ratios.
#' @param level Confidence level.
#' @param rule Classification rule.
#' @param tol Tolerance for equality.
#' @return \code{hww_classify}: list with \code{pattern}, the contrast table,
#'   their covariance, critical values, \code{rule} and \code{level}.
#'   \code{hww_true_pattern}: a character string.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' th <- hww_theta(fit, c(2, 6, 12))
#' hww_classify(th, rule = "ellipse")$pattern
#' hww_classify(th, rule = "holm")$pattern
#' hww_true_pattern(log(c(1.4, 0.5, 1.3)))
#' @export
hww_classify <- function(theta, level = 0.95, rule = c("ellipse", "box", "holm")) {
  rule <- match.arg(rule)
  stopifnot(length(theta$table$log_hr) == 3)
  L <- rbind(c(-1, 1, 0), c(0, -1, 1))
  C <- drop(L %*% theta$table$log_hr); VC <- L %*% theta$vcov %*% t(L)
  se <- sqrt(diag(VC)); al <- 1 - level
  crit <- switch(rule,
    ellipse = rep(sqrt(stats::qchisq(level, 2)), 2),
    box = rep(.maxz_crit(stats::cov2cor(VC), level), 2),
    holm = { z <- abs(C / se); cc <- rep(stats::qnorm(1 - al / 2), 2)
             if (all(is.finite(z))) cc[which.max(z)] <- stats::qnorm(1 - al / 4); cc })
  lo <- C - crit * se; hi <- C + crit * se
  sgn <- ifelse(lo > 0, 1, ifelse(hi < 0, -1, 0))
  sgn[!is.finite(lo) | !is.finite(hi)] <- 0      # non-estimable contrast: no definite answer
  pattern <- if (any(sgn == 0)) "inconclusive" else
    switch(paste(sgn, collapse = ","),
           "-1,-1" = "decreasing", "1,1" = "increasing",
           "-1,1" = "intermediate minimum", "1,-1" = "intermediate maximum")
  list(pattern = pattern, contrasts = data.frame(contrast = c("C_EM", "C_ML"),
       estimate = C, se = se, lower = lo, upper = hi),
       vcov = VC, crit = crit, rule = rule, level = level)
}

## the true pattern of three anchor values (for simulation)
#' @rdname hww_classify
#' @export
hww_true_pattern <- function(theta, tol = 1e-8) {
  C <- diff(theta)
  if (any(abs(C) < tol)) return("boundary")
  switch(paste(sign(C), collapse = ","),
         "-1,-1" = "decreasing", "1,1" = "increasing",
         "-1,1" = "intermediate minimum", "1,-1" = "intermediate maximum")
}

## ---- simultaneous band for eta(t) --------------------------------------
## For effects linear in psi (ph, pw, tworegime, smooth) the Scheffe band with
## critical value sqrt(chi^2_k) covers eta(.) simultaneously over all t.
## type "supz": critical value of sup_t |Z(t)| over the supplied grid of times,
## simulated from N(0, V) of psi (narrower than Scheffe on a bounded window).
#' Simultaneous bands and zero-location sets for the log hazard ratio
#'
#' \code{hww_band} gives pointwise intervals, the Scheffe band, which covers the
#' log hazard ratio over all times, or the narrower sup-|Z| band, whose critical
#' value is simulated on the supplied times. \code{hww_crossing_set} evaluates a
#' band on a log-spaced grid in \code{window} and returns the zero-location set
#' (times at which the band contains 0) and whether a sign change is supported,
#' that is whether the band lies wholly above 0 at one time and wholly below 0 at
#' a later time, or the reverse.
#'
#' @param fit A fit from \code{\link{hww_reg}} or \code{\link{tv_reg}} with a
#'   time-varying effect.
#' @param times Times at which the band is evaluated.
#' @param window Crossing window \code{c(t_min, tau)}.
#' @param level Confidence level.
#' @param type Band type.
#' @param nsim Monte Carlo draws for the sup-|Z| critical value.
#' @param ngrid Number of grid points in the window.
#' @return \code{hww_band}: data frame with time, log hazard ratio, standard
#'   error, limits and critical value. \code{hww_crossing_set}: list with the
#'   set's \code{intervals}, \code{covers_window}, \code{any_set},
#'   \code{crossing_supported}, \code{direction}, the evaluated \code{band},
#'   \code{window} and \code{level}.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' hww_band(fit, c(2, 6, 12))
#' cs <- hww_crossing_set(fit, window = c(1, 18))
#' cs$intervals
#' cs$crossing_supported
#' @export
hww_band <- function(fit, times, level = 0.95, type = c("scheffe", "pointwise", "supz"),
                     nsim = 1e4) {
  type <- match.arg(type)
  idx <- .psi_idx(fit); spec <- fit$spec
  psi <- fit$par[idx]; V <- fit$vcov[idx, idx, drop = FALSE]
  if (!is.null(spec$basis) && !spec$effect %in% c("logistic", "smoothrho")) {
    B <- spec$basis(times); est <- drop(B %*% psi)
  } else {
    J <- vapply(seq_along(psi), function(j) {
      h <- 1e-5 * max(1, abs(psi[j])); pp <- psi; pm <- psi
      pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
      (spec$eta(times, pp) - spec$eta(times, pm)) / (2 * h) }, numeric(length(times)))
    B <- matrix(J, nrow = length(times)); est <- spec$eta(times, psi)
  }
  se <- sqrt(pmax(rowSums((B %*% V) * B), 0))
  crit <- switch(type,
    scheffe = sqrt(stats::qchisq(level, spec$npsi)),
    pointwise = stats::qnorm(1 - (1 - level) / 2),
    supz = .supz_crit(B, V, se, level, nsim))
  data.frame(time = times, log_hr = est, se = se,
             lower = est - crit * se, upper = est + crit * se, crit = crit)
}

## ---- crossing-location confidence set and existence test ----------------
## C_x = {t in window: L(t) <= 0 <= U(t)} from a simultaneous band. It contains
## every true zero of eta in the window with probability >= level. A sign-changing
## crossing is supported when the band is wholly above 0 at one time and wholly
## below 0 at a later time.
#' @rdname hww_band
#' @export
hww_crossing_set <- function(fit, window = c(1, fit$tmax), level = 0.95,
                             ngrid = 2000, type = c("scheffe", "supz")) {
  type <- match.arg(type)
  tt <- exp(seq(log(window[1]), log(window[2]), length.out = ngrid))
  bd <- hww_band(fit, tt, level, type)
  inset <- bd$lower <= 0 & bd$upper >= 0
  runs <- rle(inset); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
  iv <- data.frame(start = tt[starts[runs$values]], end = tt[ends[runs$values]])
  above <- which(bd$lower > 0); below <- which(bd$upper < 0)
  dir <- if (length(above) && length(below) && min(above) < max(below)) "harm-to-benefit" else
         if (length(above) && length(below) && min(below) < max(above)) "benefit-to-harm" else "none"
  list(intervals = iv, covers_window = all(inset), any_set = any(inset),
       crossing_supported = dir != "none", direction = dir,
       band = bd, window = window, level = level)
}

## ---- survival differences and interval RMST ----------------------------
#' Survival and restricted mean survival time summaries
#'
#' \code{hww_surv} returns the fitted survival functions of the two arms;
#' \code{hww_survdiff} the survival differences (treated minus control) with
#' delta-method intervals; \code{hww_rmst} the restricted mean survival times
#' and their difference up to \code{tau}; and \code{hww_rmst_intervals} the
#' decomposition of the RMST difference over the intervals defined by
#' \code{breaks}, with the total. With covariates the summaries are computed at
#' \code{x0}.
#'
#' @param fit A fit from \code{\link{hww_reg}}.
#' @param t,times Times.
#' @param x0 Covariate values at which to evaluate (default: zero).
#' @param par Parameter vector (default: the estimates).
#' @param tau RMST horizon.
#' @param breaks Interval end points; the last is the horizon.
#' @param level Confidence level.
#' @param ngrid Number of integration points.
#' @return \code{hww_surv}: matrix with columns \code{S0} and \code{S1}.
#'   The others: data frames with estimates, standard errors and limits.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' hww_survdiff(fit, c(2, 6, 12))
#' hww_rmst(fit, tau = 18)
#' hww_rmst_intervals(fit, breaks = c(3, 9, 18))
#' @export
hww_survdiff <- function(fit, times, x0 = NULL, level = 0.95) {
  f <- function(par) { S <- hww_surv(fit, times, x0, par); c(S[, 1], S[, 2], S[, 2] - S[, 1]) }
  d <- .delta(f, fit$par, fit$vcov); k <- length(times)
  se <- sqrt(pmax(diag(d$vcov), 0)); zc <- stats::qnorm(1 - (1 - level) / 2)
  i <- 2 * k + seq_len(k)
  data.frame(time = times, S0 = d$est[seq_len(k)], S1 = d$est[k + seq_len(k)],
             diff = d$est[i], se = se[i],
             lower = d$est[i] - zc * se[i], upper = d$est[i] + zc * se[i])
}

## Delta R_j = integral over (tau_{j-1}, tau_j] of S1 - S0; they sum to the RMST difference
#' @rdname hww_survdiff
#' @export
hww_rmst_intervals <- function(fit, breaks, x0 = NULL, level = 0.95, ngrid = 4001) {
  breaks <- sort(unique(c(0, breaks)))
  tau <- max(breaks)
  tt <- seq(0, tau, length.out = ngrid); tt[1] <- tau * 1e-9
  h <- tau / (ngrid - 1)
  f <- function(par) {
    S <- hww_surv(fit, tt, x0, par); dS <- S[, 2] - S[, 1]
    cum <- c(0, cumsum(h * (dS[-1] + dS[-ngrid]) / 2))
    cb <- stats::approx(tt, cum, xout = breaks)$y; cb[1] <- 0
    c(diff(cb), cb[length(cb)])
  }
  d <- .delta(f, fit$par, fit$vcov)
  se <- sqrt(pmax(diag(d$vcov), 0)); zc <- stats::qnorm(1 - (1 - level) / 2)
  lab <- c(sprintf("(%g, %g]", breaks[-length(breaks)], breaks[-1]), sprintf("total (0, %g]", tau))
  data.frame(interval = lab, estimate = d$est, se = se,
             lower = d$est - zc * se, upper = d$est + zc * se)
}

## ---- follow-up support at each anchor ----------------------------------
## numbers at risk by arm at t_k and events by arm in the log-symmetric window
## (t_k / w, t_k * w], default w = sqrt(2)
#' Follow-up support at anchor times
#'
#' Numbers at risk by arm at each anchor time \eqn{t}, and events by arm in
#' \eqn{(t/w, tw]}, to accompany anchor hazard ratios.
#'
#' @param time,status,z Follow-up times, event indicator and treatment indicator.
#' @param anchors Anchor times.
#' @param w Width factor of the event window.
#' @return Data frame with at-risk counts, event counts by arm and the number of
#'   events after each anchor.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' hww_support(d$time, d$status, d$z, c(2, 6, 12))
#' @export
hww_support <- function(time, status, z, anchors, w = sqrt(2)) {
  do.call(rbind, lapply(anchors, function(tk) {
    win <- time > tk / w & time <= tk * w & status == 1
    data.frame(time = tk,
               at_risk_control = sum(time >= tk & z == 0), at_risk_treated = sum(time >= tk & z == 1),
               events_control = sum(win & z == 0), events_treated = sum(win & z == 1),
               events_after = sum(status == 1 & time > tk))
  }))
}

## ---- Wald test that the intermediate component K is zero ---------------
#' Wald test of curvature in the three-regime effect
#'
#' Tests \eqn{K = 0}, that is whether the three-regime effect departs at the
#' transition time from a path that is linear in \eqn{q}. Constancy of the
#' anchor hazard ratios is tested by \code{\link{hww_contrast}}.
#'
#' @param fit A fit from \code{\link{hww_reg}} with \code{effect = "smooth"}.
#' @return Data frame with the estimate of \eqn{K}, its standard error, the Wald
#'   statistic and p-value.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' hww_test_K(fit)
#' @export
hww_test_K <- function(fit) {
  stopifnot(fit$spec$effect == "smooth")
  idx <- .psi_idx(fit)[3]
  est <- fit$par[idx]; se <- sqrt(fit$vcov[idx, idx])
  data.frame(K = est, se = se, z = est / se, p.value = 2 * stats::pnorm(-abs(est / se)))
}
