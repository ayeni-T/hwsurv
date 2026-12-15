## =====================================================================
## hwsurv: HWW baseline + time-varying treatment effect regression
##   h(t | Z, X) = h0(t; lambda, a, b) * exp{ X'gamma + Z * eta(t; psi) }
##   effect = "ph"     (M0)  eta(t) = beta
##            "pw"     (M1)  eta(t) = beta_k on (c_{k-1}, c_k]
##            "smooth" (M2)  eta(t) = beta0 + D q(kt) + 4K q(kt){1-q(kt)},
##                           k = 1.256431208 / tM, so the bump peaks at tM
## Z must be 0/1 (treatment). X optional numeric matrix (baseline covariates).
## =====================================================================

.KAPPA0 <- 1.256431208   # root of q(z) = 1/2
.RMAX   <- 20            # max logistic steepness on log-time (10-90% within a factor 1.25)

## ---- cumulative hazards on a log-time grid ---------------------------
.grid_H <- function(lambda, a, b, tmax, eta = NULL, ds = 0.002, s_lo = -8) {
  s_hi <- log(lambda * tmax) + 2 * ds
  if (s_hi < s_lo + 1) s_lo <- s_hi - 12
  s <- seq(s_lo, s_hi, by = ds)
  u <- exp(s)
  lg <- (b + 1) * s + (a - b) * log(-expm1(-u))
  u0 <- u[1]
  tail0 <- u0^(a + 1) / (a + 1) - (a - b) / 2 * u0^(a + 2) / (a + 2)
  trap <- function(f) c(0, cumsum(ds * (f[-1] + f[-length(f)]) / 2))
  G <- list(s = s, lambda = lambda, a = a, b = b,
            H0 = tail0 + trap(exp(lg)), eta0 = 0)
  if (!is.null(eta)) {
    e <- eta(u / lambda)
    G$eta0 <- eta(u0 / lambda)
    G$H1 <- tail0 * exp(G$eta0) + trap(exp(lg + e))
  }
  G
}

.eval_grid <- function(G, t, which = "H0") {
  z <- G$lambda * t
  s <- log(z)
  out <- numeric(length(t))
  lo <- s < G$s[1]
  if (any(lo)) {
    u <- z[lo]
    e0 <- if (which == "H1") G$eta0 else 0
    out[lo] <- exp(e0) * (u^(G$a + 1) / (G$a + 1) -
                          (G$a - G$b) / 2 * u^(G$a + 2) / (G$a + 2))
  }
  if (any(!lo))
    out[!lo] <- exp(stats::approx(G$s, log(G[[which]]), xout = s[!lo], rule = 2)$y)
  out
}

.logh0 <- function(t, lambda, a, b) {
  z <- lambda * t
  log(lambda) + b * log(z) + (a - b) * log(-expm1(-z))
}

## ---- effect specifications ------------------------------------------
.effect_spec <- function(effect, cuts = NULL, tM = NULL) {
  sp <- switch(effect,
    ph = list(effect = "ph", npsi = 1, names = "beta",
              basis = function(t) matrix(1, length(t), 1)),
    pw = {
      if (is.null(cuts)) stop("effect = 'pw' needs cuts")
      cuts <- sort(cuts)
      K <- length(cuts) + 1
      list(effect = "pw", npsi = K, cuts = cuts,
           names = paste0("beta", seq_len(K)),
           basis = function(t) {
             k <- findInterval(t, cuts, left.open = TRUE) + 1
             B <- matrix(0, length(t), K); B[cbind(seq_along(t), k)] <- 1; B
           })
    },
    tworegime = {
      if (is.null(tM)) stop("effect = 'tworegime' needs tM")
      kap <- .KAPPA0 / tM
      list(effect = "tworegime", npsi = 2, tM = tM, kappa = kap,
           names = c("beta0", "D"),
           basis = function(t) cbind(1, hww_q(kap * t)))
    },
    smooth = {
      if (is.null(tM)) stop("effect = 'smooth' needs tM")
      kap <- .KAPPA0 / tM
      list(effect = "smooth", npsi = 3, tM = tM, kappa = kap,
           names = c("beta0", "D", "K"),
           basis = function(t) {
             q <- hww_q(kap * t)
             cbind(1, q, 4 * q * (1 - q))
           })
    },
    ## quadratic in log time (degree-2 fractional polynomial, Royston and Altman 1994), centred at tM: a comparator basis
    quadlog = {
      if (is.null(tM)) stop("effect = 'quadlog' needs tM (centring time)")
      list(effect = "quadlog", npsi = 3, tM = tM,
           names = c("beta0", "beta1", "beta2"),
           basis = function(t) { L <- log(t / tM); cbind(1, L, L^2) })
    },
    ## three-regime form with a steepness parameter: q((kappa t)^rho), q = 1/2 at tM
    smoothrho = {
      if (is.null(tM)) stop("effect = 'smoothrho' needs tM")
      list(effect = "smoothrho", npsi = 4, tM = tM,
           names = c("beta0", "D", "K", "log_rho"),
           eta = function(t, psi) {
             rho <- exp(psi[4]); u <- .KAPPA0 * (t / tM)^rho
             q <- hww_q(u)
             psi[1] + psi[2] * q + 4 * psi[3] * q * (1 - q)
           })
    },
    logistic = list(effect = "logistic", npsi = 4,
                    names = c("beta_early", "beta_late", "log_tau", "logit_r"),
                    ## steepness r = RMAX * plogis(psi4) is bounded: an unbounded r
                    ## turns the model into a change point with non-regular inference
                    rmax = .RMAX,
                    eta = function(t, psi) {
                      L <- stats::plogis(.RMAX * stats::plogis(psi[4]) * (log(t) - psi[3]))
                      psi[1] + (psi[2] - psi[1]) * L
                    }),
    stop("effect must be 'ph', 'pw', 'tworegime', 'smooth', 'quadlog', 'smoothrho' or 'logistic'"))
  if (is.null(sp$eta)) { B <- sp$basis; sp$eta <- function(t, psi) drop(B(t) %*% psi) }
  sp
}

## ---- unpack parameter vector ----------------------------------------
.unpack <- function(par, p, spec) {
  if (is.null(spec)) spec <- list(npsi = 0)
  list(lambda = exp(par[1]), a = exp(par[2]) - 1, b = exp(par[3]) - 1,
       gamma = if (p > 0) par[3 + seq_len(p)] else numeric(0),
       psi = if (spec$npsi > 0) par[3 + p + seq_len(spec$npsi)] else numeric(0))
}

## cumulative hazards for both arms at times t (X effect not included)
.arm_H <- function(th, spec, t, tmax) {
  if (is.null(spec)) {
    G <- .grid_H(th$lambda, th$a, th$b, tmax)
    return(list(H0 = .eval_grid(G, t), H1 = NULL))
  }
  if (spec$effect %in% c("tworegime", "smooth", "quadlog", "smoothrho", "logistic")) {
    eta <- function(u) spec$eta(u, th$psi)
    G <- .grid_H(th$lambda, th$a, th$b, tmax, eta = eta)
    return(list(H0 = .eval_grid(G, t), H1 = .eval_grid(G, t, "H1")))
  }
  G <- .grid_H(th$lambda, th$a, th$b, tmax)
  H0 <- .eval_grid(G, t)
  if (spec$effect == "ph") return(list(H0 = H0, H1 = exp(th$psi) * H0))
  ## piecewise: exact from H0 at the cuts
  cc <- c(0, spec$cuts, Inf)
  H1 <- numeric(length(t))
  for (k in seq_along(th$psi)) {
    lo <- pmin(t, cc[k]); hi <- pmin(t, cc[k + 1])
    Hlo <- ifelse(lo > 0, .eval_grid(G, pmax(lo, 1e-300)), 0)
    Hhi <- ifelse(hi > 0, .eval_grid(G, pmax(hi, 1e-300)), 0)
    H1 <- H1 + exp(th$psi[k]) * (Hhi - Hlo)
  }
  list(H0 = H0, H1 = H1)
}

## ---- log-likelihood (right censoring) --------------------------------
## per-subject log-likelihood contributions
.loglik_i <- function(par, time, status, z = NULL, x = NULL, spec = NULL) {
  p <- if (is.null(x)) 0 else ncol(x)
  th <- .unpack(par, p, if (is.null(spec)) list(npsi = 0) else spec)
  if (!is.finite(th$lambda) || th$a <= -1 || th$b <= -1) return(rep(NA_real_, length(time)))
  tmax <- max(time)
  AH <- .arm_H(th, spec, time, tmax)
  lp <- if (p > 0) drop(x %*% th$gamma) else 0
  H <- if (is.null(z)) AH$H0 else ifelse(z == 1, AH$H1, AH$H0)
  eta_t <- if (is.null(z)) 0 else z * spec$eta(time, th$psi)
  status * (.logh0(time, th$lambda, th$a, th$b) + lp + eta_t) - exp(lp) * H
}

#' Log-likelihood of the HWW regression model
#'
#' Evaluates the right-censored log-likelihood at a parameter vector on the
#' optimization scale used by \code{\link{hww_reg}}.
#'
#' @inheritParams hww_reg
#' @param par Parameter vector, ordered as in \code{hww_reg()$par}.
#' @param spec Effect specification, as in \code{hww_reg()$spec}.
#' @return The log-likelihood value.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' hww_loglik(fit$par, d$time, d$status, d$z, spec = fit$spec)
#' fit$logLik
#' @export
hww_loglik <- function(par, time, status, z = NULL, x = NULL, spec = NULL) {
  ll <- sum(.loglik_i(par, time, status, z, x, spec))
  if (!is.finite(ll)) -1e300 else ll
}

## ---- fitting ------------------------------------------------------------
#' HWW regression with a time-varying treatment effect
#'
#' Fits \eqn{h(t \mid Z, X) = h_0(t) \exp\{X^\top\gamma + Z\eta(t)\}} by maximum
#' likelihood for right-censored data, with an HWW baseline \eqn{h_0} and one of
#' several treatment-effect forms \eqn{\eta(t)}.
#'
#' Effect forms: \code{"ph"}, constant; \code{"pw"}, piecewise constant with
#' cut points \code{cuts}; \code{"tworegime"},
#' \eqn{\beta_0 + D q(\kappa t)}; \code{"smooth"}, the three-regime effect
#' \eqn{\beta_0 + D q_t + 4K q_t(1-q_t)} with \eqn{q_t = q(\kappa t)} and
#' \eqn{\kappa = z_{1/2}/t_M}, so that the transition time is \code{tM};
#' \code{"quadlog"}, \eqn{\beta_0 + \beta_1 L + \beta_2 L^2} with
#' \eqn{L = \log(t/t_M)}; \code{"smoothrho"}, the three-regime effect with a
#' steepness parameter \eqn{\rho}; and \code{"logistic"}, a logistic switch on
#' log time with bounded steepness. The baseline parameters are estimated on the
#' scale \eqn{(\log\lambda, \log(1+a), \log(1+b))}. Each fit records numerical
#' diagnostics, and \code{diagnostics$usable} flags fits with a positive-definite
#' information matrix, small gradient, no parameter at a bound and finite
#' standard errors.
#'
#' @param time Follow-up times (positive).
#' @param status Event indicator (1 = event, 0 = censored).
#' @param z Treatment indicator (0/1), or \code{NULL} for a one-sample fit.
#' @param x Optional matrix of baseline covariates.
#' @param effect Treatment-effect form; see Details.
#' @param cuts Cut points for \code{effect = "pw"}.
#' @param tM Transition time for \code{"tworegime"}, \code{"smooth"} and
#'   \code{"smoothrho"}, and centring time for \code{"quadlog"}.
#' @param times Optional times at which hazard ratios are reported by the print
#'   method.
#' @param start Optional starting values.
#' @param control List of control arguments passed to the optimizer.
#' @param vcov_type \code{"model"} (inverse observed information) or
#'   \code{"sandwich"}.
#' @param multistart Logical; try several starting values.
#' @return An object of class \code{"hwwreg"}: a list with the estimates
#'   \code{par}, covariance \code{vcov}, \code{logLik}, \code{AIC}, \code{BIC},
#'   \code{diagnostics}, the effect specification \code{spec}, the largest
#'   follow-up time \code{tmax} and the data.
#' @seealso \code{\link{hww_theta}}, \code{\link{hww_classify}},
#'   \code{\link{hww_crossing_set}}, \code{\link{hww_survdiff}},
#'   \code{\link{tv_reg}}.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' fit
#' hww_theta(fit, c(2, 6, 12))$table
#' @export
hww_reg <- function(time, status, z = NULL, x = NULL,
                   effect = c("ph", "pw", "tworegime", "smooth", "quadlog", "smoothrho", "logistic"),
                   cuts = NULL, tM = NULL,
                   times = NULL, start = NULL, control = list(),
                   vcov_type = c("model", "sandwich"), multistart = TRUE) {
  vcov_type <- match.arg(vcov_type)
  effect <- match.arg(effect)
  stopifnot(all(time > 0), all(status %in% c(0, 1)))
  if (!is.null(z)) stopifnot(all(z %in% c(0, 1)))
  if (!is.null(x)) {
    x <- as.matrix(x)
    if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  p <- if (is.null(x)) 0 else ncol(x)
  spec <- if (is.null(z)) NULL else .effect_spec(effect, cuts, tM)
  npsi <- if (is.null(spec)) 0 else spec$npsi
  if (is.null(start)) {
    ## exponential start
    lam0 <- sum(status) / sum(time)
    start <- c(log(lam0), 0, 0, rep(0, p + npsi))
    if (effect == "logistic")
      start[3 + p + 3:4] <- c(log(stats::median(time[status == 1])), stats::qlogis(2 / .RMAX))
  }
  nm <- c("log_lambda", "log_a1", "log_b1",
          if (p > 0) colnames(x), if (npsi > 0) spec$names)
  names(start) <- nm
  negll <- function(par) -hww_loglik(par, time, status, z, x, spec)
  best <- NULL
  ## a few starts for (a, b) because the shape surface can be multimodal
  ## multistart = FALSE (e.g. bootstrap refits from the original estimate): the given start only
  abl <- if (multistart) list(c(0, 0), c(log(0.5), log(1.5)), c(log(1.5), log(0.5))) else list(NULL)
  for (ab in abl) {
    st <- start; if (!is.null(ab)) st[2:3] <- ab
    o <- try(stats::nlminb(st, negll,
                           control = utils::modifyList(list(eval.max = 2000,
                                     iter.max = 1000, rel.tol = 1e-10), control)),
             silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$objective < best$objective))
      best <- o
  }
  par <- best$par; names(par) <- nm
  ## polish with BFGS from the best nlminb point
  o2 <- try(stats::optim(par, negll, method = "BFGS",
                         control = list(maxit = 500, reltol = 1e-12)), silent = TRUE)
  if (!inherits(o2, "try-error") && o2$value <= best$objective + 1e-8) {
    par <- o2$par; best$objective <- o2$value
    best$convergence <- o2$convergence; best$message <- "BFGS polish"
  }
  Hs <- stats::optimHess(par, negll)
  V <- tryCatch(solve(Hs), error = function(e) MASS_ginv(Hs))
  dimnames(V) <- list(nm, nm)
  Vmodel <- V
  if (vcov_type == "sandwich") {
    S <- .scores(function(pp) .loglik_i(pp, time, status, z, x, spec), par)
    V <- V %*% crossprod(S) %*% V; dimnames(V) <- list(nm, nm)
  }
  diag_info <- .fit_diagnostics(par, negll, Hs, Vmodel, spec, nbase = 3)
  fit <- list(par = par, vcov = V, vcov_model = Vmodel, vcov_type = vcov_type,
              diagnostics = diag_info, nbase = 3, logLik = -best$objective,
              npar = length(par), n = length(time), events = sum(status),
              AIC = 2 * best$objective + 2 * length(par),
              BIC = 2 * best$objective + log(length(time)) * length(par),
              convergence = best$convergence, effect = effect, spec = spec,
              p = p, xnames = if (p > 0) colnames(x) else NULL,
              tmax = max(time), data = list(time = time, status = status, z = z, x = x))
  class(fit) <- "hwwreg"
  if (!is.null(times) && !is.null(z)) fit$theta <- hww_theta(fit, times)
  fit
}

MASS_ginv <- function(X, tol = sqrt(.Machine$double.eps)) {
  s <- svd(X); pos <- s$d > max(tol * s$d[1], 0)
  s$v[, pos, drop = FALSE] %*% ((1 / s$d[pos]) * t(s$u[, pos, drop = FALSE]))
}

## baseline parameters on the natural scale
#' Baseline parameters of a fitted HWW model
#'
#' @param fit A fit from \code{\link{hww_reg}}.
#' @return Named vector \code{c(lambda, a, b)}.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' hww_baseline(fit)
#' @export
hww_baseline <- function(fit) {
  th <- .unpack(fit$par, fit$p, if (is.null(fit$spec)) list(npsi = 0) else fit$spec)
  c(lambda = unname(th$lambda), a = unname(th$a), b = unname(th$b))
}

## ---- finite-time log hazard ratios theta = A psi -----------------------
#' Hazard ratios at anchor times
#'
#' \code{hww_theta} returns the log hazard ratios at the anchor times with their
#' covariance and pointwise intervals. \code{hww_anchor} adds the anchor matrix
#' \eqn{A} with \eqn{\theta = A\psi}, its inverse and condition number.
#' \code{hww_simultaneous} gives simultaneous intervals from the max-|Z|
#' quantile under the estimated correlation, and \code{hww_contrast} gives a
#' Wald test of linear contrasts (by default equality of the anchor hazard
#' ratios, a test of constancy).
#'
#' @param fit A fit from \code{\link{hww_reg}} or \code{\link{tv_reg}}.
#' @param times,anchors Anchor times.
#' @param level Confidence level.
#' @param theta Output of \code{hww_theta}.
#' @param nsim Number of Monte Carlo draws for the max-|Z| quantile.
#' @param L Contrast matrix; by default successive differences.
#' @return \code{hww_theta}: list with \code{table} (time, log hazard ratio,
#'   standard error, hazard ratio and limits), \code{vcov}, \code{A} and
#'   \code{level}. \code{hww_anchor}: the same with \code{Ainv}, \code{cond} and
#'   \code{eta_from_theta}. \code{hww_simultaneous}: list with \code{table},
#'   critical values \code{crit} and \code{chisq_crit}. \code{hww_contrast}:
#'   list with \code{estimate}, \code{vcov}, \code{wald}, \code{df} and
#'   \code{p.value}.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' th <- hww_theta(fit, c(2, 6, 12))
#' th$table
#' hww_simultaneous(th)$table
#' hww_contrast(th)$p.value      # constancy of the anchor hazard ratios
#' hww_anchor(fit, c(2, 6, 12))$cond
#' @export
hww_theta <- function(fit, times, level = 0.95) {
  spec <- fit$spec
  idx <- .psi_idx(fit)
  psi <- fit$par[idx]; Vpsi <- fit$vcov[idx, idx, drop = FALSE]
  dl <- .delta(function(ps) spec$eta(times, ps), psi, Vpsi)
  th <- dl$est; Vth <- dl$vcov; A <- NULL
  se <- sqrt(diag(Vth)); zc <- stats::qnorm(1 - (1 - level) / 2)
  tab <- data.frame(time = times, log_hr = th, se = se,
                    hr = exp(th), lower = exp(th - zc * se), upper = exp(th + zc * se))
  if (!is.null(spec$basis) && spec$effect != "pw") A <- spec$basis(times)
  list(table = tab, vcov = Vth, A = A, level = level)
}

## joint Wald test of L theta = 0 (default: theta_2 - theta_1 = theta_3 - theta_1 = 0)
#' @rdname hww_theta
#' @export
hww_contrast <- function(theta, L = NULL) {
  k <- length(theta$table$log_hr)
  if (is.null(L)) L <- cbind(-1, diag(k - 1))
  est <- drop(L %*% theta$table$log_hr)
  VL <- L %*% theta$vcov %*% t(L)
  ## generalised inverse: a saturated transition can make theta's covariance singular
  ev <- eigen(VL, symmetric = TRUE)$values
  df <- sum(ev > max(ev) * 1e-8)
  W <- drop(t(est) %*% MASS_ginv(VL, tol = 1e-8) %*% est)
  list(estimate = est, vcov = VL, wald = W, df = df,
       p.value = stats::pchisq(W, df, lower.tail = FALSE))
}

## ---- generic delta method ------------------------------------------------
.delta <- function(f, par, V, eps = 1e-5) {
  f0 <- f(par)
  J <- vapply(seq_along(par), function(j) {
    h <- eps * max(1, abs(par[j])); pp <- par; pm <- par
    pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    (f(pp) - f(pm)) / (2 * h)
  }, numeric(length(f0)))
  J <- matrix(J, nrow = length(f0))
  list(est = f0, vcov = J %*% V %*% t(J))
}

## survival for each arm at times t, covariates x0 (vector) or none
#' @rdname hww_survdiff
#' @export
hww_surv <- function(fit, t, x0 = NULL, par = fit$par) {
  if (inherits(fit, "tvreg")) return(tv_surv(fit, t, x0, par))
  th <- .unpack(par, fit$p, fit$spec)
  AH <- .arm_H(th, fit$spec, t, max(t, fit$tmax))
  lp <- if (fit$p > 0 && !is.null(x0)) sum(x0 * th$gamma) else 0
  if (is.null(AH$H1)) return(cbind(S0 = exp(-exp(lp) * AH$H0)))
  cbind(S0 = exp(-exp(lp) * AH$H0), S1 = exp(-exp(lp) * AH$H1))
}

## RMST in each arm and difference (treated - control) up to tau
#' @rdname hww_survdiff
#' @export
hww_rmst <- function(fit, tau, x0 = NULL, ngrid = 2001, level = 0.95) {
  tt <- seq(0, tau, length.out = ngrid); tt[1] <- tau * 1e-9
  w <- rep(tau / (ngrid - 1), ngrid); w[c(1, ngrid)] <- w[1] / 2
  f <- function(par) {
    S <- hww_surv(fit, tt, x0, par)
    r <- colSums(S * w); c(r, r[2] - r[1])
  }
  d <- .delta(f, fit$par, fit$vcov)
  se <- sqrt(diag(d$vcov)); zc <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(quantity = c("RMST_control", "RMST_treated", "difference"),
             estimate = d$est, se = se,
             lower = d$est - zc * se, upper = d$est + zc * se)
}

## hazard-ratio crossing times: roots of eta(t) = 0 on (0, upper]
## the crossing estimand is the first sign-changing root in a prespecified
## window [lower, upper] (default lower = 1 time unit, i.e. 1 month)
#' Crossing times and shape of the treatment effect
#'
#' \code{hww_crossing} returns the first estimated crossing of the hazard ratio
#' with 1 in \code{[lower, upper]} with a delta-method interval, which is
#' reliable only for an isolated simple root away from the window limits.
#' \code{hww_cross_analytic} gives all zeros of a three-regime effect in closed
#' form and \code{hww_effect_shape} its shape (constant, monotone, interior
#' minimum or maximum) and the location of an interior extremum.
#'
#' @param fit A fit from \code{\link{hww_reg}}.
#' @param upper,lower Window limits.
#' @param level Confidence level.
#' @param psi Three-regime coefficients \code{c(beta0, D, K)}.
#' @param kappa Transition rate (\code{fit$spec$kappa}).
#' @param window Window for the zeros.
#' @param tol Numerical tolerance.
#' @return \code{hww_crossing}: data frame with the crossing time, standard
#'   error and limits (\code{NA} if there is no root). \code{hww_cross_analytic}:
#'   list with the zero \code{times}, a \code{tangent} flag and their number
#'   \code{n}. \code{hww_effect_shape}: list with \code{shape}, \code{t_ext} and
#'   \code{eta_ext}.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fit <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
#' hww_crossing(fit, upper = 18)
#' psi <- fit$par[c("beta0", "D", "K")]
#' hww_cross_analytic(psi, fit$spec$kappa, window = c(1, 18))
#' hww_effect_shape(psi, fit$spec$kappa)
#' @export
hww_crossing <- function(fit, upper = fit$tmax, level = 0.95, lower = 1) {
  spec <- fit$spec
  idx <- .psi_idx(fit)
  etaf <- function(t, psi) spec$eta(t, psi)
  roots <- function(psi) {
    g <- exp(seq(log(lower), log(upper), length.out = 4000))
    e <- etaf(g, psi); k <- which(diff(sign(e)) != 0)
    vapply(k, function(i) stats::uniroot(function(t) etaf(t, psi),
                                         c(g[i], g[i + 1]), tol = 1e-12)$root, 0)
  }
  r0 <- roots(fit$par[idx])
  if (!length(r0)) return(data.frame(crossing = NA, se = NA, lower = NA, upper = NA))
  zc <- stats::qnorm(1 - (1 - level) / 2)
  out <- lapply(seq_along(r0), function(j) {
    ## implicit-function delta method: dt/dpsi = -(d eta/d psi)/(d eta/dt)
    t0 <- r0[j]; psi <- fit$par[idx]
    deta_dt <- (etaf(t0 * (1 + 1e-6), psi) - etaf(t0 * (1 - 1e-6), psi)) / (2e-6 * t0)
    dpsi <- .delta(function(ps) etaf(t0, ps), psi, fit$vcov[idx, idx])
    se <- sqrt(dpsi$vcov[1, 1]) / abs(deta_dt)
    data.frame(crossing = t0, se = se, lower = t0 - zc * se, upper = t0 + zc * se)
  })
  do.call(rbind, out)
}

#' @rdname hww_reg
#' @param ... Unused.
#' @export
print.hwwreg <- function(x, ...) {
  cat("HWW survival regression, effect =", x$effect, "\n")
  cat("n =", x$n, " events =", x$events, " logLik =", round(x$logLik, 3),
      " AIC =", round(x$AIC, 2), " convergence =", x$convergence,
      " usable =", isTRUE(x$diagnostics$usable), "\n")
  if (!inherits(x, "tvreg")) print(round(hww_baseline(x), 4))
  se <- sqrt(diag(x$vcov))
  print(round(cbind(estimate = x$par, se = se), 4))
  if (!is.null(x$theta)) { cat("\nFinite-time hazard ratios:\n"); print(x$theta$table, digits = 4) }
  invisible(x)
}

## index of the treatment-effect parameters in par
.psi_idx <- function(fit) {
  nb <- if (is.null(fit$nbase)) 3 else fit$nbase
  nb + fit$p + seq_len(fit$spec$npsi)
}

## numerical per-subject scores (n x p) from a vector-valued log-likelihood
.scores <- function(fi, par, eps = 1e-5) {
  vapply(seq_along(par), function(j) {
    h <- eps * max(1, abs(par[j])); pp <- par; pm <- par
    pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    (fi(pp) - fi(pm)) / (2 * h)
  }, numeric(length(fi(par))))
}

## numerical checks that separate a converged optimiser from a usable fit
.fit_diagnostics <- function(par, negll, Hs, V, spec, nbase = 3) {
  g <- vapply(seq_along(par), function(j) {
    h <- 1e-5 * max(1, abs(par[j])); pp <- par; pm <- par
    pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    (negll(pp) - negll(pm)) / (2 * h)
  }, 0)
  ev <- tryCatch(eigen((Hs + t(Hs)) / 2, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  se <- suppressWarnings(sqrt(diag(V)))
  psi <- if (!is.null(spec)) par[length(par) - spec$npsi + seq_len(spec$npsi)] else numeric(0)
  boundary <- c(
    a_near_minus1 = nbase == 3 && par[2] < log(1e-3),
    b_near_minus1 = nbase == 3 && par[3] < log(1e-3),
    extreme_effect = length(psi) > 0 && any(abs(psi[seq_len(min(2, length(psi)))]) > 8),
    switch_at_bound = !is.null(spec) && spec$effect == "logistic" &&
      (stats::plogis(psi[4]) > 0.99 || stats::plogis(psi[4]) < 0.01))
  posdef <- all(is.finite(ev)) && min(ev) > 1e-8 * max(1, max(ev))
  list(max_abs_grad = max(abs(g)), min_eigen = min(ev), cond = max(ev) / max(min(ev), 1e-300),
       posdef = posdef, boundary = boundary,
       max_se = max(se, na.rm = TRUE),
       usable = posdef && max(abs(g)) < 1e-2 && !any(boundary) &&
                all(is.finite(se)) && max(se) < 10)
}
