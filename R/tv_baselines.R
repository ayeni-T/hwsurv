## =====================================================================
## hwsurv: the same time-varying treatment-effect structures on other
## baselines (Weibull, gamma, generalized gamma, log-normal, log-logistic),
## used to isolate the contribution of the HWW baseline.
##   h(t | Z, X) = h0(t; base) exp{X'gamma + Z eta(t)}
## Treated-arm cumulative hazard: H1(t) = int_0^t exp{eta(u)} dH0(u) on a log grid.
## =====================================================================

## log hazard and cumulative hazard of each baseline; par on unconstrained scale
.base_defs <- list(
  weibull = list(np = 2, names = c("log_shape", "log_scale"),
    logh = function(t, p) { k <- exp(p[1]); s <- exp(p[2]); log(k / s) + (k - 1) * log(t / s) },
    H = function(t, p) (t / exp(p[2]))^exp(p[1])),
  gamma = list(np = 2, names = c("log_shape", "log_rate"),
    logh = function(t, p) stats::dgamma(t, exp(p[1]), exp(p[2]), log = TRUE) -
      stats::pgamma(t, exp(p[1]), exp(p[2]), lower.tail = FALSE, log.p = TRUE),
    H = function(t, p) -stats::pgamma(t, exp(p[1]), exp(p[2]), lower.tail = FALSE, log.p = TRUE)),
  lnorm = list(np = 2, names = c("meanlog", "log_sdlog"),
    logh = function(t, p) stats::dlnorm(t, p[1], exp(p[2]), log = TRUE) -
      stats::plnorm(t, p[1], exp(p[2]), lower.tail = FALSE, log.p = TRUE),
    H = function(t, p) -stats::plnorm(t, p[1], exp(p[2]), lower.tail = FALSE, log.p = TRUE)),
  llogis = list(np = 2, names = c("log_shape", "log_scale"),
    logh = function(t, p) { k <- exp(p[1]); s <- exp(p[2]); x <- t / s
      log(k / s) + (k - 1) * log(x) - log1p(x^k) },
    H = function(t, p) log1p((t / exp(p[2]))^exp(p[1]))),
  gengamma = list(np = 3, names = c("mu", "log_sigma", "Q"),
    logh = function(t, p) .gg_logf(t, p) - .gg_logS(t, p),
    H = function(t, p) -.gg_logS(t, p)),
  ## Gompertz h = b exp(a t); a < 0 gives a defective (cure-type) distribution
  gompertz = list(np = 2, names = c("shape", "log_rate"),
    logh = function(t, p) p[2] + p[1] * t,
    H = function(t, p) if (abs(p[1]) < 1e-10) exp(p[2]) * t else exp(p[2]) / p[1] * expm1(p[1] * t)),
  ## generalized F (Prentice 1975 parameterisation, via flexsurv); par = (mu, log sigma, Q, log P)
  genf = list(np = 4, names = c("mu", "log_sigma", "Q", "log_P"),
    logh = function(t, p) flexsurv::dgenf(t, p[1], exp(p[2]), p[3], exp(p[4]), log = TRUE) -
      flexsurv::pgenf(t, p[1], exp(p[2]), p[3], exp(p[4]), lower.tail = FALSE, log.p = TRUE),
    H = function(t, p) -flexsurv::pgenf(t, p[1], exp(p[2]), p[3], exp(p[4]), lower.tail = FALSE, log.p = TRUE))
)

## Prentice (1974) generalized gamma: w = (log t - mu)/sigma; Q = 0 is log-normal,
## Q = 1 Weibull, Q = sigma gamma
.gg_logf <- function(t, p) {
  mu <- p[1]; sg <- exp(p[2]); Q <- p[3]; w <- (log(t) - mu) / sg
  if (abs(Q) < 1e-5) return(stats::dnorm(w, log = TRUE) - log(sg * t))
  g <- 1 / Q^2
  log(abs(Q)) + g * log(g) - lgamma(g) - log(sg * t) + g * (Q * w - exp(Q * w))
}
.gg_logS <- function(t, p) {
  mu <- p[1]; sg <- exp(p[2]); Q <- p[3]; w <- (log(t) - mu) / sg
  if (abs(Q) < 1e-5) return(stats::pnorm(w, lower.tail = FALSE, log.p = TRUE))
  g <- 1 / Q^2; u <- g * exp(Q * w)
  if (Q > 0) stats::pgamma(u, g, lower.tail = FALSE, log.p = TRUE)
  else stats::pgamma(u, g, log.p = TRUE)
}

## H1 by Stieltjes sum of exp(eta) against increments of H0 on a log-time grid
.tv_H1 <- function(t, bp, base, eta, tmax, ds = 0.002) {
  s <- seq(log(tmax) - 14, log(tmax) + 2 * ds, by = ds); u <- exp(s)
  H0 <- base$H(u, bp)
  e <- eta(u); em <- eta(exp(s[-1] - ds / 2))
  H1 <- H0[1] * exp(e[1]) + c(0, cumsum(exp(em) * diff(H0)))
  H1 <- pmax(H1, 1e-300)
  exp(stats::approx(s, log(H1), xout = log(t), rule = 2)$y)
}

.tv_loglik_i <- function(par, time, status, z, x, base, spec) {
  nb <- base$np; p <- if (is.null(x)) 0 else ncol(x)
  bp <- par[seq_len(nb)]
  gam <- if (p > 0) par[nb + seq_len(p)] else numeric(0)
  psi <- par[nb + p + seq_len(spec$npsi)]
  eta <- function(u) spec$eta(u, psi)
  lp <- if (p > 0) drop(x %*% gam) else 0
  H0 <- base$H(time, bp)
  H1 <- if (spec$effect == "ph") exp(psi) * H0 else .tv_H1(time, bp, base, eta, max(time))
  H <- ifelse(z == 1, H1, H0)
  status * (base$logh(time, bp) + lp + z * eta(time)) - exp(lp) * H
}

## fit the time-varying effect model on a named baseline
#' Time-varying treatment effects on other parametric baselines
#'
#' Fits the effect forms of \code{\link{hww_reg}} on a Weibull, gamma,
#' generalized gamma, log-normal, log-logistic, Gompertz or generalized F
#' baseline; \code{tv_surv} returns the fitted survival functions. The
#' generalized F baseline requires the \pkg{flexsurv} package.
#'
#' @inheritParams hww_reg
#' @param baseline Baseline distribution.
#' @param fit A fit from \code{tv_reg}.
#' @param t Times.
#' @param x0 Covariate values.
#' @param par Parameter vector.
#' @return An object with the same components as \code{\link{hww_reg}}, plus
#'   \code{baseline}; \code{tv_surv} returns a matrix with columns \code{S0}
#'   and \code{S1}.
#' @examples
#' d <- read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))
#' fl <- tv_reg(d$time, d$status, d$z, baseline = "lnorm", effect = "smooth", tM = 6)
#' fl$AIC
#' hww_theta(fl, c(2, 6, 12))$table
#' @export
tv_reg <- function(time, status, z, x = NULL,
                   baseline = c("weibull", "gamma", "gengamma", "lnorm", "llogis", "gompertz", "genf"),
                   effect = c("ph", "pw", "tworegime", "smooth", "logistic"),
                   cuts = NULL, tM = NULL, times = NULL, vcov_type = c("model", "sandwich")) {
  baseline <- match.arg(baseline); effect <- match.arg(effect); vcov_type <- match.arg(vcov_type)
  if (baseline == "genf" && !requireNamespace("flexsurv", quietly = TRUE))
    stop("baseline = 'genf' requires the 'flexsurv' package")
  base <- .base_defs[[baseline]]; spec <- .effect_spec(effect, cuts, tM)
  if (!is.null(x)) { x <- as.matrix(x); if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x))) }
  p <- if (is.null(x)) 0 else ncol(x)
  lt <- log(time[status == 1]); m <- mean(lt); sdl <- max(stats::sd(lt), 0.2)
  starts <- switch(baseline,
    weibull = list(c(0, m), c(log(1.5), m), c(log(0.7), m)),
    gamma = list(c(0, -log(mean(time))), c(log(2), log(2) - log(mean(time)))),
    lnorm = list(c(m, log(sdl))),
    llogis = list(c(log(1.5), m), c(log(3), m)),
    gengamma = list(c(m, log(sdl), 1), c(m, log(sdl), 0.3), c(m, log(sdl), -0.5)),
    gompertz = list(c(0, log(sum(status) / sum(time))), c(-0.05, log(2 * sum(status) / sum(time)))),
    genf = list(c(m, log(sdl), 1, 0), c(m, log(sdl), 0, 0), c(m, log(sdl), 0.5, log(2))))
  psi0 <- rep(0, spec$npsi)
  if (effect == "logistic") psi0[3:4] <- c(log(stats::median(time[status == 1])), stats::qlogis(2 / .RMAX))
  fi <- function(pp) .tv_loglik_i(pp, time, status, z, x, base, spec)
  negll <- function(pp) { v <- -sum(fi(pp)); if (is.finite(v)) v else 1e300 }
  best <- NULL
  for (st in starts) {
    o <- try(stats::nlminb(c(st, rep(0, p), psi0), negll,
                           control = list(eval.max = 2000, iter.max = 1000, rel.tol = 1e-10)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$objective < best$objective)) best <- o
  }
  nm <- c(base$names, if (p > 0) colnames(x), spec$names)
  par <- best$par; names(par) <- nm
  o2 <- try(stats::optim(par, negll, method = "BFGS", control = list(maxit = 500, reltol = 1e-12)), silent = TRUE)
  if (!inherits(o2, "try-error") && o2$value <= best$objective + 1e-8) {
    par <- o2$par; best$objective <- o2$value; best$convergence <- o2$convergence }
  Hs <- stats::optimHess(par, negll)
  V <- tryCatch(solve(Hs), error = function(e) MASS_ginv(Hs)); dimnames(V) <- list(nm, nm)
  Vmodel <- V
  if (vcov_type == "sandwich") { S <- .scores(fi, par); V <- V %*% crossprod(S) %*% V; dimnames(V) <- list(nm, nm) }
  fit <- list(par = par, vcov = V, vcov_model = Vmodel, vcov_type = vcov_type,
              diagnostics = .fit_diagnostics(par, negll, Hs, Vmodel, spec, nbase = base$np),
              nbase = base$np, baseline = baseline, base = base,
              logLik = -best$objective, npar = length(par), n = length(time), events = sum(status),
              AIC = 2 * best$objective + 2 * length(par), convergence = best$convergence,
              effect = effect, spec = spec, p = p, xnames = if (p > 0) colnames(x) else NULL,
              tmax = max(time), data = list(time = time, status = status, z = z, x = x))
  class(fit) <- c("tvreg", "hwwreg")
  if (!is.null(times)) fit$theta <- hww_theta(fit, times)
  fit
}

#' @rdname tv_reg
#' @export
tv_surv <- function(fit, t, x0 = NULL, par = fit$par) {
  base <- fit$base; nb <- base$np; bp <- par[seq_len(nb)]
  psi <- par[nb + fit$p + seq_len(fit$spec$npsi)]
  lp <- if (fit$p > 0 && !is.null(x0)) sum(x0 * par[nb + seq_len(fit$p)]) else 0
  H0 <- base$H(t, bp)
  H1 <- if (fit$spec$effect == "ph") exp(psi) * H0 else
    .tv_H1(t, bp, base, function(u) fit$spec$eta(u, psi), max(t, fit$tmax))
  cbind(S0 = exp(-exp(lp) * H0), S1 = exp(-exp(lp) * H1))
}
