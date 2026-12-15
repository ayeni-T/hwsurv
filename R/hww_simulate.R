## =====================================================================
## hwsurv: data generation and true values for simulation studies
## =====================================================================

## baseline hazard constructors (time in the study's units)
#' Baseline hazards for simulation
#'
#' Constructors returning baseline hazard functions of time: HWW, Weibull,
#' log-logistic, a mixture-cure HWW baseline with cure fraction \code{cure},
#' and any baseline of \code{\link{tv_reg}} with its parameter vector on the
#' unconstrained scale.
#'
#' @inheritParams dhww
#' @param shape,scale Shape and scale.
#' @param cure Cure fraction in (0, 1).
#' @param baseline Baseline name, as in \code{\link{tv_reg}}.
#' @param par Unconstrained parameter vector of that baseline.
#' @return A function of \code{t} returning the hazard.
#' @examples
#' h0 <- h0_hww(0.21, 0.9, -0.6)
#' h0(c(1, 8, 20))
#' h0_cure_hww(0.21, 0.9, -0.6, cure = 0.3)(20)
#' @export
h0_hww <- function(lambda, a, b) function(t) exp(.logh0(t, lambda, a, b))
#' @rdname h0_hww
#' @export
h0_weibull <- function(shape, scale) function(t) shape / scale * (t / scale)^(shape - 1)
#' @rdname h0_hww
#' @export
h0_loglogistic <- function(shape, scale)
  function(t) (shape / scale) * (t / scale)^(shape - 1) / (1 + (t / scale)^shape)
## mixture-cure version of an HWW baseline: S(t) = pi + (1 - pi) S_HWW(t), hazard f/S
#' @rdname h0_hww
#' @export
h0_cure_hww <- function(lambda, a, b, cure)
  function(t) { Su <- shww(t, lambda, a, b)
    (1 - cure) * hhww(t, lambda, a, b) * Su / (cure + (1 - cure) * Su) }
## any baseline defined in tv_baselines.R, with its unconstrained parameter vector
#' @rdname h0_hww
#' @export
h0_base <- function(baseline, par) { b <- .base_defs[[baseline]]; function(t) exp(b$logh(t, par)) }

## true log-hazard-ratio functions
#' True treatment-effect functions for simulation
#'
#' Constructors returning log-hazard-ratio functions of time: constant
#' (\code{eta_ph}); a logistic switch on log time from \code{hr_early} to
#' \code{hr_late} centred at \code{tau} with steepness \code{r}
#' (\code{eta_logistic}); the three-regime effect with given hazard ratios at
#' three anchors and transition time \code{tM} (\code{eta_anchor3}); and a
#' Gaussian bump on log time (\code{eta_bump}).
#'
#' @param hr Hazard ratio, or three anchor hazard ratios for \code{eta_anchor3}.
#' @param hr_early,hr_late Early and late hazard ratios.
#' @param tau Centre of the logistic switch.
#' @param r Steepness of the switch.
#' @param anchors Three anchor times.
#' @param tM Transition time.
#' @param hr_base,hr_peak Hazard ratios away from and at the bump's centre.
#' @param centre,width Centre (time) and width (log-time scale) of the bump.
#' @return A function of \code{t} returning the log hazard ratio.
#' @examples
#' eta <- eta_anchor3(c(1.4, 0.5, 1.3), anchors = c(2, 6, 12), tM = 6)
#' exp(eta(c(1, 2, 6, 12, 18)))
#' exp(eta_logistic(1.6, 0.6, tau = 3, r = 4)(c(1, 3, 12)))
#' @export
eta_ph <- function(hr) function(t) rep(log(hr), length(t))
#' @rdname eta_ph
#' @export
eta_logistic <- function(hr_early, hr_late, tau, r)
  function(t) log(hr_early) + (log(hr_late) - log(hr_early)) * stats::plogis(r * (log(t) - log(tau)))
## three-regime (M2) effect defined by hazard ratios at three anchor times
#' @rdname eta_ph
#' @export
eta_anchor3 <- function(hr, anchors, tM) {
  sp <- .effect_spec("smooth", tM = tM)
  psi <- solve(sp$basis(anchors), log(hr))
  f <- function(t) drop(sp$basis(t) %*% psi); attr(f, "psi") <- psi; f
}
## non-monotone effect outside the M2 family: Gaussian bump on log time
#' @rdname eta_ph
#' @export
eta_bump <- function(hr_base, hr_peak, centre, width)
  function(t) log(hr_base) + (log(hr_peak) - log(hr_base)) * exp(-(log(t) - log(centre))^2 / (2 * width^2))

## cumulative hazard on a log-time grid for any h0 and eta (eta = NULL: control)
.H_table <- function(h0, eta = NULL, tmin = 1e-6, tmax = 500, n = 30001) {
  s <- seq(log(tmin), log(tmax), length.out = n); t <- exp(s)
  lf <- log(h0(t)) + s + (if (is.null(eta)) 0 else eta(t))
  f <- exp(lf); ds <- s[2] - s[1]
  H <- f[1] + c(0, cumsum(ds * (f[-1] + f[-n]) / 2))   # H(tmin) ~ h(tmin) tmin
  list(t = t, H = H)
}

## simulate a two-arm trial with uniform accrual, administrative end and dropout
## x_effect: log hazard ratio of a binary prognostic covariate x ~ Bernoulli(x_prob)
#' Simulation of two-arm trials
#'
#' \code{hww_sim_data} simulates a two-arm trial with uniform accrual,
#' administrative censoring, optional exponential dropout and an optional binary
#' prognostic covariate. \code{hww_truth} computes the true anchor log hazard
#' ratios, survival and RMST differences, crossings and ordering for a scenario.
#'
#' @param n Number of patients.
#' @param h0 Baseline hazard function, e.g. from \code{\link{h0_hww}}.
#' @param eta Log-hazard-ratio function, e.g. from \code{\link{eta_ph}}.
#' @param p_treat Probability of assignment to treatment.
#' @param accrual,study_end Accrual period and time of analysis.
#' @param dropout_rate Exponential dropout rate.
#' @param tables Optional precomputed cumulative-hazard tables (for speed).
#' @param x_effect,x_prob Log hazard ratio and prevalence of the covariate.
#' @param times Anchor times.
#' @param tau RMST horizon.
#' @param window Crossing window.
#' @param breaks Interval end points for the RMST decomposition.
#' @return \code{hww_sim_data}: data frame with \code{time}, \code{status},
#'   \code{z} and \code{x}. \code{hww_truth}: list of true values.
#' @examples
#' set.seed(1)
#' h0 <- h0_hww(0.21, 0.9, -0.6); eta <- eta_ph(0.7)
#' d <- hww_sim_data(300, h0, eta, dropout_rate = 0.1)
#' head(d)
#' hww_truth(h0, eta, times = c(2, 6, 12), tau = 18)$rmst_diff
#' @export
hww_sim_data <- function(n, h0, eta, p_treat = 0.5, accrual = 12, study_end = 24,
                        dropout_rate = 0, tables = NULL, x_effect = 0, x_prob = 0.5) {
  if (is.null(tables)) tables <- list(.H_table(h0), .H_table(h0, eta))
  z <- stats::rbinom(n, 1, p_treat)
  x <- stats::rbinom(n, 1, x_prob)
  E <- stats::rexp(n) / exp(x_effect * x)
  inv <- function(tb, e) exp(stats::approx(log(tb$H), log(tb$t), xout = log(e), rule = 2)$y)
  T <- numeric(n)
  T[z == 0] <- inv(tables[[1]], E[z == 0]); T[z == 1] <- inv(tables[[2]], E[z == 1])
  C <- study_end - stats::runif(n, 0, accrual)
  if (dropout_rate > 0) C <- pmin(C, stats::rexp(n, dropout_rate))
  data.frame(time = pmin(T, C), status = as.integer(T <= C), z = z, x = x)
}

## true survival, RMST difference and crossing time for a scenario
#' @rdname hww_sim_data
#' @export
hww_truth <- function(h0, eta, times, tau, window = c(1, tau), breaks = NULL) {
  tb0 <- .H_table(h0); tb1 <- .H_table(h0, eta)
  S <- function(tb, x) exp(-exp(stats::approx(log(tb$t), log(tb$H), xout = log(x), rule = 2)$y))
  g <- seq(1e-6, tau, length.out = 4001); w <- rep(diff(g)[1], length(g)); w[c(1, length(g))] <- w[1] / 2
  rm0 <- sum(S(tb0, g) * w); rm1 <- sum(S(tb1, g) * w)
  tt <- exp(seq(log(window[1]), log(window[2]), length.out = 20000))
  e <- eta(tt)
  k <- which(diff(sign(e)) != 0)
  zeros <- tt[k]
  sd_t <- S(tb1, times) - S(tb0, times)
  rint <- NULL
  if (!is.null(breaks)) {
    br <- sort(unique(c(0, breaks))); cum <- c(0, cumsum((S(tb1, g) - S(tb0, g)) * w))
    cb <- stats::approx(g, cum[-1], xout = pmax(br, g[1]))$y; cb[1] <- 0
    rint <- c(diff(cb), cb[length(cb)])
  }
  list(log_hr = eta(times), rmst0 = rm0, rmst1 = rm1, rmst_diff = rm1 - rm0,
       crossing = if (length(k)) tt[k[1]] else NA_real_, zeros = zeros,
       pattern = if (length(times) == 3) hww_true_pattern(eta(times)) else NA,
       surv_diff = sd_t, rmst_intervals = rint,
       median0 = tb0$t[which.min(abs(tb0$H - log(2)))],
       S0_tau = S(tb0, tau), S1_tau = S(tb1, tau))
}
