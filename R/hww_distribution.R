# Hazard-weighted Weibull (HWW) distribution
#
#   h0(t) = lambda (lambda t)^b (1 - exp(-lambda t))^(a - b),  t > 0
#   lambda > 0, a > -1, b > -1
#
# a = limiting early-time log-hazard slope, b = limiting late-time slope:
#   d log h0 / d log t = b + (a - b) q(lambda t),  q(z) = z / (exp(z) - 1).

.check_par <- function(lambda, a, b) {
  if (length(lambda) != 1L || length(a) != 1L || length(b) != 1L)
    stop("lambda, a and b must be scalars")
  if (!is.finite(lambda) || lambda <= 0) stop("lambda must be > 0")
  if (!is.finite(a) || a <= -1) stop("a must be > -1")
  if (!is.finite(b) || b <= -1) stop("b must be > -1")
  invisible(TRUE)
}

## q(z) = z / (exp(z) - 1), with q(0) = 1. Strictly decreasing from 1 to 0.
#' Transition function and Lambert W helper
#'
#' \code{hww_q} evaluates the transition function \eqn{q(u) = u/(e^u - 1)},
#' which decreases from 1 to 0 and governs both the HWW log-hazard slope and the
#' three-regime treatment effect. \code{hww_qinv} solves \eqn{q(z) = r}, and
#' \code{lambertWm1} evaluates the lower branch \eqn{W_{-1}} of the Lambert W
#' function, through which the inverse has the closed form
#' \eqn{z = -W_{-1}(-r e^{-r}) - r}.
#'
#' @param z Nonnegative numeric vector.
#' @param r Value in (0, 1).
#' @param x Value in \eqn{[-e^{-1}, 0)}.
#' @return A numeric vector.
#' @examples
#' hww_q(c(0.5, 1.2564, 3))
#' hww_qinv(0.5)          # about 1.2564
#' lambertWm1(-0.2)
#' @export
hww_q <- function(z) {
  out <- z / expm1(z)
  out[z == 0] <- 1
  out
}

## Local log-hazard slope d log h0 / d log t.
#' @rdname hww_shape
#' @export
hww_slope <- function(t, lambda, a, b) {
  .check_par(lambda, a, b)
  b + (a - b) * hww_q(lambda * t)
}

## Hazard function.
#' @rdname dhww
#' @export
hhww <- function(t, lambda, a, b, log = FALSE) {
  .check_par(lambda, a, b)
  z <- lambda * t
  lh <- rep(-Inf, length(t))
  pos <- t > 0
  zp <- z[pos]
  lh[pos] <- log(lambda) + b * log(zp) + (a - b) * log(-expm1(-zp))
  if (log) lh else exp(lh)
}

# Integral of u^b (1 - exp(-u))^(a - b) over [0, z], for a single z >= 0.
.H_scalar <- function(z, a, b, zmax = 50, rel.tol = 1e-11) {
  if (z <= 0) return(0)
  f <- function(u) u^b * (-expm1(-u))^(a - b)
  z0 <- min(z, 1)
  val <- stats::integrate(f, 0, z0, rel.tol = rel.tol,
                          subdivisions = 500L)$value
  if (z > z0) {
    z1 <- min(z, zmax)
    val <- val + stats::integrate(f, z0, z1, rel.tol = rel.tol,
                                  subdivisions = 500L)$value
    if (z > zmax) {
      # beyond zmax the factor (1 - exp(-u))^(a - b) equals 1 to ~1e-21
      val <- val + (z^(b + 1) - zmax^(b + 1)) / (b + 1)
    }
  }
  val
}

## Cumulative hazard H0(t) = integral_0^{lambda t} u^b (1 - e^{-u})^(a - b) du.
#' @rdname dhww
#' @export
Hhww <- function(t, lambda, a, b) {
  .check_par(lambda, a, b)
  z <- lambda * t
  out <- numeric(length(t))
  if (isTRUE(all.equal(a, b))) {               # Weibull case: closed form
    pos <- t > 0
    out[pos] <- z[pos]^(b + 1) / (b + 1)
    return(out)
  }
  # evaluate once per unique value
  uz <- unique(z)
  uH <- vapply(uz, .H_scalar, numeric(1), a = a, b = b)
  out <- uH[match(z, uz)]
  out[t <= 0] <- 0
  out
}

## Survival function.
#' @rdname dhww
#' @export
shww <- function(t, lambda, a, b, log = FALSE) {
  lS <- -Hhww(t, lambda, a, b)
  if (log) lS else exp(lS)
}

## Distribution function.
#' @rdname dhww
#' @export
phww <- function(q, lambda, a, b, lower.tail = TRUE, log.p = FALSE) {
  H <- Hhww(q, lambda, a, b)
  if (lower.tail) {
    if (log.p) log(-expm1(-H)) else -expm1(-H)
  } else {
    if (log.p) -H else exp(-H)
  }
}

## Density function.
#' The hazard-weighted Weibull (HWW) distribution
#'
#' Density, distribution function, quantile function, random generation,
#' hazard, cumulative hazard and survival function of the HWW distribution with
#' hazard \eqn{h_0(t) = \lambda(\lambda t)^b (1 - e^{-\lambda t})^{a-b}}.
#'
#' The parameters \code{a} and \code{b} are the limiting early- and late-time
#' slopes of the log hazard against log time; \code{a = b} gives the Weibull
#' distribution. The cumulative hazard is computed by quadrature and inverted by
#' root finding.
#'
#' @param x,q,t Vector of times (positive).
#' @param p Vector of probabilities.
#' @param n Number of observations.
#' @param lambda Rate parameter (> 0).
#' @param a Limiting early-time log-hazard slope (> -1).
#' @param b Limiting late-time log-hazard slope (> -1).
#' @param log,log.p Logical; return values on the log scale.
#' @param lower.tail Logical; if \code{TRUE}, probabilities are \eqn{P(T \le q)}.
#' @return \code{dhww} gives the density, \code{phww} the distribution function,
#'   \code{qhww} the quantile function, \code{rhww} random variates,
#'   \code{hhww} the hazard, \code{Hhww} the cumulative hazard and \code{shww}
#'   the survival function.
#' @examples
#' t <- c(1, 6, 12)
#' hhww(t, lambda = 0.2, a = 0.9, b = -0.6)
#' shww(t, lambda = 0.2, a = 0.9, b = -0.6)
#' qhww(0.5, lambda = 0.2, a = 0.9, b = -0.6)
#' set.seed(1); rhww(3, lambda = 0.2, a = 0.9, b = -0.6)
#' @export
dhww <- function(x, lambda, a, b, log = FALSE) {
  ld <- hhww(x, lambda, a, b, log = TRUE) - Hhww(x, lambda, a, b)
  ld[x <= 0] <- -Inf
  if (log) ld else exp(ld)
}

# Solve H0(t) = Hstar for t, single value.
.invH <- function(Hstar, lambda, a, b) {
  if (Hstar <= 0) return(0)
  if (!is.finite(Hstar)) return(Inf)
  # Weibull-type starting guess from the late-slope approximation
  g <- ((b + 1) * Hstar)^(1 / (b + 1)) / lambda
  lo <- log(g) - 2; hi <- log(g) + 2
  fn <- function(lt) log(Hhww(exp(lt), lambda, a, b)) - log(Hstar)
  while (fn(lo) > 0) lo <- lo - 2
  while (fn(hi) < 0) hi <- hi + 2
  exp(stats::uniroot(fn, c(lo, hi), tol = 1e-13)$root)
}

## Quantile function (numerical inversion of H0).
#' @rdname dhww
#' @export
qhww <- function(p, lambda, a, b, lower.tail = TRUE, log.p = FALSE) {
  .check_par(lambda, a, b)
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  if (any(p < 0 | p > 1, na.rm = TRUE)) stop("p must be in [0, 1]")
  Hstar <- -log1p(-p)
  vapply(Hstar, .invH, numeric(1), lambda = lambda, a = a, b = b)
}

## Random generation: T = H0^{-1}(E), E ~ Exp(1).
#' @rdname dhww
#' @export
rhww <- function(n, lambda, a, b) {
  .check_par(lambda, a, b)
  vapply(stats::rexp(n), .invH, numeric(1), lambda = lambda, a = a, b = b)
}

## Hazard shape from the slope parameters (shape theorem).
#' Shape of the HWW hazard
#'
#' \code{hww_shape} classifies the hazard as constant, increasing, decreasing,
#' bathtub-shaped or unimodal from the signs of \code{a} and \code{b};
#' \code{hww_slope} gives the local slope of the log hazard against log time;
#' \code{hww_turning} gives the closed-form turning point of a bathtub or
#' unimodal hazard; \code{hww_tailconst} gives the constant \eqn{C(a,b)} in the
#' tail expansion of the cumulative hazard; and \code{hww_weibull_equiv} gives
#' the Weibull shape and scale (R's parameterization) when \code{a = b}.
#'
#' @inheritParams dhww
#' @param t Vector of times.
#' @return \code{hww_shape}: a character string. \code{hww_slope}: numeric
#'   vector. \code{hww_turning}: list with \code{shape}, turning time \code{t}
#'   and \code{type} (minimum or maximum; \code{NA} for monotone hazards).
#'   \code{hww_tailconst}: a number. \code{hww_weibull_equiv}: list with
#'   \code{shape} and \code{scale}.
#' @examples
#' hww_shape(0.9, -0.6)
#' hww_turning(lambda = 0.2, a = 0.9, b = -0.6)
#' hww_slope(c(1, 10), lambda = 0.2, a = 0.9, b = -0.6)
#' hww_tailconst(0.9, -0.6)
#' hww_weibull_equiv(lambda = 0.2, b = 0.5)
#' @export
hww_shape <- function(a, b) {
  if (a == 0 && b == 0) return("constant")
  if (a >= 0 && b >= 0) return("increasing")
  if (a <= 0 && b <= 0) return("decreasing")
  if (a < 0 && b > 0) return("bathtub")
  "unimodal"
}

## Interior turning point of the hazard (bathtub minimum or unimodal maximum).
## Solves b + (a - b) q(lambda t) = 0, i.e. q(lambda t) = b / (b - a).
#' @rdname hww_shape
#' @export
hww_turning <- function(lambda, a, b) {
  .check_par(lambda, a, b)
  shape <- hww_shape(a, b)
  if (!shape %in% c("bathtub", "unimodal"))
    return(list(shape = shape, t = NA_real_, type = NA_character_))
  r <- b / (b - a)                       # in (0, 1)
  hi <- 1
  while (hww_q(hi) > r) hi <- hi * 2
  z <- stats::uniroot(function(z) hww_q(z) - r, c(1e-12, hi), tol = 1e-14)$root
  list(shape = shape, t = z / lambda,
       type = if (shape == "bathtub") "minimum" else "maximum")
}

## Tail constant C(a, b) = integral_0^Inf u^b [(1 - e^{-u})^(a - b) - 1] du,
## so that S0(t) ~ exp(-C) exp{-(lambda t)^(b + 1) / (b + 1)} as t -> Inf.
#' @rdname hww_shape
#' @export
hww_tailconst <- function(a, b) {
  if (a <= -1 || b <= -1) stop("a, b must be > -1")
  if (a == b) return(0)
  f <- function(u) u^b * ((-expm1(-u))^(a - b) - 1)
  stats::integrate(f, 0, 1, rel.tol = 1e-11, subdivisions = 500L)$value +
    stats::integrate(f, 1, Inf, rel.tol = 1e-11, subdivisions = 500L)$value
}

## Weibull parameters (R's shape/scale) equivalent to HWW when a = b.
#' @rdname hww_shape
#' @export
hww_weibull_equiv <- function(lambda, b) {
  k <- b + 1
  list(shape = k, scale = (b + 1)^(1 / k) / lambda)
}
