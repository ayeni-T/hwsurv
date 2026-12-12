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

#' q(z) = z / (exp(z) - 1), with q(0) = 1. Strictly decreasing from 1 to 0.
hww_q <- function(z) {
  out <- z / expm1(z)
  out[z == 0] <- 1
  out
}

#' Local log-hazard slope d log h0 / d log t.
hww_slope <- function(t, lambda, a, b) {
  .check_par(lambda, a, b)
  b + (a - b) * hww_q(lambda * t)
}

#' Hazard function.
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

#' Cumulative hazard H0(t) = integral_0^{lambda t} u^b (1 - e^{-u})^(a - b) du.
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

#' Survival function.
shww <- function(t, lambda, a, b, log = FALSE) {
  lS <- -Hhww(t, lambda, a, b)
  if (log) lS else exp(lS)
}

#' Distribution function.
phww <- function(q, lambda, a, b, lower.tail = TRUE, log.p = FALSE) {
  H <- Hhww(q, lambda, a, b)
  if (lower.tail) {
    if (log.p) log(-expm1(-H)) else -expm1(-H)
  } else {
    if (log.p) -H else exp(-H)
  }
}

#' Density function.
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

#' Quantile function (numerical inversion of H0).
qhww <- function(p, lambda, a, b, lower.tail = TRUE, log.p = FALSE) {
  .check_par(lambda, a, b)
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  if (any(p < 0 | p > 1, na.rm = TRUE)) stop("p must be in [0, 1]")
  Hstar <- -log1p(-p)
  vapply(Hstar, .invH, numeric(1), lambda = lambda, a = a, b = b)
}

#' Random generation: T = H0^{-1}(E), E ~ Exp(1).
rhww <- function(n, lambda, a, b) {
  .check_par(lambda, a, b)
  vapply(stats::rexp(n), .invH, numeric(1), lambda = lambda, a = a, b = b)
}

#' Hazard shape from the slope parameters (shape theorem).
hww_shape <- function(a, b) {
  if (a == 0 && b == 0) return("constant")
  if (a >= 0 && b >= 0) return("increasing")
  if (a <= 0 && b <= 0) return("decreasing")
  if (a < 0 && b > 0) return("bathtub")
  "unimodal"
}

#' Interior turning point of the hazard (bathtub minimum or unimodal maximum).
#' Solves b + (a - b) q(lambda t) = 0, i.e. q(lambda t) = b / (b - a).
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

#' Tail constant C(a, b) = integral_0^Inf u^b [(1 - e^{-u})^(a - b) - 1] du,
#' so that S0(t) ~ exp(-C) exp{-(lambda t)^(b + 1) / (b + 1)} as t -> Inf.
hww_tailconst <- function(a, b) {
  if (a <= -1 || b <= -1) stop("a, b must be > -1")
  if (a == b) return(0)
  f <- function(u) u^b * ((-expm1(-u))^(a - b) - 1)
  stats::integrate(f, 0, 1, rel.tol = 1e-11, subdivisions = 500L)$value +
    stats::integrate(f, 1, Inf, rel.tol = 1e-11, subdivisions = 500L)$value
}

#' Weibull parameters (R's shape/scale) equivalent to HWW when a = b.
hww_weibull_equiv <- function(lambda, b) {
  k <- b + 1
  list(shape = k, scale = (b + 1)^(1 / k) / lambda)
}
