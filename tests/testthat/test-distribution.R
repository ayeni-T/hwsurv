pars <- lapply(list(
  increasing = c(lambda = 0.65, a =  0.50, b =  0.80),
  decreasing = c(lambda = 0.65, a = -0.50, b = -0.20),
  bathtub    = c(lambda = 0.65, a = -0.30, b =  0.35),
  unimodal   = c(lambda = 1.77, a =  0.80, b = -0.30),
  constant   = c(lambda = 0.65, a =  0.00, b =  0.00),
  near_bound = c(lambda = 2.00, a = -0.90, b =  1.50)
), function(v) as.list(v))

test_that("a = b reproduces the Weibull distribution", {
  for (b in c(-0.5, 0, 0.7, 2)) {
    w <- hww_weibull_equiv(1.3, b)
    t <- c(0.05, 0.4, 1, 3)
    expect_equal(shww(t, 1.3, b, b),
                 pweibull(t, w$shape, w$scale, lower.tail = FALSE),
                 tolerance = 1e-10)
    expect_equal(dhww(t, 1.3, b, b), dweibull(t, w$shape, w$scale),
                 tolerance = 1e-10)
  }
})

test_that("a = b = 0 is exponential with rate lambda", {
  t <- c(0.1, 1, 5)
  expect_equal(hhww(t, 0.65, 0, 0), rep(0.65, 3))
  expect_equal(shww(t, 0.65, 0, 0), exp(-0.65 * t), tolerance = 1e-12)
})

test_that("H0 matches direct numerical integration of the hazard", {
  for (p in pars) {
    for (t in c(0.01, 0.3, 1.5, 6)) {
      ref <- integrate(function(u) hhww(u, p$lambda, p$a, p$b),
                       0, t, rel.tol = 1e-12, subdivisions = 1000L)$value
      expect_equal(Hhww(t, p$lambda, p$a, p$b), ref,
                   tolerance = 1e-8)
    }
  }
})

test_that("H0 is continuous across the internal split points", {
  p <- pars$bathtub
  for (z in c(1, 50)) {
    t0 <- z / p$lambda
    expect_equal(Hhww(t0 * (1 - 1e-9), p$lambda, p$a, p$b),
                 Hhww(t0 * (1 + 1e-9), p$lambda, p$a, p$b),
                 tolerance = 1e-7)
  }
})

test_that("density integrates to one", {
  for (p in pars) {
    f <- function(x) dhww(x, p$lambda, p$a, p$b)
    # split at 1 / lambda: the density can have an integrable singularity at 0
    m <- 1 / p$lambda
    # substitute x = m v^{1/(a+1)} on [0, m] to remove the x^a singularity
    k <- 1 / (p$a + 1)
    g <- function(v) f(m * v^k) * m * k * v^(k - 1)
    tot <- integrate(g, 0, 1, rel.tol = 1e-9, subdivisions = 1000L)$value +
      integrate(f, m, Inf, rel.tol = 1e-9, subdivisions = 1000L)$value
    expect_equal(tot, 1, tolerance = 1e-7)
  }
})

test_that("cumulative hazard is increasing", {
  t <- c(1e-4, 0.01, 0.1, 0.5, 1, 2, 5, 10, 40, 100)
  for (p in pars) {
    expect_true(all(diff(Hhww(t, p$lambda, p$a, p$b)) > 0))
  }
})

test_that("quantile function inverts the distribution function", {
  u <- c(1e-6, 0.01, 0.25, 0.5, 0.9, 0.999)
  for (p in pars) {
    x <- qhww(u, p$lambda, p$a, p$b)
    expect_equal(phww(x, p$lambda, p$a, p$b), u, tolerance = 1e-9)
  }
})

test_that("random draws follow the distribution (KS test)", {
  set.seed(2026)
  p <- pars$bathtub
  x <- rhww(2000, p$lambda, p$a, p$b)
  ks <- suppressWarnings(ks.test(x, function(q) phww(q, p$lambda, p$a, p$b)))
  expect_gt(ks$p.value, 0.001)
})

test_that("shape theorem matches the numerical hazard", {
  grid <- exp(seq(log(1e-4), log(60), length.out = 4000))
  classify <- function(h) {
    d <- sign(diff(h)); d <- d[d != 0]
    if (!length(d)) return("constant")
    ch <- sum(d[-1] != d[-length(d)])
    if (ch == 0) return(if (d[1] > 0) "increasing" else "decreasing")
    if (ch == 1) return(if (d[1] < 0) "bathtub" else "unimodal")
    "other"
  }
  for (a in c(-0.8, -0.3, 0, 0.4, 1.5)) {
    for (b in c(-0.6, -0.2, 0, 0.3, 1.2)) {
      expect_identical(classify(hhww(grid, 1, a, b)), hww_shape(a, b),
                       label = sprintf("a=%g, b=%g", a, b))
    }
  }
})

test_that("turning point solves d log h / d log t = 0", {
  for (p in list(pars$bathtub, pars$unimodal)) {
    tp <- hww_turning(p$lambda, p$a, p$b)
    expect_equal(hww_slope(tp$t, p$lambda, p$a, p$b), 0,
                 tolerance = 1e-10)
  }
  # protocol values: bathtub minimum ~1.74 y; unimodal peak inside 3 y
  expect_equal(hww_turning(0.65, -0.30, 0.35)$t, 1.74, tolerance = 0.01)
  expect_lt(hww_turning(1.77, 0.80, -0.30)$t, 3)
})

test_that("tail constant gives the survival asymptote", {
  for (p in pars[c("increasing", "bathtub", "near_bound")]) {
    l <- p$lambda; a <- p$a; b <- p$b
    t <- 45 / l
    lhs <- Hhww(t, l, a, b) - (l * t)^(b + 1) / (b + 1)
    expect_equal(lhs, hww_tailconst(a, b), tolerance = 1e-7)
  }
})

test_that("invalid parameters are rejected", {
  expect_error(hhww(1, -1, 0, 0))
  expect_error(hhww(1, 1, -1, 0))
  expect_error(Hhww(1, 1, 0, -1.2))
})
