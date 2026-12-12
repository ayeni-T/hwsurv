test_that("grid cumulative hazard matches Hhww", {
  for (p in list(c(1.3, -0.5, 0.8), c(0.7, 0.6, -0.4), c(2, 0.3, 0.3), c(0.5, -0.8, 1.5))) {
    t <- c(0.01, 0.2, 1, 3, 7)
    G <- .grid_H(p[1], p[2], p[3], tmax = 7)
    expect_equal(.eval_grid(G, t), Hhww(t, p[1], p[2], p[3]), tolerance = 1e-5)
  }
})

test_that("smooth-effect H1 matches direct quadrature", {
  spec <- .effect_spec("smooth", tM = 1)
  psi <- c(-0.3, 0.9, 0.4); lam <- 0.8; a <- -0.4; b <- 0.6
  eta <- function(u) drop(spec$basis(u) %*% psi)
  G <- .grid_H(lam, a, b, tmax = 4, eta = eta)
  for (t in c(0.05, 0.7, 2, 4)) {
    ref <- integrate(function(u) exp(.logh0(u, lam, a, b) + eta(u)), 0, t,
                     rel.tol = 1e-10)$value
    expect_equal(.eval_grid(G, t, "H1"), ref, tolerance = 1e-5)
  }
})

test_that("pw effect H1 is exact piecewise sum", {
  spec <- .effect_spec("pw", cuts = c(0.5, 1.5))
  th <- list(lambda = 1, a = 0.2, b = 0.5, gamma = numeric(0), psi = c(-0.5, 0.2, 0.7))
  t <- c(0.3, 1, 2.5)
  AH <- .arm_H(th, spec, t, 3)
  H <- function(s) Hhww(s, 1, 0.2, 0.5)
  ref <- c(exp(-0.5) * H(0.3),
           exp(-0.5) * H(0.5) + exp(0.2) * (H(1) - H(0.5)),
           exp(-0.5) * H(0.5) + exp(0.2) * (H(1.5) - H(0.5)) + exp(0.7) * (H(2.5) - H(1.5)))
  expect_equal(AH$H1, ref, tolerance = 1e-5)
})

test_that("q-basis bump peaks at tM", {
  spec <- .effect_spec("smooth", tM = 2)
  expect_equal(unname(drop(spec$basis(2))[3]), 1, tolerance = 1e-8)
})

test_that("hww_reg recovers parameters (PH, smooth)", {
  set.seed(11)
  n <- 3000; lam <- 0.9; a <- -0.3; b <- 0.5
  z <- rbinom(n, 1, 0.5); x <- rnorm(n)
  spec <- .effect_spec("smooth", tM = 1)
  psi <- c(-0.4, 0.8, 0.3); gam <- 0.5
  ## simulate by inverting H via a fine grid
  eta <- function(u) drop(spec$basis(u) %*% psi)
  G <- .grid_H(lam, a, b, tmax = 30, eta = eta)
  tg <- exp(G$s) / lam
  E <- rexp(n) / exp(gam * x)
  T <- ifelse(z == 1, exp(approx(log(G$H1), log(tg), xout = log(E), rule = 2)$y),
                      exp(approx(log(G$H0), log(tg), xout = log(E), rule = 2)$y))
  C <- runif(n, 1, 4); time <- pmin(T, C); status <- as.integer(T <= C)
  f <- hww_reg(time, status, z, matrix(x, dimnames = list(NULL, "x")),
              effect = "smooth", tM = 1, times = c(0.25, 1, 2.5))
  expect_equal(f$convergence, 0)
  est <- c(hww_baseline(f), f$par[4:7])
  tru <- c(lam, a, b, gam, psi)
  se <- c(rep(NA, 3), sqrt(diag(f$vcov))[4:7])
  expect_true(all(abs(est[4:7] - tru[4:7]) < 4 * se[4:7]))
  expect_true(abs(est["b"] - b) < 0.3)
  th <- f$theta$table$log_hr
  expect_equal(length(th), 3)
  expect_true(is.finite(hww_contrast(f$theta)$wald))
  r <- hww_rmst(f, tau = 2.5, x0 = 0)
  expect_equal(nrow(r), 3)
})

test_that("logistic effect: H1 matches quadrature and fit recovers HRs", {
  spec <- .effect_spec("logistic")
  psi <- c(0.5, -0.6, log(2), qlogis(3 / 20)); lam <- 0.5; a <- 0.6; b <- -0.3
  eta <- function(u) spec$eta(u, psi)
  G <- .grid_H(lam, a, b, tmax = 10, eta = eta)
  for (t in c(0.3, 2, 6)) {
    ref <- integrate(function(u) exp(.logh0(u, lam, a, b) + eta(u)), 0, t, rel.tol = 1e-10)$value
    expect_equal(.eval_grid(G, t, "H1"), ref, tolerance = 1e-5)
  }
  set.seed(5); n <- 3000; z <- rbinom(n, 1, 0.5)
  tg <- exp(G$s) / lam; E <- rexp(n)
  T <- ifelse(z == 1, exp(approx(log(G$H1), log(tg), xout = log(E), rule = 2)$y),
                      exp(approx(log(G$H0), log(tg), xout = log(E), rule = 2)$y))
  C <- runif(n, 4, 10); time <- pmin(T, C); status <- as.integer(T <= C)
  f <- hww_reg(time, status, z, effect = "logistic", times = c(0.5, 4))
  tr <- eta(c(0.5, 4))
  expect_true(all(abs(f$theta$table$log_hr - tr) < 4 * f$theta$table$se))
  cr <- hww_crossing(f)
  tc <- exp(psi[3]) * (psi[1] / (psi[1] - psi[2]) / (1 - psi[1] / (psi[1] - psi[2])))^(1 / (20 * plogis(psi[4])))
  expect_true(abs(cr$crossing[1] - tc) < 4 * cr$se[1])
})
