test_that("Lambert W lower branch inverts w e^w", {
  x <- -seq(0.001, 0.367, length.out = 50)
  w <- lambertWm1(x)
  expect_lt(max(abs(w * exp(w) - x)), 1e-12)
  expect_true(all(w <= -1))
})

test_that("q inverse and turning point agree with root finding", {
  r <- c(0.05, 0.3, 0.7, 0.95)
  expect_lt(max(abs(hww_q(hww_qinv(r)) - r)), 1e-12)
  tp <- hww_turning(0.5, 0.9, -0.6)$t
  r0 <- -0.6 / (-0.6 - 0.9)
  expect_equal(hww_qinv(r0) / 0.5, tp, tolerance = 1e-8)
})

test_that("three-regime shape and analytic crossings", {
  kap <- 1.256431208 / 6
  psi <- c(-0.4, 0.9, 0.5)                    # |D| < 4|K|, K > 0: interior maximum
  expect_equal(hww_effect_shape(psi, kap)$shape, "interior maximum")
  expect_equal(hww_effect_shape(c(0, 2, 0.1), kap)$shape, "decreasing")
  expect_equal(hww_effect_shape(c(0, -2, 0.1), kap)$shape, "increasing")
  ca <- hww_cross_analytic(psi, kap)
  eta <- function(t) { q <- hww_q(kap * t); psi[1] + psi[2] * q + 4 * psi[3] * q * (1 - q) }
  expect_lt(max(abs(eta(ca$times))), 1e-10)
  expect_equal(hww_cross_analytic(c(0, 0, 0), kap)$n, 0)
})

test_that("anchor parameterisation reproduces eta and classification bounds hold", {
  set.seed(3)
  eta <- eta_anchor3(c(1.4, 0.5, 1.3), c(2, 6, 12), tM = 6)
  expect_equal(exp(eta(c(2, 6, 12))), c(1.4, 0.5, 1.3), tolerance = 1e-10)
  d <- hww_sim_data(400, h0_hww(0.21, 0.9, -0.6), eta, dropout_rate = 0.01)
  f <- hww_reg(d$time, d$status, d$z, effect = "smooth", tM = 6)
  an <- hww_anchor(f, c(2, 6, 12))
  expect_equal(an$eta_from_theta(c(1, 4, 20)), hww_theta(f, c(1, 4, 20))$table$log_hr, tolerance = 1e-8)
  si <- hww_simultaneous(an, nsim = 2e4)
  expect_gt(si$crit, stats::qnorm(0.975)); expect_lt(si$crit, sqrt(stats::qchisq(0.95, 3)))
  cl <- hww_classify(an)
  expect_true(cl$pattern %in% c("decreasing", "increasing", "intermediate minimum", "intermediate maximum", "inconclusive"))
  ri <- hww_rmst_intervals(f, c(3, 9, 18))
  expect_equal(sum(ri$estimate[1:3]), ri$estimate[4], tolerance = 1e-8)
  expect_equal(ri$estimate[4], hww_rmst(f, 18)$estimate[3], tolerance = 1e-3)
})

test_that("generalized gamma with Q = 1 is Weibull", {
  p <- c(1.5, log(0.8), 1); t <- c(0.5, 2, 9)
  expect_equal(hwsurv:::.base_defs$gengamma$H(t, p), (t / exp(1.5))^(1 / 0.8), tolerance = 1e-10)
})
