# Means and variances where a parameter overflows or underflows

test_that("the log of an inverse link is finite where the link is not", {
  eta <- c(-800, -50, -1, 0, 2, 40, 800)
  for (link in c("log", "logit", "probit", "cauchy", "cloglog")) {
    scale <- if (link == "log") NA_real_ else 10
    exact <- log(.inv_link(eta, link, scale))
    computed <- .log_inv_link(eta, link, scale)
    usable <- is.finite(exact)
    expect_equal(computed[usable], exact[usable], tolerance = 1e-12)
    expect_false(anyNA(computed))
  }
  expect_identical(.log_inv_link(c(-800, 800), "log"), c(-800, 800))
  expect_equal(.log_inv_link(-800, "logit", 10), log(10) - 800)
})

test_that("rows that overflow are integrated on the log scale", {
  # beta below and above the range of a double; the last row is ordinary
  log_params <- rbind(
    c(6, -1000, 0, 24, -4.2),
    c(7.5, 800, -5.2, 2, 0),
    c(log(2), log(3), 0, log(1.5), log(0.8))
  )
  params <- exp(log_params)
  expected <- .Call(C_gkw_moments, log_params)
  expect_warning(
    without <- .gkw_moments(params, "gkw", warn = "mean"), "2 observation"
  )
  expect_no_warning(
    with <- .gkw_moments(params, "gkw", log_params = log_params)
  )
  expect_true(all(is.na(without$mean[1:2])))
  expect_equal(with$mean, expected[, 1L], tolerance = 1e-12)
  expect_equal(with$variance, expected[, 2L], tolerance = 1e-12)
  expect_true(all(is.finite(c(with$mean, with$variance))))
  # A row inside the range of a double is not changed
  expect_identical(with$mean[3L], without$mean[3L])
  expect_identical(with$variance[3L], without$variance[3L])
})

test_that("the integral continues the closed form of kw", {
  # E(Y) = beta B(1 + 1/alpha, beta), with beta just inside the range of a
  # double and the mean of order 1
  alpha <- 1000
  log_beta <- c(690, 700)
  closed <- exp(log_beta + lbeta(1 + 1 / alpha, exp(log_beta)))
  log_params <- cbind(log(alpha), log_beta, 0, -Inf, 0)
  expect_equal(
    .Call(C_gkw_moments, log_params)[, 1L], closed,
    tolerance = 1e-8
  )
})

test_that("rows outside the parameter space are still NA", {
  params <- rbind(c(-1, 2, 1, 0, 1), c(2, 3, 1, 0, 1))
  log_params <- suppressWarnings(log(params))
  expect_warning(
    out <- .gkw_moments(params, "kw", warn = "mean", log_params = log_params),
    "1 observation"
  )
  expect_true(is.na(out$mean[1L]))
  expect_true(is.finite(out$mean[2L]))
})

test_that("predict() and residuals() use the log scale", {
  set.seed(1)
  n <- 100
  x <- rnorm(n)
  y <- rbeta(n, 2 * plogis(x), 2 * (1 - plogis(x)))
  fit <- suppressWarnings(
    gkwreg(y ~ x | x | 1 | 1, data = data.frame(y, x), family = "kkw")
  )
  # At x = 10: alpha = exp(6), log(beta) = -1000, where beta underflows to 0,
  # delta = exp(24) and lambda = exp(-4.2)
  fit$coefficients[] <- c(6, 0, 0, -100, 24, -4.2)
  row <- rbind(c(6, -1000, 0, 24, -4.2))
  expected <- .Call(C_gkw_moments, row)
  new <- data.frame(x = c(0, 10))

  expect_no_warning(mean <- predict(fit, new))
  expect_equal(unname(mean[2L]), expected[1L, 1L], tolerance = 1e-12)
  expect_no_warning(variance <- predict(fit, new, type = "variance"))
  expect_equal(unname(variance[2L]), expected[1L, 2L], tolerance = 1e-12)
  expect_true(all(is.finite(c(mean, variance))))

  r <- .gkw_residuals(0.3, exp(row), "kkw", "pearson", log_params = row)
  expect_equal(r, (0.3 - expected[1L, 1L]) / sqrt(expected[1L, 2L]))
})

test_that("log-scale distribution functions match gkwdist inside a double", {
  set.seed(7)
  n <- 500
  params <- cbind(
    exp(runif(n, -2, 3)), exp(runif(n, -3, 4)), exp(runif(n, -2, 2)),
    ifelse(runif(n) < 0.3, 0, exp(runif(n, -3, 3))), exp(runif(n, -3, 3))
  )
  y <- runif(n, 0.001, 0.999)
  u <- runif(n)
  a <- function(f, x, ...) {
    f(x, params[, 1], params[, 2], params[, 3], params[, 4], params[, 5], ...)
  }
  lp <- log(params)
  expect_equal(.gkw_dist_log("d", y, lp, log = TRUE),
    a(gkwdist::dgkw, y, log = TRUE),
    tolerance = 1e-11
  )
  expect_equal(.gkw_dist_log("p", y, lp), a(gkwdist::pgkw, y),
    tolerance = 1e-11
  )
  expect_equal(
    .gkw_dist_log("p", y, lp, lower.tail = FALSE, log.p = TRUE),
    a(gkwdist::pgkw, y, lower.tail = FALSE, log.p = TRUE),
    tolerance = 1e-11
  )
  expect_equal(.gkw_dist_log("q", u, lp), a(gkwdist::qgkw, u),
    tolerance = 1e-11
  )
})

test_that("log-scale distribution functions are accurate beyond a double", {
  # References computed with 1200 significant digits
  under <- rbind(c(6, -1000, 0, 24, -4.2))
  over <- rbind(c(7.5, 800, -5.2, 2, 0))
  expect_equal(.gkw_dist_log("d", 0.2, under, log = TRUE),
    2.1964352978669572,
    tolerance = 1e-12
  )
  expect_equal(.gkw_dist_log("p", 0.05, under, log.p = TRUE),
    -9.1187557711825424,
    tolerance = 1e-12
  )
  expect_equal(
    .gkw_dist_log("p", 0.05, under, lower.tail = FALSE, log.p = TRUE),
    -0.00010959695428511507,
    tolerance = 1e-12
  )
  expect_equal(.gkw_dist_log("q", 0.3, under), 0.19036104082188578,
    tolerance = 1e-12
  )
  expect_equal(.gkw_dist_log("d", 0.6, over, log = TRUE),
    2.1435684138906733,
    tolerance = 1e-12
  )
  expect_equal(
    .gkw_dist_log("p", 0.6, over, lower.tail = FALSE, log.p = TRUE),
    -0.71972529736805802,
    tolerance = 1e-12
  )
  expect_equal(.gkw_dist_log("q", 0.3, over), 0.56856700572002147,
    tolerance = 1e-12
  )
  # Values outside (0, 1) and missing values
  lp <- under[rep(1, 5), ]
  expect_identical(
    .gkw_dist_log("p", c(0, 1, -1, 2, NA), lp), c(0, 1, 0, 1, NA)
  )
  expect_identical(
    .gkw_dist_log("d", c(0, 1, -1, 2, NA), lp), c(0, 0, 0, 0, NA)
  )
  expect_identical(.gkw_dist_log("q", c(0, 1, NA), lp[1:3, ]), c(0, 1, NA))
})

test_that("quantile residuals and densities use the log scale", {
  row <- rbind(c(6, -1000, 0, 24, -4.2))
  params <- exp(row)
  expect_true(is.na(.gkw_dist(gkwdist::pgkw, 0.05, params)))
  expect_equal(
    .gkw_dist(gkwdist::pgkw, 0.05, params, log.p = TRUE, log_params = row),
    -9.1187557711825424,
    tolerance = 1e-12
  )
  r <- .gkw_residuals(0.05, params, "kkw", "quantile", log_params = row)
  expect_equal(r, qnorm(-9.1187557711825424, log.p = TRUE), tolerance = 1e-10)
  expect_no_warning(.warn_outside(params, "residual", row))
  expect_warning(.warn_outside(params, "residual"), "1 observation")
})

test_that("gamma or delta outside the range of a double stays NA", {
  # Only alpha, beta and lambda are used on the log scale
  log_params <- rbind(
    c(0, 0, -800, 0, 0), c(0, 0, 800, 0, 0), c(0, 0, 0, 800, 0)
  )
  params <- exp(log_params)
  expect_identical(.gkw_on_log(params, log_params), rep(FALSE, 3))
  expect_warning(
    out <- .gkw_moments(params, "gkw", warn = "mean", log_params = log_params),
    "3 observation"
  )
  expect_true(all(is.na(out$mean)))
  expect_warning(.warn_outside(params, "density", log_params), "3 observation")
})

test_that("tails and quantiles stay accurate for a small gamma", {
  # u = exp(-W) is subnormal or 0 here; references with 50 digits
  lp <- rbind(c(-800, 0, log(0.001), 0, 806))[rep(1, 4), ]
  expect_equal(
    .gkw_dist_log("p", c(0.3, 0.1, 0.01, 1e-4), lp,
      lower.tail = FALSE, log.p = TRUE
    ),
    c(
      -0.95677677708765093, -0.50314094412327114, -0.1697952266160887,
      -0.024664005957139468
    ),
    tolerance = 1e-11
  )
  expect_no_warning(q <- .gkw_dist_log("q", c(1e-3, 0.1, 0.5, 0.9), lp))
  expect_equal(q,
    c(
      3.6531499545541955e-8, 0.0033126217790965582, 0.17895559148403451,
      0.76824996682989012
    ),
    tolerance = 1e-11
  )
})

test_that("a tiny survival probability keeps its digits", {
  # log S = -9.1053e-17 with 50 digits
  lp <- rbind(c(log(0.5), -712, log(0.05), log(2), log(0.7)))
  expect_equal(
    .gkw_dist_log("p", 1e-300, lp, lower.tail = FALSE, log.p = TRUE),
    -9.1053e-17,
    tolerance = 1e-4
  )
})

test_that("log-scale quantiles are accurate for extreme gamma and delta", {
  # References with 1700 digits. delta = exp(390.5), where qbeta() gives NaN
  big_delta <- rbind(c(7.5, 3578, -8.625, 390.5, 3.5))[rep(1, 3), ]
  u <- c(0.5, 0.995, 0.999)
  y <- c(0.12874259450347765, 0.13725239254850017, 0.13730362670002487)
  expect_no_warning(q <- .gkw_dist_log("q", u, big_delta))
  expect_equal(q, y, tolerance = 1e-12)
  expect_equal(.gkw_dist_log("p", y, big_delta), u, tolerance = 1e-9)
  expect_equal(
    .gkw_dist_log("q", log1p(-u), big_delta, lower.tail = FALSE, log.p = TRUE),
    y,
    tolerance = 1e-12
  )
  # gamma = exp(60): W is about 1e-26
  big_gamma <- rbind(c(7, 900, 60, -Inf, -57))
  expect_equal(.gkw_dist_log("q", 0.3, big_gamma), 0.44054591859391560,
    tolerance = 1e-12
  )
  expect_equal(.gkw_dist_log("p", 0.44054591859391560, big_gamma), 0.3,
    tolerance = 1e-9
  )
  # gamma = exp(-50): W is about 1e21
  small_gamma <- rbind(c(7, 900, -50, 1, 49))
  expect_equal(.gkw_dist_log("q", 0.5, small_gamma), 0.43940321950992680,
    tolerance = 1e-12
  )
  expect_equal(.gkw_dist_log("p", 0.43940321950992680, small_gamma), 0.5,
    tolerance = 1e-9
  )
})

test_that("log-scale quantiles invert the distribution function", {
  set.seed(11)
  n <- 400
  gamma <- runif(n, -60, 100)
  delta <- ifelse(runif(n) < 0.2, -Inf, runif(n, -5, 600))
  u <- runif(n, 0.001, 0.999)
  # lambda near the scale of W keeps the quantile inside (0, 1)
  lw <- .log_w_beta_quantile(
    log(u), log1p(-u), exp(gamma), exp(delta) + 1,
    lbeta(exp(gamma), exp(delta) + 1)
  )
  expect_true(all(is.finite(lw)))
  tails <- .log_beta_tails(
    lw, exp(gamma), exp(delta) + 1, lbeta(exp(gamma), exp(delta) + 1)
  )
  expect_equal(exp(tails$lower) + exp(tails$upper), rep(1, n),
    tolerance = 1e-10
  )
  # The distribution function at neighbors of the quantile brackets u
  eps <- 1e-12 * pmax(1, abs(lw))
  at <- function(t) {
    exp(.log_beta_tails(
      t, exp(gamma), exp(delta) + 1, lbeta(exp(gamma), exp(delta) + 1)
    )$lower)
  }
  expect_true(all(at(lw - eps) >= u - 1e-9 & at(lw + eps) <= u + 1e-9))
})

test_that("quantiles near 1 of a fit with an extreme delta are finite", {
  skip_if_not_installed("betareg")
  data("GasolineYield", package = "betareg", envir = environment())
  fit <- suppressWarnings(
    gkwreg(yield ~ batch + temp, GasolineYield, family = "gkw")
  )
  q <- predict(fit, type = "quantile", at = c(0.5, 0.99, 0.995, 0.9999))
  expect_false(anyNA(q))
  expect_true(all(apply(q, 1, diff) > 0))
})

test_that("beta and gamma tails keep their digits for tiny shapes", {
  # log(1 + a) terms would round off a; first-order values are exact here
  a <- c(1e-30, 1e-20, 1e-15)
  euler <- -digamma(1)
  g <- .log_gamma_tails(rep(-701, 3), a)
  expect_equal(g$lower / a, rep(-701 + euler, 3), tolerance = 1e-12)
  expect_equal(g$upper, log(a) + log(701 - euler), tolerance = 1e-12)
  # b = 1: P(U <= exp(-W)) = exp(-a W)
  b <- .log_beta_tails(rep(log(800), 3), a, rep(1, 3), lbeta(a, 1))
  expect_equal(b$lower / a, rep(-800, 3), tolerance = 1e-12)
  expect_equal(b$upper, log(a) + log(800), tolerance = 1e-12)
})

test_that("beta quantiles and far tails are right for unequal shapes", {
  # References from quadrature with 45 to 700 digits; pbeta(log.p = TRUE)
  # returns wrong values in these tails
  tails <- function(lw, a, b) .log_beta_tails(lw, a, b, lbeta(a, b))
  a <- c(39.542171727816914, 29.786398816176174)
  b <- c(841685380045574.25, 1192330629474325.5)
  expect_equal(
    .log_w_beta_quantile(
      c(-0.32551597905463386, -0.84348172671742261),
      c(-1.2806905820246888, -0.56248747557052625), a, b, lbeta(a, b)
    ),
    c(3.4211609144868134, 3.4456738157809175),
    tolerance = 1e-12
  )
  expect_equal(
    tails(
      c(2.1151168587603801, 3.2202575027416875, 3.427101121904641),
      c(10.653076695395102, 39.071061572769359, 24.950575117529155),
      c(2645460.6986008747, 53706994828754.438, 17776950559222144)
    )$upper,
    c(-615.31993230594055, -573.20423671044695, -652.85498258658037),
    tolerance = 1e-11
  )
  expect_equal(
    tails(
      c(-22.89884510783909, -17.195100704266039),
      c(6064953052611.9658, 27031048507.988571),
      c(27.021678486445285, 33.686268119062248)
    )$lower,
    c(-579.8794589471076, -781.54509778533604),
    tolerance = 1e-11
  )
  # Equal huge shapes: U is 1/2 in double precision
  expect_equal(
    .log_w_beta_quantile(
      rep(log(0.3), 4), rep(log(0.7), 4), 10^c(20, 30, 110, 200),
      10^c(20, 30, 110, 200), lbeta(10^c(20, 30, 110, 200), 10^c(20, 30, 110, 200))
    ),
    rep(log(log(2)), 4),
    tolerance = 1e-9
  )
  # Invalid probabilities give NaN without a warning
  lp <- rbind(c(0, 0, 0, 0, 0))[rep(1, 3), ]
  expect_no_warning(q <- .gkw_dist_log("q", c(-0.1, 1.1, 0.5), lp))
  expect_identical(is.nan(q), c(TRUE, TRUE, FALSE))
  expect_no_warning(q <- .gkw_dist_log("q", c(0.1, 0, -1), lp, log.p = TRUE))
  expect_identical(is.nan(q), c(TRUE, FALSE, FALSE))
  # No warnings from pbeta() at ordinary shapes
  expect_no_warning(
    .gkw_dist_log("q", 0.23130895187146963,
      rbind(c(0, 0, log(36.361798754590716), log(8495.6276226851714), 0))
    )
  )
})

test_that("alpha and lambda beyond exp(709) keep their product", {
  # With beta = gamma = 1, delta = 0 and large alpha, F(y) = y^(alpha lambda)
  lp <- rbind(c(1000, 0, 0, -Inf, -1000))
  expect_equal(.gkw_dist_log("p", 0.5, lp), 0.5, tolerance = 1e-12)
  expect_equal(.gkw_dist_log("q", 0.4, lp), 0.4, tolerance = 1e-12)
  expect_equal(.gkw_dist_log("d", 0.5, lp), 1, tolerance = 1e-12)
})
