# Starting points of fits with bounded links

bounded_links <- c("logit", "probit", "cauchy", "cloglog")

test_that("the unit start puts every bounded parameter at 1", {
  X <- list(alpha = cbind(1, c(0.2, 0.5, 0.9)), beta = matrix(1, 3, 1))
  for (l in bounded_links) {
    for (s in c(1.5, 10, 1e4)) {
      link <- list(alpha = l, beta = "log")
      scale <- list(alpha = s, beta = NA_real_)
      b <- .gkw_unit_start(X, link, scale, "alpha")
      expect_equal(
        .inv_link(drop(X$alpha %*% b[1:2]), l, s), rep(1, 3),
        tolerance = 1e-8
      )
      expect_identical(b[3], 0)
    }
  }
})

test_that("a bounded parameter that cannot be 1 starts at zero", {
  no_constant <- list(alpha = matrix(c(0.2, 0.5, 0.9), 3, 1))
  link <- list(alpha = "logit")
  expect_identical(
    .gkw_unit_start(no_constant, link, list(alpha = 10), "alpha"), 0
  )
  # A bound of 1 or less excludes the value 1
  intercept <- list(alpha = matrix(1, 3, 1))
  for (s in c(0.5, 1)) {
    expect_identical(
      .gkw_unit_start(intercept, link, list(alpha = s), "alpha"), 0
    )
  }
})

test_that("intercept-only fits do not depend on the link or its bound", {
  # A constant parameter below the bound is the same model under every link
  set.seed(101)
  d <- data.frame(y = gkwdist::rkw(200, alpha = 2, beta = 3))
  for (family in c("kw", "beta")) {
    reference <- as.numeric(logLik(gkwreg(y ~ 1, data = d, family = family)))
    for (l in bounded_links) {
      for (s in c(10, 100, 1e4)) {
        fit <- gkwreg(y ~ 1,
          data = d, family = family, link = l, link_scale = s,
          control = gkw_control(hessian = FALSE)
        )
        expect_equal(as.numeric(logLik(fit)), reference,
          tolerance = 1e-5, info = paste(family, l, s)
        )
      }
    }
  }
})

test_that("a fit is not below the fit started at zero", {
  data("retinal", package = "gkwreg", envir = environment())
  f <- Gas ~ LogT + LogT2 + Level | LogT + Level
  for (l in bounded_links) {
    for (s in c(10, 1e4)) {
      args <- list(f,
        data = retinal, family = "kw",
        link = list(beta = l), link_scale = list(beta = s)
      )
      fit <- do.call(gkwreg, c(args, list(
        control = gkw_control(hessian = FALSE)
      )))
      from_zero <- suppressWarnings(do.call(gkwreg, c(args, list(
        control = gkw_control(
          start = list(alpha = rep(0, 4)), hessian = FALSE
        )
      ))))
      expect_gte(as.numeric(logLik(fit)), as.numeric(logLik(from_zero)) - 1e-6)
      # Far above the value reached from the middle of a wide range
      expect_gt(as.numeric(logLik(fit)), 115)
    }
  }
})

test_that("the log start reproduces the estimates under the log link", {
  set.seed(102)
  y <- gkwdist::rkw(200, alpha = 2, beta = 3)
  X <- list(alpha = matrix(1, 200, 1), beta = matrix(1, 200, 1))
  estimate <- exp(unname(coef(gkwreg(y ~ 1, family = "kw"))))
  for (l in bounded_links) {
    b <- .gkw_log_start(
      "kw", X, y,
      link = list(alpha = l, beta = "log"),
      link_scale = list(alpha = 50, beta = NA_real_),
      bounded = "alpha", control = gkw_control()
    )
    expect_equal(
      c(.inv_link(b[1], l, 50), exp(b[2])), estimate,
      tolerance = 1e-5, info = l
    )
  }
})

test_that("a wide bound does not stop a three-parameter fit far from the solution", {
  set.seed(2)
  x <- runif(300, -1, 1)
  d <- data.frame(x = x, y = rbeta(300, exp(3 + x), exp(4 - x)))
  fit <- gkwreg(y ~ x | x,
    data = d, family = "mc", link = "logit", link_scale = 1e4,
    control = gkw_control(hessian = FALSE)
  )
  # The log link gives 520.2
  expect_gt(as.numeric(logLik(fit)), 500)
})

test_that("a larger family with bounded links is not below its nested family", {
  set.seed(103)
  d <- data.frame(y = gkwdist::rkw(150, alpha = 2, beta = 3))
  loglik <- function(family, scale) {
    as.numeric(logLik(suppressWarnings(gkwreg(y ~ 1,
      data = d, family = family, link = "logit", link_scale = scale,
      control = gkw_control(hessian = FALSE)
    ))))
  }
  for (s in c(10, 1e4)) {
    expect_gte(loglik("bkw", s), loglik("beta", s) - 1e-6)
  }
})

test_that("a starting point that fails is skipped", {
  set.seed(104)
  d <- data.frame(y = gkwdist::rkw(100, alpha = 2, beta = 3))
  reference <- as.numeric(logLik(gkwreg(y ~ 1, data = d, family = "kw")))
  local_mocked_bindings(.gkw_log_start = function(...) stop("no start"))
  fit <- gkwreg(y ~ 1, data = d, family = "kw", link = "logit")
  expect_equal(as.numeric(logLik(fit)), reference, tolerance = 1e-5)
})

test_that("a fit in which every starting point fails is an error", {
  d <- data.frame(y = c(0.2, 0.4, 0.5, 0.7))
  local_mocked_bindings(.gkw_optimize = function(...) stop("no solution"))
  expect_error(
    gkwreg(y ~ 1, data = d, family = "kw", link = "logit"), "no solution"
  )
})
