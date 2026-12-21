# Case weights: weighted likelihood in both engines, equivalence with
# replicated rows, zero weights, scale invariance, validation and methods.

weights_data <- function(n = 60, seed = 42) {
  set.seed(seed)
  d <- data.frame(x1 = stats::runif(n, -1, 1), x2 = stats::rnorm(n))
  d$y <- gkwdist::rkw(n,
    alpha = exp(0.6 + 0.4 * d$x1), beta = exp(1 + 0.3 * d$x2)
  )
  d$wt <- sample(1:3, n, replace = TRUE)
  d
}

# gkwreg() without warnings, called in the caller's frame so that the stored
# call can be evaluated again by update()
quiet_fit <- function(...) {
  call <- match.call()
  call[[1L]] <- quote(gkwreg)
  suppressWarnings(eval(call, parent.frame()))
}

# Families whose maximum is well determined by weights_data(); in gkw and bkw
# the log-likelihood is flat in some directions, so only its value is unique
regular_families <- c("kkw", "ekw", "mc", "kw", "beta")

# Closed-form likelihood ------------------------------------------------------

weighted_case <- function(family, link_name, n = 40) {
  modeled <- .get_family_param_info(family)$names
  set.seed(77)
  x <- stats::runif(n, -1, 1)
  z <- stats::rnorm(n)
  designs <- list(
    cbind(1, x), cbind(1, z), matrix(1, n, 1L), cbind(1, x, z), cbind(1, z)
  )
  scale <- if (link_name == "log") NA_real_ else 6
  list(
    family = family,
    X = stats::setNames(designs[seq_along(modeled)], modeled),
    y = stats::runif(n, 0.01, 0.99),
    link = stats::setNames(as.list(rep(link_name, length(modeled))), modeled),
    link_scale = stats::setNames(
      as.list(rep(scale, length(modeled))), modeled
    ),
    weights = stats::runif(n, 0.05, 20)
  )
}

n_coef <- function(case) sum(vapply(case$X, ncol, 1L))

test_that("weighted closed-form derivatives match numerical derivatives", {
  skip_if_not_installed("numDeriv")
  for (fam in c("kw", "beta", "gkw")) {
    for (link_name in c("log", "logit")) {
      case <- weighted_case(fam, link_name)
      closed <- do.call(.gkw_closed_form, case)
      b <- rep(c(0.3, -0.2), length.out = n_coef(case))
      out <- closed(b)
      gradient <- numDeriv::grad(function(b) closed(b, 0L)$value, b)
      hessian <- numDeriv::jacobian(function(b) closed(b, 1L)$gradient, b)
      expect_lt(max(abs(out$gradient - gradient)) / max(abs(gradient)), 1e-7)
      expect_lt(max(abs(out$hessian - hessian)) / max(abs(hessian)), 1e-7)
      expect_identical(out$hessian, t(out$hessian))
    }
  }
})

test_that("weighted closed form matches TMB and the sum of weighted rows", {
  relative <- function(a, b) max(abs(a - b)) / max(1, abs(b))
  for (fam in c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")) {
    for (link_name in c("log", "cloglog")) {
      case <- weighted_case(fam, link_name)
      tmb <- do.call(.gkw_tmb_object, case)
      closed <- do.call(.gkw_closed_form, case)
      b <- stats::runif(n_coef(case), -0.5, 0.5)
      out <- closed(b)
      expect_lt(relative(out$value, tmb$fn(b)), 1e-11)
      expect_lt(relative(out$gradient, as.numeric(tmb$gr(b))), 1e-10)
      expect_lt(relative(out$hessian, tmb$he(b)), 1e-9)

      # Value, gradient and Hessian are weighted sums over the rows
      unweighted <- case
      unweighted$weights <- NULL
      rows <- lapply(seq_along(case$y), function(i) {
        one <- unweighted
        one$X <- lapply(one$X, function(x) x[i, , drop = FALSE])
        one$y <- one$y[i]
        do.call(.gkw_closed_form, one)(b)
      })
      w <- case$weights
      value <- sum(w * vapply(rows, function(r) r$value, 0))
      gradient <- Reduce(`+`, Map(function(r, wi) wi * r$gradient, rows, w))
      hessian <- Reduce(`+`, Map(function(r, wi) wi * r$hessian, rows, w))
      expect_lt(relative(out$value, value), 1e-12)
      expect_lt(relative(out$gradient, gradient), 1e-11)
      expect_lt(relative(out$hessian, hessian), 1e-11)
    }
  }
})

test_that("weights of the wrong length are an error in the compiled code", {
  case <- weighted_case("kw", "log")
  case$weights <- case$weights[-1L]
  closed <- do.call(.gkw_closed_form, case)
  expect_error(closed(numeric(n_coef(case))), "'w' must be NULL")
  expect_error(do.call(.gkw_tmb_object, case), "do not conform")
})

# Fits ------------------------------------------------------------------------

test_that("weights of 1 give the unweighted fit exactly", {
  d <- weights_data()
  for (fam in c("kw", "gkw")) {
    f0 <- quiet_fit(y ~ x1 | x2, data = d, family = fam)
    f1 <- quiet_fit(y ~ x1 | x2, data = d, family = fam, weights = rep(1, 60))
    expect_identical(coef(f1), coef(f0))
    expect_identical(logLik(f1), logLik(f0))
    expect_identical(vcov(f1), vcov(f0))
    expect_identical(fitted(f1), fitted(f0))
    expect_identical(residuals(f1, "quantile"), residuals(f0, "quantile"))
    expect_identical(f1$rmse, f0$rmse)
    expect_identical(f1$fitted_parameters, f0$fitted_parameters)
    expect_identical(BIC(f1), BIC(f0))
    expect_null(weights(f0))
    expect_identical(weights(f1), rep(1, 60))

    # Equal weights c: the same estimates, log-likelihood times c
    f3 <- quiet_fit(y ~ x1 | x2, data = d, family = fam, weights = rep(3, 60))
    expect_identical(coef(f3), coef(f0))
    expect_equal(f3$loglik, 3 * f0$loglik, tolerance = 1e-14)
    expect_equal(vcov(f3), vcov(f0) / 3, tolerance = 1e-13)
    expect_identical(nobs(f3), 60L)
  }
})

test_that("integer weights give the fit of the replicated rows", {
  d <- weights_data()
  replicated <- d[rep(seq_len(nrow(d)), d$wt), ]
  for (fam in c("gkw", "bkw", regular_families)) {
    fw <- quiet_fit(y ~ x1 | x2, data = d, family = fam, weights = wt)
    fr <- quiet_fit(y ~ x1 | x2, data = replicated, family = fam)
    expect_true(fw$convergence)
    expect_equal(fw$loglik, fr$loglik, tolerance = 1e-9)
    expect_equal(AIC(fw), AIC(fr), tolerance = 1e-9)
    if (fam %in% regular_families) {
      expect_equal(coef(fw), coef(fr), tolerance = 1e-4)
      expect_equal(vcov(fw), vcov(fr), tolerance = 1e-3)
    }
    # Counts follow the rows with positive weight
    expect_identical(nobs(fw), 60L)
    expect_identical(fw$df.residual, 60L - fw$npar)
    expect_equal(BIC(fw), -2 * fw$loglik + log(60) * fw$npar)
    expect_identical(attr(logLik(fw), "nobs"), 60L)
  }

  # Weighted summaries of the residuals are those of the replicated rows
  fw <- quiet_fit(y ~ x1 | x2, data = d, family = "kw", weights = wt)
  fr <- quiet_fit(y ~ x1 | x2, data = replicated, family = "kw")
  expect_equal(fw$rmse, fr$rmse, tolerance = 1e-6)
  expect_equal(fw$efron_r2, fr$efron_r2, tolerance = 1e-6)
  expect_equal(fw$mean_absolute_error, fr$mean_absolute_error,
    tolerance = 1e-6
  )
  expect_equal(fw$fitted_parameters, fr$fitted_parameters, tolerance = 1e-6)
})

test_that("rows with zero weight are left out of the fit but kept", {
  d <- weights_data()
  d$wt[1:8] <- 0
  for (fam in c("kw", "beta", "gkw")) {
    fz <- quiet_fit(y ~ x1 | x2, data = d, family = fam, weights = wt)
    fs <- quiet_fit(y ~ x1 | x2, data = d[-(1:8), ], family = fam, weights = wt)
    expect_equal(coef(fz), coef(fs), tolerance = 1e-10)
    expect_equal(fz$loglik, fs$loglik, tolerance = 1e-10)
    expect_equal(vcov(fz), vcov(fs), tolerance = 1e-8)
    expect_identical(nobs(fz), 52L)
    expect_identical(fz$df.residual, 52L - fz$npar)
    expect_length(fitted(fz), 60L)
    expect_length(predict(fz), 60L)
    for (type in c("response", "quantile", "cox-snell", "pearson")) {
      expect_length(residuals(fz, type = type), 60L)
    }
    # Rows with zero weight get their out-of-sample values
    expect_equal(fitted(fz)[1:8], predict(fs, newdata = d[1:8, ]),
      tolerance = 1e-8
    )
    expect_equal(predict(fz, newdata = d[1:8, ]), fitted(fz)[1:8])
    expect_identical(weights(fz), as.double(d$wt))
  }
})

test_that("estimates do not depend on the scale of the weights", {
  d <- weights_data()
  set.seed(5)
  w <- stats::runif(60, 0.2, 3)
  for (fam in c("kw", "ekw")) {
    f1 <- quiet_fit(y ~ x1 | x2, data = d, family = fam, weights = w)
    for (scale in c(1e-8, 7, 1e8)) {
      f2 <- quiet_fit(y ~ x1 | x2, data = d, family = fam, weights = scale * w)
      expect_equal(coef(f2), coef(f1), tolerance = 1e-8)
      expect_equal(f2$loglik, scale * f1$loglik, tolerance = 1e-12)
      expect_equal(vcov(f2), vcov(f1) / scale, tolerance = 1e-8)
      expect_identical(nobs(f2), nobs(f1))
    }
  }
  # A power of 2 changes no normalized weight: identical estimates for gkw
  f1 <- quiet_fit(y ~ x1 | x2, data = d, family = "gkw", weights = w)
  for (scale in 2^c(-30, 30)) {
    f2 <- quiet_fit(y ~ x1 | x2, data = d, family = "gkw", weights = scale * w)
    expect_identical(coef(f2), coef(f1))
    expect_equal(f2$loglik, scale * f1$loglik, tolerance = 1e-14)
  }
})

test_that("every internal fit of a weighted gkw model uses the weights", {
  d <- weights_data()
  d$wt[1:5] <- 0
  n_positive <- 55L
  seen <- list()
  real_object <- .gkw_tmb_object
  real_closed <- .gkw_closed_form
  real_orthonormal <- .gkw_orthonormal
  local_mocked_bindings(
    .gkw_tmb_object = function(family, X, y, link, link_scale, silent = TRUE,
                               weights = NULL) {
      seen[[length(seen) + 1L]] <<- list(n = length(y), w = weights)
      real_object(family, X, y, link, link_scale, silent, weights)
    },
    .gkw_closed_form = function(family, X, y, link, link_scale,
                                weights = NULL) {
      seen[[length(seen) + 1L]] <<- list(n = length(y), w = weights)
      real_closed(family, X, y, link, link_scale, weights)
    },
    .gkw_orthonormal = function(X, weights = NULL) {
      seen[[length(seen) + 1L]] <<- list(n = nrow(X[[1L]]), w = weights)
      real_orthonormal(X, weights)
    }
  )
  fit <- quiet_fit(y ~ x1 | x2,
    data = d, family = "gkw", weights = wt,
    link = list(alpha = "logit"), link_scale = list(alpha = 8)
  )
  expect_gt(length(seen), 10L)
  for (call in seen) {
    expect_identical(call$n, n_positive)
    expect_length(call$w, n_positive)
    expect_equal(mean(call$w), 1)
  }
})

# Validation ------------------------------------------------------------------

test_that("invalid weights are errors", {
  d <- weights_data(n = 20)
  fit_w <- function(w, ...) gkwreg(y ~ x1, data = d, family = "kw", weights = w, ...)
  expect_error(fit_w(-d$wt), "finite and non-negative")
  expect_error(fit_w(replace(d$wt, 2, Inf)), "finite and non-negative")
  expect_error(fit_w(replace(d$wt, 2, NaN), na.action = stats::na.pass),
    "finite and non-negative"
  )
  expect_error(fit_w(as.character(d$wt)), "numeric vector")
  expect_error(fit_w(factor(d$wt)), "numeric vector")
  expect_error(fit_w(d$wt > 1), "numeric vector")
  expect_error(fit_w(matrix(d$wt)), "numeric vector")
  expect_error(fit_w(rep(0, 20)), "At least one weight must be positive")
  expect_error(fit_w(d$wt[-1]), "variable lengths differ")
  expect_error(fit_w(rep(1e308, 20)), "too large")
  expect_error(fit_w(replace(d$wt, 3, NA), na.action = stats::na.fail),
    "missing values"
  )
  # A factor level seen only in rows with zero weight has no information
  d$f <- factor(rep(c("a", "b"), c(17, 3)))
  expect_error(
    gkwreg(y ~ f, data = d, family = "kw", weights = c(rep(1, 17), 0, 0, 0)),
    "rank deficient on the observations with positive weight"
  )
})

test_that("missing and non-integer weights are handled as in glm()", {
  d <- weights_data(n = 30)
  d$wt[4] <- NA
  fit <- quiet_fit(y ~ x1, data = d, family = "kw", weights = wt,
    na.action = stats::na.omit
  )
  ref <- quiet_fit(y ~ x1, data = d[-4, ], family = "kw", weights = wt)
  expect_identical(nobs(fit), 29L)
  expect_equal(coef(fit), coef(ref))
  expect_no_warning(
    gkwreg(y ~ x1, data = d[-4, ], family = "kw", weights = wt + 0.5)
  )
})

test_that("weights are evaluated in data and follow subset", {
  d <- weights_data(n = 40)
  fit <- quiet_fit(y ~ x1, data = d, family = "kw", weights = wt,
    subset = x1 > -0.5
  )
  keep <- d$x1 > -0.5
  ref <- quiet_fit(y ~ x1, data = d[keep, ], family = "kw",
    weights = d$wt[keep]
  )
  expect_equal(coef(fit), coef(ref))
  expect_identical(weights(fit), as.double(d$wt[keep]))
  expect_identical(nobs(fit), sum(keep))
})

# Methods ---------------------------------------------------------------------

test_that("methods report and keep the weights", {
  d <- weights_data(n = 40)
  d$wt[1:3] <- 0
  fit <- quiet_fit(y ~ x1 | x2, data = d, family = "kw", weights = wt)
  mf <- model.frame(fit)
  expect_true("(weights)" %in% names(mf))
  expect_identical(stats::model.weights(mf), d$wt)
  expect_identical(nrow(model.matrix(fit)), 40L)

  # update() keeps the weights; weights = NULL removes them
  beta_fit <- update(fit, family = "beta")
  expect_identical(weights(beta_fit), weights(fit))
  plain <- update(fit, weights = NULL)
  expect_null(weights(plain))
  expect_identical(nobs(plain), 40L)

  # Printed counts name the rows with zero weight
  expect_output(print(fit), "Number of observations: 37 \\(3 with zero weight\\)")
  expect_output(print(summary(fit)), "Number of observations: 37 \\(3 with zero weight\\)")
  expect_output(print(plain), "Number of observations: 40;")
  out <- capture.output(print(summary(plain)))
  expect_true(any(out == "Number of observations: 40 "))

  # The residual summary uses the rows in the fit
  r <- residuals(fit)[d$wt > 0]
  expect_equal(unname(summary(fit)$residuals[["Median"]]), stats::median(r))
})

test_that("anova() and lrtest() need the same weights", {
  d <- weights_data(n = 40)
  f1 <- quiet_fit(y ~ 1, data = d, family = "kw", weights = wt)
  f2 <- quiet_fit(y ~ x1, data = d, family = "kw", weights = wt)
  f0 <- quiet_fit(y ~ x1, data = d, family = "kw")
  expect_s3_class(anova(f1, f2), "anova.gkwreg")
  expect_equal(unname(lrtest(f1, f2)$statistic), 2 * (f2$loglik - f1$loglik))
  expect_error(anova(f1, f0), "same weights")
  expect_error(lrtest(f1, f0), "same weights")
  # No weights and weights of 1 are the same weights
  g1 <- quiet_fit(y ~ 1, data = d, family = "kw", weights = rep(1, 40))
  expect_s3_class(anova(g1, f0), "anova.gkwreg")
})

test_that("diagnostic plots leave out the rows with zero weight", {
  d <- weights_data(n = 40)
  d$wt[1:4] <- 0
  fit <- quiet_fit(y ~ x1, data = d, family = "kw", weights = wt)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(
    diag <- plot(fit, which = 1:4, nsim = 20, seed = 1, save_diagnostics = TRUE)
  )
  expect_identical(nrow(diag$data), 36L)
  expect_identical(diag$data$index, 5:40)
  expect_false(anyNA(diag$data$hn_quantile))
})

test_that("beta fits with weights match betareg", {
  skip_if_not_installed("betareg")
  d <- weights_data(n = 60)
  d$f <- factor(rep(c("a", "b", "c"), 20))
  d$wt[c(2, 9, 31)] <- 0
  for (w in list(d$wt, d$wt + 0.25 * (d$wt > 0))) {
    d$w <- w
    for (form in list(y ~ 1 | 1, y ~ f | f)) {
      fit <- quiet_fit(form, data = d, family = "beta", weights = w)
      ref <- betareg::betareg(form, data = d, weights = w)
      expect_equal(fit$loglik, as.numeric(logLik(ref)), tolerance = 1e-6)
      expect_equal(fitted(fit), unname(fitted(ref)), tolerance = 1e-6)
      expect_identical(nobs(fit), as.integer(nobs(ref)))
      expect_equal(fit$df.residual, ref$df.residual)
      expect_equal(BIC(fit), BIC(ref), tolerance = 1e-6)
    }
  }
})
