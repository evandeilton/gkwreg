# predict(), fitted() and residuals() against independent references: the
# parameters rebuilt from coef() and the data, the gkwdist functions of each
# family, and moments by adaptive quadrature of the density; see
# helper-oracle.R.


# Relative tolerance of means and variances against the integrals of the
# density (observed: 2e-11 at most).
moment_tol <- 1e-9

predict_types <- c(
  "response", "link", "parameter", "alpha", "beta", "gamma", "delta",
  "lambda", "variance", "density", "pdf", "probability", "cdf", "quantile"
)

for (fam in c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")) {
  test_that(paste0("post-estimation matches the oracle for family '", fam, "'"), {
    sim <- oracle_sim(fam)
    fitted_model <- suppressWarnings(gkwreg(y ~ x | x, data = sim, family = fam))
    n <- nrow(sim)

    # At the estimates: stored statistics follow from the stored means, and
    # the stored means are the predictions for the data of the fit.
    stored <- fitted(fitted_model)
    expect_identical(stored, fitted_model$fitted.values)
    expect_identical(predict(fitted_model), stored)
    expect_equal(
      suppressWarnings(predict(fitted_model, newdata = sim)), stored,
      tolerance = 1e-10
    )
    expect_equal(fitted_model$residuals, sim$y - stored, tolerance = 1e-14)
    expect_equal(fitted_model$rmse, sqrt(mean((sim$y - stored)^2)), tolerance = 1e-12)
    expect_equal(
      fitted_model$mean_absolute_error, mean(abs(sim$y - stored)),
      tolerance = 1e-12
    )
    expect_equal(
      fitted_model$efron_r2,
      1 - sum((sim$y - stored)^2) / sum((sim$y - mean(sim$y))^2),
      tolerance = 1e-12
    )
    at_fit <- oracle_params(fitted_model)
    expect_lt(
      max(abs(as.matrix(predict(fitted_model, type = "parameter")) - at_fit) /
        pmax(abs(at_fit), 1)),
      1e-12
    )

    # Everything below is evaluated at a fixed coefficient vector, the same
    # on every platform.
    fit <- oracle_at(fitted_model, oracle_par(fitted_model), sim)
    params <- oracle_params(fit)
    design <- oracle_design(fit)

    # Parameters are the inverse links of coef(); rounding error only.
    pred_params <- predict(fit, type = "parameter")
    expect_named(pred_params, colnames(params))
    expect_lt(max(abs(as.matrix(pred_params) - params)), 1e-12)
    for (p in colnames(params)) {
      expect_identical(predict(fit, type = p), pred_params[[p]])
    }

    # Linear predictors are X %*% coef for each modeled parameter.
    eta <- predict(fit, type = "link")
    expect_named(eta, names(design$X))
    owner <- sub(":.*$", "", names(coef(fit)))
    for (p in names(design$X)) {
      expect_lt(
        max(abs(eta[[p]] - drop(design$X[[p]] %*% coef(fit)[owner == p]))), 1e-12
      )
    }

    # Mean and variance agree with the integrals of the density to a
    # relative error of 'moment_tol'.
    mu <- oracle_mean(fit)
    v <- oracle_var(fit)
    expect_lt(max(abs(fitted(fit) / mu - 1)), moment_tol)
    expect_lt(max(abs(predict(fit, type = "variance") / v - 1)), moment_tol)

    # Distinct parameter rows give distinct fitted means.
    expect_identical(length(unique(fitted(fit))), nrow(unique(params)))

    # Density, probability and quantile are those of the family in gkwdist;
    # a relative error of 1e-10 covers the two evaluation routes.
    at <- c(0.1, 0.5, 0.9)
    for (j in seq_along(at)) {
      for (type in c("density", "probability", "quantile")) {
        prefix <- substr(type, 1L, 1L)
        got <- predict(fit, type = type, at = at, elementwise = FALSE)
        ref <- oracle_dist(prefix, fam, at[j], params)
        expect_identical(dim(got), c(n, length(at)))
        expect_lt(max(abs(got[, j] / ref - 1)), 1e-10)
      }
    }
    expect_lt(
      max(abs(predict(fit, type = "probability", at = sim$y, elementwise = TRUE) /
        oracle_dist("p", fam, sim$y, params) - 1)),
      1e-10
    )

    # Predictions for the training data given as newdata equal the in-sample
    # predictions to 1e-10 for every type.
    for (type in predict_types) {
      in_sample <- predict(fit, type = type, at = at)
      new_data <- predict(fit, newdata = sim, type = type, at = at)
      expect_identical(dim(in_sample), dim(new_data))
      expect_lt(max(abs(as.matrix(in_sample) - as.matrix(new_data))), 1e-10)
    }

    # Residuals follow their definitions; the reference takes each tail
    # probability from the family function, so that neither 1 - F nor its
    # normal quantile loses digits.
    cdf <- oracle_dist("p", fam, sim$y, params)
    upper <- oracle_dist("p", fam, sim$y, params, lower.tail = FALSE)
    ref_quantile <- ifelse(cdf < 0.5, qnorm(cdf), qnorm(upper, lower.tail = FALSE))
    expect_lt(max(abs(residuals(fit) - (sim$y - mu))), 1e-10)
    expect_identical(residuals(fit), residuals(fit, type = "response"))
    expect_lt(max(abs(residuals(fit, type = "quantile") - ref_quantile)), 1e-10)
    expect_lt(max(abs(residuals(fit, type = "cox-snell") + log(upper))), 1e-10)
    expect_lt(
      max(abs(residuals(fit, type = "pearson") - (sim$y - mu) / sqrt(v))), 1e-9
    )

    # Responses next to 0 and 1 keep finite quantile residuals equal to the
    # normal quantile of the log-scale tail probability of the family.
    extreme <- fit
    extreme$model <- NULL
    extreme$y <- c(1e-8, 1 - 1e-8)
    extreme$x <- lapply(design$X, function(m) m[1:2, , drop = FALSE])
    res_q <- residuals(extreme, type = "quantile")
    ref_q <- c(
      qnorm(oracle_dist("p", fam, 1e-8, params[1, , drop = FALSE], log.p = TRUE),
        log.p = TRUE
      ),
      qnorm(
        oracle_dist("p", fam, 1 - 1e-8, params[2, , drop = FALSE],
          lower.tail = FALSE, log.p = TRUE
        ),
        lower.tail = FALSE, log.p = TRUE
      )
    )
    expect_true(all(is.finite(res_q)))
    expect_lt(res_q[1], -4)
    expect_gt(res_q[2], 4)
    expect_lt(max(abs(res_q / ref_q - 1)), 1e-10)
    res_cs <- residuals(extreme, type = "cox-snell")
    expect_true(all(is.finite(res_cs) & res_cs > 0))
    expect_lt(
      abs(res_cs[2] / -oracle_dist("p", fam, 1 - 1e-8, params[2, , drop = FALSE],
        lower.tail = FALSE, log.p = TRUE
      ) - 1),
      1e-10
    )
  })
}

test_that("inverse links follow their definitions and stay in range", {
  # Linear predictors on both sides of zero, far out and near zero
  eta <- c(-30, -5, -1, -1e-7, 0, 1e-7, 1, 5, 30)
  scale <- 7.5
  reference <- list(
    log = exp(eta),
    logit = scale / (1 + exp(-eta)),
    probit = scale * stats::pnorm(eta),
    cauchy = scale * ifelse(eta < 0, atan(-1 / eta), pi / 2 + atan(eta)) / pi,
    # 1 - exp(-u) with u = exp(eta), by its series where u is small
    cloglog = scale * ifelse(
      eta < -5,
      exp(eta) * (1 - exp(eta) / 2 + exp(eta)^2 / 6 - exp(eta)^3 / 24),
      1 - exp(-exp(eta))
    )
  )

  for (link in names(reference)) {
    value <- .inv_link(eta, link, scale)
    expect_lt(max(abs(value / reference[[link]] - 1)), 1e-13)
    # Positive at every linear predictor; at most the upper bound
    expect_true(all(value > 0))
    if (link != "log") expect_true(all(value <= scale))
    # The link inverts the inverse link
    moderate <- abs(eta) <= 1
    back <- .link_fun(value[moderate], link, scale)
    expect_lt(max(abs(back - eta[moderate])), 1e-10)
  }

  expect_error(.inv_link(0, "sqrt"), "Unsupported link")
})

test_that("parameters follow non-default links and link scales", {
  sim <- oracle_sim("kw")
  fit <- suppressWarnings(gkwreg(y ~ x | x,
    data = sim, family = "kw",
    link = list(alpha = "probit", beta = "logit"),
    link_scale = list(alpha = 6, beta = 25)
  ))
  expect_identical(fit$link, list(alpha = "probit", beta = "logit"))
  expect_identical(fit$link_scale, list(alpha = 6, beta = 25))

  params <- oracle_params(fit)
  expect_lt(max(abs(as.matrix(predict(fit, type = "parameter")) - params)), 1e-12)
  expect_lt(
    max(abs(as.matrix(predict(fit, newdata = sim, type = "parameter")) - params)),
    1e-12
  )
  expect_lt(max(abs(fitted(fit) / oracle_mean(fit) - 1)), moment_tol)

  fit_cll <- suppressWarnings(gkwreg(y ~ x | x,
    data = sim, family = "beta", link = "cloglog", link_scale = 12
  ))
  params_cll <- oracle_params(fit_cll)
  expect_lt(
    max(abs(as.matrix(predict(fit_cll, type = "parameter")) - params_cll)), 1e-12
  )
  expect_lt(max(abs(fitted(fit_cll) / oracle_mean(fit_cll) - 1)), moment_tol)
})

# One kw fit with a factor, used by the tests on new data.
newdata_fit <- local({
  set.seed(4101)
  n <- 300
  dat <- data.frame(
    x = runif(n, -1, 1),
    g = factor(sample(c("a", "b", "c"), n, replace = TRUE))
  )
  dat$y <- gkwdist::rkw(n,
    alpha = exp(0.5 + 0.4 * dat$x + 0.3 * (dat$g == "b")),
    beta = exp(1 - 0.5 * (dat$g == "c"))
  )
  list(data = dat, fit = gkwreg(y ~ x + g | g, data = dat, family = "kw"))
})

test_that("missing values in newdata follow na.action", {
  fit <- newdata_fit$fit
  new <- newdata_fit$data[1:6, c("x", "g")]
  full <- predict(fit, newdata = new)
  new$x[2] <- NA
  new$g[5] <- NA

  # na.pass: NA at the incomplete rows, the other rows unchanged
  pass <- predict(fit, newdata = new)
  expect_length(pass, 6L)
  expect_identical(is.na(pass), c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_identical(pass[-c(2, 5)], full[-c(2, 5)])
  expect_identical(
    is.na(predict(fit, newdata = new, type = "parameter")$alpha),
    is.na(pass)
  )
  # beta depends on g only
  expect_identical(
    is.na(predict(fit, newdata = new, type = "beta")),
    c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE)
  )
  for (type in c("variance", "density", "probability", "quantile")) {
    out <- predict(fit, newdata = new, type = type, at = c(0.2, 0.6), elementwise = FALSE)
    expect_identical(is.na(as.matrix(out)[, 1]), is.na(pass))
  }

  # na.omit: incomplete rows dropped
  omitted <- predict(fit, newdata = new, na.action = na.omit)
  expect_identical(omitted, full[-c(2, 5)])
  expect_identical(
    nrow(predict(fit, newdata = new, type = "link", na.action = na.omit)), 4L
  )

  # na.exclude: computed as na.omit and padded with NA
  excluded <- predict(fit, newdata = new, na.action = na.exclude)
  expect_identical(unname(excluded), pass)
})

test_that("factor levels in newdata are matched to the levels of the fit", {
  fit <- newdata_fit$fit
  dat <- newdata_fit$data
  rows <- which(dat$g == "b")[1:5]
  full <- predict(fit, newdata = dat[rows, ], type = "parameter")

  # A factor with a subset of the levels, and a character vector
  one_level <- data.frame(x = dat$x[rows], g = factor("b"))
  expect_identical(predict(fit, newdata = one_level, type = "parameter"), full)
  as_text <- data.frame(x = dat$x[rows], g = "b", stringsAsFactors = FALSE)
  expect_identical(predict(fit, newdata = as_text, type = "parameter"), full)
  expect_identical(predict(fit, newdata = one_level), fitted(fit)[rows])

  # A level absent from the fit is an error
  unseen <- data.frame(x = 0, g = factor("z"))
  expect_error(predict(fit, newdata = unseen), "new level")

  # A missing variable is an error
  expect_error(predict(fit, newdata = data.frame(x = 0)), "'g' not found")
})

test_that("poly() terms and '.' formulas predict on new data", {
  set.seed(5207)
  n <- 250
  dat <- data.frame(x = runif(n, -1, 1), z = rnorm(n))
  dat$y <- gkwdist::rkw(n, alpha = exp(0.6 + 0.4 * dat$x - 0.3 * dat$x^2), beta = exp(0.8 + 0.2 * dat$z))
  new <- data.frame(x = c(-0.9, 0, 0.35), z = c(0.5, -1, 2))

  # poly(): the basis of the fit evaluated at the new points
  fit_poly <- gkwreg(y ~ poly(x, 2) | z, data = dat, family = "kw")
  basis <- cbind(1, predict(poly(dat$x, 2), new$x))
  cf <- coef(fit_poly)
  eta <- predict(fit_poly, newdata = new, type = "link")
  expect_lt(max(abs(eta$alpha - drop(basis %*% cf[1:3]))), 1e-12)
  expect_lt(max(abs(eta$beta - drop(cbind(1, new$z) %*% cf[4:5]))), 1e-12)
  expect_lt(
    max(abs(predict(fit_poly, newdata = new, type = "alpha") - exp(drop(basis %*% cf[1:3])))),
    1e-12
  )
  # The mean is beta * B(1 + 1 / alpha, beta) at the new parameters
  a <- exp(drop(basis %*% cf[1:3]))
  b <- exp(drop(cbind(1, new$z) %*% cf[4:5]))
  expect_lt(max(abs(predict(fit_poly, newdata = new) / (b * beta(1 + 1 / a, b)) - 1)), 1e-12)
  expect_lt(
    max(abs(predict(fit_poly, newdata = dat[4:9, ]) - fitted(fit_poly)[4:9])), 1e-10
  )

  # '.': every other variable of the data, without the response in newdata
  fit_dot <- gkwreg(y ~ . | x, data = dat, family = "kw")
  cf <- coef(fit_dot)
  expect_identical(names(cf)[1:3], c("alpha:(Intercept)", "alpha:x", "alpha:z"))
  eta <- predict(fit_dot, newdata = new, type = "link")
  expect_lt(max(abs(eta$alpha - drop(cbind(1, new$x, new$z) %*% cf[1:3]))), 1e-12)
  expect_lt(max(abs(eta$beta - drop(cbind(1, new$x) %*% cf[4:5]))), 1e-12)
})

test_that("removed residual types and arguments are errors", {
  fit <- newdata_fit$fit

  for (type in c("deviance", "modified.deviance", "score", "partial")) {
    expect_error(residuals(fit, type = type), "should be one of")
  }
  expect_error(residuals(fit, family = "beta"), "unused argument: family")
  expect_error(
    residuals(fit, covariate_idx = 1, parameter = "alpha"),
    "unused arguments: covariate_idx, parameter"
  )
  expect_error(fitted(fit, family = "beta"), "unused argument: family")
  expect_error(predict(fit, family = "beta"), "unused argument: family")
  expect_error(predict(fit, type = "mean"), "should be one of")
})

test_that("in-sample methods use the stored quantities of the fit", {
  dat <- newdata_fit$data
  fit <- newdata_fit$fit
  fit_x <- gkwreg(y ~ x + g | g, data = dat, family = "kw", model = FALSE, x = TRUE)
  fit_y <- gkwreg(y ~ x + g | g, data = dat, family = "kw", model = FALSE)
  fit_none <- gkwreg(y ~ x + g | g,
    data = dat, family = "kw", model = FALSE, y = FALSE
  )

  # The in-sample mean is the stored one
  marked <- fit
  marked$fitted.values <- rev(fit$fitted.values)
  expect_identical(predict(marked), rev(fitted(fit)))

  # Stored parameters equal those rebuilt from the model frame
  rebuilt <- fit
  rebuilt$parameter_vectors <- NULL
  for (type in c("parameter", "variance", "quantile")) {
    expect_equal(predict(fit, type = type), predict(rebuilt, type = type),
      tolerance = 1e-14
    )
  }

  # Without model frame and design matrices the stored parameters suffice
  for (other in list(fit_x, fit_y, fit_none)) {
    expect_identical(fitted(other), fitted(fit))
    expect_identical(predict(other), fitted(fit))
    for (type in c("parameter", "variance", "density", "quantile")) {
      expect_identical(predict(other, type = type), predict(fit, type = type))
    }
    expect_identical(predict(other, newdata = dat[1:5, ]), fitted(fit)[1:5])
  }
  for (type in c("response", "quantile", "cox-snell", "pearson")) {
    expect_identical(residuals(fit_x, type = type), residuals(fit, type = type))
    expect_identical(residuals(fit_y, type = type), residuals(fit, type = type))
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(suppressWarnings(plot(fit_y, which = c(1, 3, 4), ask = FALSE)))

  # Linear predictors need the design; residuals need the response
  expect_identical(predict(fit_x, type = "link"), predict(fit, type = "link"))
  expect_error(predict(fit_y, type = "link"), "model = TRUE")
  expect_error(plot(fit_y, which = 2), "model = TRUE")
  expect_error(residuals(fit_none), "y = TRUE")
  no_newdata <- tryCatch(residuals(fit_none), error = conditionMessage)
  expect_false(grepl("newdata", no_newdata))
})

test_that("in-sample results have one value per observation used in the fit", {
  dat <- newdata_fit$data
  dat$x[c(3, 40)] <- NA
  dat$y[7] <- NA
  for (action in list(na.omit, na.exclude)) {
    lengths_by_fit <- lapply(c(FALSE, TRUE), function(keep_x) {
      fit <- gkwreg(y ~ x + g | g,
        data = dat, family = "kw", na.action = action, x = keep_x
      )
      c(
        fitted = length(fitted(fit)),
        response = length(predict(fit)),
        variance = length(predict(fit, type = "variance")),
        link = nrow(predict(fit, type = "link")),
        parameter = nrow(predict(fit, type = "parameter")),
        residuals = length(residuals(fit)),
        quantile = length(residuals(fit, type = "quantile")),
        pearson = length(residuals(fit, type = "pearson"))
      )
    })
    expect_identical(lengths_by_fit[[1]], lengths_by_fit[[2]])
    expect_identical(unique(unname(lengths_by_fit[[1]])), nrow(dat) - 3L)
  }
})

test_that("'at' is matched to the rows of newdata as supplied", {
  fit <- newdata_fit$fit
  new <- newdata_fit$data[1:6, c("x", "g")]
  at <- c(0.1, 0.25, 0.4, 0.55, 0.7, 0.85)
  full <- predict(fit, newdata = new, type = "quantile", at = at)
  expect_length(full, 6L)
  new$x[2] <- NA

  # One value of 'at' per supplied row: elementwise, also when rows are
  # dropped. The last digit of X %*% b can depend on the number of rows.
  expect_equal(
    predict(fit, newdata = new, type = "quantile", at = at, na.action = na.omit),
    full[-2],
    tolerance = 1e-12
  )
  expect_equal(
    unname(predict(fit, newdata = new, type = "quantile", at = at, na.action = na.exclude)),
    replace(full, 2, NA),
    tolerance = 1e-12
  )
  expect_identical(
    predict(fit, newdata = new, type = "quantile", at = at),
    replace(full, 2, NA)
  )
  # Any other length: every value for every row
  expect_identical(
    dim(predict(fit, newdata = new, type = "quantile", at = at[1:5], na.action = na.omit)),
    c(5L, 5L)
  )
  expect_error(
    predict(fit,
      newdata = new, type = "quantile", at = at[1:5], elementwise = TRUE,
      na.action = na.omit
    ),
    "one value per row \\(6\\)"
  )
})

test_that("plot() rejects the argument 'family'", {
  expect_error(plot(newdata_fit$fit, family = "beta"), "unused argument: family")
})

test_that("moments hold for extreme parameter values", {
  # Parameter rows with mass next to 0, next to 1 and in a narrow interior
  # band. Reference: E g(Y) as the integral of g(Q(u)) over the probability
  # scale, each half split at log-spaced probabilities of its tail.
  rows <- rbind(
    c(0.05, 2, 1, 0, 3), c(0.3, 40, 1, 0, 0.4), c(30, 0.3, 1, 0, 8),
    c(40, 45, 1, 0, 25), c(0.2, 0.2, 2, 5, 0.5), c(3, 2, 0.05, 50, 1),
    c(8, 30, 20, 3, 12), c(0.4, 6, 1, 20, 0.3), c(1.5, 2.5, 1.2, 0.7, 2)
  )
  colnames(rows) <- c("alpha", "beta", "gamma", "delta", "lambda")
  reference <- function(p, g) {
    cuts <- c(0, 1e-12, 1e-8, 1e-4, 1e-2, 0.1, 0.5)
    half <- function(lower.tail) {
      sum(vapply(seq_len(length(cuts) - 1L), function(j) {
        stats::integrate(
          function(u) {
            g(gkwdist::qgkw(u, p[1], p[2], p[3], p[4], p[5], lower.tail = lower.tail))
          },
          cuts[j], cuts[j + 1L],
          rel.tol = 1e-11, abs.tol = 0, subdivisions = 300L
        )$value
      }, numeric(1)))
    }
    half(TRUE) + half(FALSE)
  }
  got <- .gkw_moments(rows, "gkw")
  for (i in seq_len(nrow(rows))) {
    mu <- reference(rows[i, ], function(y) y)
    v <- reference(rows[i, ], function(y) (y - mu)^2)
    # Relative error of 1e-8 (observed: 4e-10 at most)
    expect_lt(abs(got$mean[i] / mu - 1), 1e-8)
    expect_lt(abs(got$variance[i] / v - 1), 1e-8)
  }

  # Closed forms of kw and mc agree with the general routine
  kw_rows <- cbind(alpha = c(0.05, 2, 50), beta = c(50, 3, 0.05), gamma = 1, delta = 0, lambda = 1)
  mc_rows <- cbind(alpha = 1, beta = 1, gamma = c(0.05, 2, 50), delta = c(50, 3, 0.05), lambda = c(0.5, 2, 9))
  for (case in list(list(kw_rows, "kw"), list(mc_rows, "mc"))) {
    closed <- .gkw_moments(case[[1]], case[[2]])
    general <- .gkw_moments(case[[1]], "gkw")
    expect_lt(max(abs(closed$mean / general$mean - 1)), 1e-8)
    expect_lt(max(abs(closed$variance / general$variance - 1)), 1e-7)
  }

  # Mass next to 1, where E(Y^2) - E(Y)^2 cancels: Y ~ Beta(a, 1) has
  # Var(Y) = a / ((a + 1)^2 (a + 2)). Relative error of 1e-7 (observed: 2e-9).
  a <- 10^(4:8)
  exact <- a / ((a + 1)^2 * (a + 2))
  near_one <- .gkw_moments(cbind(alpha = a, beta = 1, gamma = 1, delta = 0, lambda = 1), "kw")
  expect_lt(max(abs(near_one$mean / (a / (a + 1)) - 1)), 1e-14)
  expect_lt(max(abs(near_one$variance / exact - 1)), 1e-7)
  mc_one <- .gkw_moments(cbind(alpha = 1, beta = 1, gamma = a, delta = 0, lambda = 1), "mc")
  expect_lt(max(abs(mc_one$variance / exact - 1)), 1e-7)
  beta_one <- .gkw_moments(cbind(alpha = 1, beta = 1, gamma = a, delta = 0, lambda = 1), "beta")
  expect_lt(max(abs(beta_one$variance / exact - 1)), 1e-14)
  # ekw with beta = 1 has F(y) = y^(alpha lambda): a = 2e9, mean within 1e-9
  # of 1
  ekw_one <- .gkw_moments(cbind(alpha = 2, beta = 1, gamma = 1, delta = 0, lambda = 1e9), "ekw")
  expect_lt(1 - ekw_one$mean, 1e-9)
  expect_lt(abs(ekw_one$variance / (2e9 / ((2e9 + 1)^2 * (2e9 + 2))) - 1), 1e-7)

  # Non-finite parameter rows give NA
  bad <- rbind(rows[9, ], c(NA, 1, 1, 0, 1))
  expect_identical(is.na(.gkw_moments(bad, "gkw")$mean), c(FALSE, TRUE))
})

# Reference: 30-digit integration over the logit of the beta variable
test_that("moments agree with high-precision values", {
  log_rows <- rbind(
    c(6.47, -3.659, -5.446, -Inf, -7.087),
    c(6.179, -7.932, -1.713, 1.476, -3.339),
    c(11.13, -7.555, 0.1265, -6.992, -9.159),
    c(6.723, -5.012, -5.876, 0.4954, -5.335),
    c(-5.375, 4.036, 5.454, 0.427, -0.673),
    c(-1.224073, 0.377588, 0.995, -0.51321, -1.328979)
  )
  mean_ref <- c(
    0.0023351624446567907, 0.68692613529679499, 0.89069338938053282,
    0.008257420788006863, 1.3898099880833719e-99, 0.035742978722879781
  )
  variance_ref <- c(
    0.0011700683507398197, 0.03180581511857488, 0.0096035131063950636,
    0.0031721133184642711, 7.5654469958922186e-135, 0.0086268977917815093
  )
  got <- .gkw_moments(exp(log_rows), "gkw")
  expect_lt(max(abs(got$mean / mean_ref - 1)), 1e-9)
  expect_lt(max(abs(got$variance / variance_ref - 1)), 1e-9)

  # The routine takes log-parameters, also where beta overflows. At
  # alpha = gamma = lambda = 1 and delta = 0, E(Y) = 1 / (beta + 1)
  tiny <- .Call(C_gkw_moments, rbind(c(0, 600, 0, -Inf, 0), c(log(800), 800, 0, -Inf, 0)))
  expect_lt(abs(tiny[1, 1] / exp(-600) - 1), 1e-10)
  # beta B(1 + 1/alpha, beta) tends to gamma(1 + 1/alpha) beta^(-1/alpha)
  expect_lt(abs(tiny[2, 1] / (gamma(1 + 1 / 800) * exp(-1)) - 1), 1e-10)
})

test_that("moments hold for beta shapes of very different sizes", {
  shapes <- expand.grid(gamma = 10^seq(-12, 12, by = 3), delta = c(0, 10^seq(-6, 12, by = 3)))
  a <- shapes$gamma
  b <- shapes$delta + 1
  got <- .gkw_moments(cbind(1, 1, a, shapes$delta, 1), "gkw")
  expect_lt(max(abs(got$mean / (a / (a + b)) - 1)), 1e-9)
  expect_lt(max(abs(got$variance / (a * b / ((a + b)^2 * (a + b + 1))) - 1)), 1e-9)
})

# Reference: 113-bit adaptive integration
test_that("moments hold when the mass is far from the mode of a wide density", {
  log_rows <- rbind(
    c(-39.670721690746056, -38.848896554244085, -30.47101425795934, -1.7356837261497065, -6.0417173164331075)
  )
  got <- .gkw_moments(exp(log_rows), "gkw")
  expect_lt(abs(got$mean / 2.66967039610190e-15 - 1), 1e-9)
})

test_that("the variance holds for a tiny alpha", {
  # References: 113-bit adaptive integration
  log_rows <- rbind(
    c(-650.5226230882944, -3.5464187105789473, 15.412975066442321, 4.347494461469351, 11.96402471725684),
    c(-349.5840355896678, -4.095344150364679, -12.557365258924179, -7.540997682195998, -369.26983738135823)
  )
  got <- .Call(C_gkw_moments, log_rows)
  expect_lt(max(abs(got[, 2] / c(9.1809e-119, 3.5607e-169) - 1)), 1e-4)
})

test_that("a variance dominated by rounding is NA", {
  # Y ~ Beta(a, b): the variance is accurate for shapes of about 5e8 and NA
  # for shapes above 1e16
  log_shapes <- rbind(c(39.066327100369136, 40.69253147868383), c(20, 20), c(45, 45))
  a <- exp(log_shapes[, 1])
  b <- exp(log_shapes[, 2]) + 1
  got <- suppressWarnings(.gkw_moments(cbind(1, 1, a, b - 1, 1), "gkw"))
  expect_lt(max(abs(got$mean[1:2] / (a / (a + b))[1:2] - 1)), 1e-12)
  expect_identical(is.na(got$variance), c(TRUE, FALSE, TRUE))
  expect_lt(abs(got$variance[2] / (a * b / ((a + b)^2 * (a + b + 1)))[2] - 1), 1e-8)
})

# Reference: trapezoidal rule for int_0^1 S(y) dy
test_that("moments of rows with extreme parameters are computed", {
  rows <- cbind(
    alpha = c(7831.6039684428933, 13227.5515317809095),
    beta = 5.3725849616169057e+29, gamma = 752959604.14919746,
    delta = 0.22786677696201452, lambda = 2.5243687955966137e-13
  )
  got <- suppressWarnings(.gkw_moments(rows, "gkw"))
  y <- seq(0, 1, length.out = 200001)
  for (i in 1:2) {
    surv <- suppressWarnings(gkwdist::pgkw(y, rows[i, 1], rows[i, 2],
      rows[i, 3], rows[i, 4], rows[i, 5],
      lower.tail = FALSE
    ))
    ref <- (sum(surv) - (surv[1] + surv[length(surv)]) / 2) * (y[2] - y[1])
    expect_lt(abs(got$mean[i] - ref), 1e-8)
    # The variance is a positive value or NA
    expect_true(is.na(got$variance[i]) || got$variance[i] > 0)
  }
})

test_that("rows outside the parameter space give missing moments and values", {
  params <- rbind(c(2, 3, 1, 1, 1), c(2, 0, 1, 1, 1), c(2, Inf, 1, 1, 1), c(2, 3, 1, -1, 1))
  expect_warning(
    expect_warning(m <- .gkw_moments(params, "gkw"), "mean .* 3 observation"),
    "variance .* 3 observation"
  )
  # Missing parameters are not reported
  expect_silent(.gkw_moments(rbind(c(2, NA, 1, 1, 1)), "gkw"))
  expect_identical(is.na(m$mean), c(FALSE, TRUE, TRUE, TRUE))
  expect_identical(is.na(m$variance), c(FALSE, TRUE, TRUE, TRUE))
  d <- .gkw_dist(gkwdist::pgkw, rep(0.5, 4), params)
  expect_identical(is.na(d), c(FALSE, TRUE, TRUE, TRUE))
})


# Fits with parameters outside the parameter space -------------------------

# A kw fit whose stored state is recomputed at other coefficients: with
# "all", log(beta) = Inf for every row, which is outside the parameter
# space; with "some", beta = exp(800) for the rows with g = 1, which
# overflows a double but is computed from log(beta)
outside_fit <- function(rows = c("all", "some")) {
  rows <- match.arg(rows)
  set.seed(42)
  d <- data.frame(x = runif(60), g = rep(0:1, 30))
  d$y <- gkwdist::rkw(60, alpha = exp(0.4 + 0.5 * d$x), beta = 2)
  fit <- gkwreg(y ~ x | g, data = d, family = "kw")
  if (rows == "all") {
    fit$coefficients["beta:(Intercept)"] <- Inf
  } else {
    fit$coefficients["beta:g"] <- 800
  }
  pars <- .gkw_params(fit, eta = TRUE)
  params <- pars$params
  fit$parameter_vectors <- lapply(
    setNames(colnames(params), paste0(colnames(params), "Vec")),
    function(p) as.vector(params[, p])
  )
  fit$fitted.values <- .gkw_moments(params, "kw",
    warn = character(0), log_params = pars$log_params
  )$mean
  fit$residuals <- fit$y - fit$fitted.values
  list(
    fit = fit, data = d, bad = !.gkw_valid_rows(params),
    log_params = pars$log_params
  )
}

test_that("residual summaries are NA when a fitted mean is NA", {
  y <- c(0.2, 0.5, 0.7)
  full <- .gkw_fit_stats(y, c(0.25, 0.45, 0.7))
  expect_equal(full$rmse, sqrt(mean(c(0.05, 0.05, 0)^2)))
  expect_equal(full$mean_absolute_error, mean(c(0.05, 0.05, 0)))
  expect_equal(full$efron_r2, 1 - 0.005 / sum((y - mean(y))^2))

  for (fitted in list(c(0.25, NA, 0.7), rep(NA_real_, 3))) {
    stats <- .gkw_fit_stats(y, fitted)
    expect_identical(stats$rmse, NA_real_)
    expect_identical(stats$efron_r2, NA_real_)
    expect_identical(stats$mean_absolute_error, NA_real_)
  }
  expect_identical(.gkw_fit_stats(rep(0.5, 3), rep(0.4, 3))$efron_r2, NA_real_)
})

test_that("print and summary show NA statistics of a fit without fitted means", {
  fit <- outside_fit("all")$fit
  fit[c("rmse", "efron_r2", "mean_absolute_error")] <-
    .gkw_fit_stats(fit$y, fit$fitted.values)

  expect_output(print(fit), "R-squared: NA,  RMSE: NA")
  expect_true(all(is.na(summary(fit)$residuals)))
  expect_false(any(is.nan(summary(fit)$residuals)))
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("^RMSE: NA", out)))
  expect_true(any(grepl("^Mean Absolute Error: NA", out)))
  expect_false(any(grepl("R2", out)))
})

test_that("every residual type is numeric and NA outside the parameter space", {
  state <- outside_fit("all")
  for (type in c("response", "quantile", "cox-snell", "pearson")) {
    res <- suppressWarnings(residuals(state$fit, type = type))
    expect_type(res, "double")
    expect_identical(res, rep(NA_real_, 60))
  }
  params <- .gkw_params(state$fit)$params
  for (type in c("response", "quantile", "cox-snell", "pearson")) {
    res <- suppressWarnings(.gkw_residuals(state$fit$y, params, "kw", type))
    expect_type(res, "double")
  }

  # Rows where beta overflows are computed from log(beta). Their mean is
  # about 1e-193, so the responses are far in the upper tail and the
  # variance is below the smallest moment returned
  some <- outside_fit("some")
  expect_identical(sum(some$bad), 30L)
  for (type in c("response", "quantile", "cox-snell")) {
    expect_no_warning(res <- residuals(some$fit, type = type))
    expect_false(anyNA(res))
  }
  u <- .gkw_dist_log("p", some$fit$y[some$bad],
    some$log_params[some$bad, , drop = FALSE],
    lower.tail = FALSE, log.p = TRUE
  )
  expect_equal(
    unname(residuals(some$fit, type = "cox-snell")[some$bad]), -unname(u)
  )
  expect_warning(
    res <- residuals(some$fit, type = "pearson"), "variance .* 30 observation"
  )
  expect_identical(is.na(res), some$bad)
})

test_that("predict warns once for rows outside the parameter space", {
  all <- outside_fit("all")
  for (type in c("density", "probability", "quantile")) {
    expect_warning(
      p <- predict(all$fit, type = type, at = c(0.25, 0.5)),
      paste(type, "of the response could not be computed for 60 observation")
    )
    expect_identical(dim(p), c(60L, 2L))
    expect_true(all(is.na(p)))
  }
  expect_warning(
    m <- predict(all$fit, newdata = all$data), "mean .* 60 observation"
  )
  expect_true(all(is.na(m)))

  # Rows where beta overflows are computed from log(beta)
  some <- outside_fit("some")
  fit <- some$fit
  lp <- some$log_params
  for (type in c("density", "probability", "quantile")) {
    expect_no_warning(p <- predict(fit, type = type, at = c(0.25, 0.5)))
    expect_identical(dim(p), c(60L, 2L))
    expect_true(all(is.finite(p)))
    kind <- substr(type, 1, 1)
    expect_equal(
      p[some$bad, 2], .gkw_dist_log(kind, rep(0.5, 30), lp[some$bad, ])
    )
    expect_no_warning(p <- predict(fit, type = type, at = rep(0.5, 60)))
    expect_true(all(is.finite(p)))
  }
  expect_no_warning(m <- predict(fit, newdata = some$data))
  expect_true(all(is.finite(m)))
  expect_equal(m, predict(fit))

  # Parameters themselves are returned as computed
  expect_no_warning(b <- predict(fit, type = "beta"))
  expect_identical(is.infinite(b), some$bad)

  # Missing values in newdata give NA without a warning
  new <- data.frame(x = c(0.5, NA), g = c(0, 0))
  for (type in c("density", "probability", "quantile", "response")) {
    expect_no_warning(p <- predict(fit, newdata = new, type = type))
    expect_identical(is.na(as.vector(p)), c(FALSE, TRUE))
  }
})

test_that("plot stops when no residual is finite", {
  fit <- outside_fit("all")$fit
  pdf(NULL)
  on.exit(dev.off())
  for (type in c("quantile", "pearson", "cox-snell", "response")) {
    cond <- tryCatch(plot(fit, type = type), condition = identity)
    expect_s3_class(cond, "error")
    expect_identical(
      conditionMessage(cond),
      paste(
        "No finite residuals to plot: the fitted parameters are outside",
        "the parameter space"
      )
    )
  }
})

test_that("plot leaves out observations without a finite residual", {
  some <- outside_fit("some")
  # Rows whose beta overflows have finite response residuals and envelopes
  pdf(NULL)
  on.exit(dev.off())
  expect_no_warning(
    diag <- plot(some$fit, type = "response", seed = 1, save_diagnostics = TRUE)
  )
  expect_true(all(is.finite(as.matrix(diag$data[, c(
    "resid", "hn_quantile", "hn_lower", "hn_median", "hn_upper"
  )]))))

  # Rows outside the parameter space are left out: log(beta) = Inf for g = 1
  fit <- some$fit
  stored <- do.call(cbind, fit$parameter_vectors)
  stored[some$bad, "betaVec"] <- Inf
  fit$parameter_vectors <- lapply(
    setNames(colnames(stored), colnames(stored)), function(p) stored[, p]
  )
  fit$fitted.values[some$bad] <- NA_real_
  # Without the design, the stored parameters are used as they are
  fit$model <- NULL
  fit$x <- NULL
  for (type in c("quantile", "pearson", "cox-snell", "response")) {
    messages <- character()
    diag <- withCallingHandlers(
      plot(fit,
        which = c(1, 3, 4), type = type, seed = 1,
        save_diagnostics = TRUE
      ),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_identical(
      messages,
      "30 observation(s) without a finite residual are left out of the panels"
    )
    d <- diag$data
    expect_identical(is.na(d$resid), some$bad)
    expect_identical(is.na(d$hn_quantile), some$bad)
    expect_true(all(is.finite(as.matrix(
      d[!some$bad, c("hn_quantile", "hn_lower", "hn_median", "hn_upper")]
    ))))

    # The half-normal quantiles are those of the 30 finite residuals
    i <- rank(abs(d$resid[!some$bad]))
    expect_equal(
      d$hn_quantile[!some$bad],
      qnorm((i + 30 - 1 / 8) / (2 * 30 + 1 / 2))
    )
  }

  skip_if_not_installed("ggplot2")
  expect_warning(
    plots <- plot(fit, which = c(1, 3, 4), seed = 1, use_ggplot = TRUE),
    "left out of the panels"
  )
  expect_length(plots, 3L)
})
