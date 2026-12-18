# Model frame, design matrices and the extractors built on them.

# Each family compiles its TMB template at first use (about 30 s each).
skip_on_cran()

library(testthat)
library(gkwreg)
library(gkwdist)

# Kumaraswamy response with two numeric covariates and a factor
frame_test_data <- function(n = 150) {
  set.seed(2203)
  x1 <- rnorm(n)
  x2 <- runif(n, -1, 1)
  g <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  y <- rkw(n, alpha = exp(0.5 + 0.3 * x1), beta = exp(1 - 0.2 * x2))
  data.frame(y = y, x1 = x1, x2 = x2, g = g)
}

# Estimates, log-likelihood and covariance matrix of a fit
fit_summary <- function(fit) {
  list(coef = coef(fit), loglik = fit$loglik, vcov = vcov(fit), nobs = nobs(fit))
}

# =============================================================================
# Missing values, subset
# =============================================================================

test_that("NA in a covariate of any part drops the row for all parts", {
  data <- frame_test_data()

  for (v in c("x1", "x2")) {
    data_na <- data
    data_na[[v]][c(3, 40)] <- NA

    fit_na <- gkwreg(y ~ x1 | x2, data = data_na, family = "kw", x = TRUE)
    fit_complete <- gkwreg(y ~ x1 | x2, data = data[-c(3, 40), ], family = "kw")

    expect_identical(nobs(fit_na), nrow(data) - 2L, info = v)
    expect_true(all.equal(fit_summary(fit_na), fit_summary(fit_complete)), info = v)
    expect_true(fit_na$convergence, info = v)

    # Response and designs have one row per observation used
    expect_length(fit_na$y, nobs(fit_na))
    expect_identical(unname(vapply(fit_na$x, nrow, 1L)), rep(nobs(fit_na), 2))
    expect_length(fitted(fit_na), nobs(fit_na))
  }
})

test_that("na.fail stops and na.exclude drops the same rows as na.omit", {
  data <- frame_test_data()
  data$x2[5] <- NA

  expect_error(
    gkwreg(y ~ x1 | x2, data = data, family = "kw", na.action = na.fail),
    "missing values"
  )

  fit_omit <- gkwreg(y ~ x1 | x2, data = data, family = "kw", na.action = na.omit)
  fit_exclude <- gkwreg(y ~ x1 | x2,
    data = data, family = "kw", na.action = na.exclude
  )
  expect_true(all.equal(fit_summary(fit_exclude), fit_summary(fit_omit)))
  expect_length(fitted(fit_exclude), nrow(data) - 1L)
  expect_length(residuals(fit_exclude), nrow(data) - 1L)
})

test_that("missing values kept by na.pass are an error", {
  data <- frame_test_data()
  data_x <- data
  data_x$x2[5] <- NA
  data_y <- data
  data_y$y[5] <- NA

  expect_error(
    gkwreg(y ~ x1 | x2, data = data_x, family = "kw", na.action = na.pass),
    "design matrix for 'beta' has missing or infinite values"
  )
  expect_error(
    gkwreg(y ~ x1 | x2, data = data_y, family = "kw", na.action = na.pass),
    "response contains missing values"
  )
})

test_that("subset is evaluated in data", {
  data <- frame_test_data()

  fit_subset <- gkwreg(y ~ x1 | x2, data = data, family = "kw", subset = x1 > 0)
  fit_rows <- gkwreg(y ~ x1 | x2, data = data[data$x1 > 0, ], family = "kw")

  expect_identical(nobs(fit_subset), sum(data$x1 > 0))
  expect_true(all.equal(fit_summary(fit_subset), fit_summary(fit_rows)))

  # A variable of the calling environment works as well
  keep <- data$x1 > 0
  fit_keep <- gkwreg(y ~ x1 | x2, data = data, family = "kw", subset = keep)
  expect_true(all.equal(fit_summary(fit_keep), fit_summary(fit_rows)))

  expect_error(
    gkwreg(y ~ x1 | x2, data = data, family = "kw", subset = x1 > 100),
    "No observations left"
  )
})

test_that("variables are found in the formula environment without data", {
  data <- frame_test_data()
  y <- data$y
  x1 <- data$x1

  fit_env <- gkwreg(y ~ x1, family = "kw")
  fit_data <- gkwreg(y ~ x1, data = data, family = "kw")
  expect_equal(coef(fit_env), coef(fit_data))
})

# =============================================================================
# Formula forms
# =============================================================================

test_that("a formula part longer than 200 characters fits", {
  data <- frame_test_data()
  set.seed(11)
  short <- paste0("z", 1:6)
  long <- paste0("covariate_with_a_very_long_descriptive_name_", 1:6)
  for (v in short) data[[v]] <- rnorm(nrow(data))
  data_long <- data
  names(data_long)[match(short, names(data_long))] <- long

  part_long <- paste(long, collapse = " + ")
  expect_gt(nchar(part_long), 200)

  f_long <- stats::as.formula(paste("y ~", part_long, "|", part_long))
  f_short <- stats::as.formula(paste(
    "y ~", paste(short, collapse = " + "), "|", paste(short, collapse = " + ")
  ))

  fit_long <- gkwreg(f_long, data = data_long, family = "kw")
  fit_short <- gkwreg(f_short, data = data, family = "kw")

  expect_identical(
    names(coef(fit_long)),
    c(paste0("alpha:", c("(Intercept)", long)), paste0("beta:", c("(Intercept)", long)))
  )
  expect_equal(unname(coef(fit_long)), unname(coef(fit_short)))
  expect_equal(fit_long$loglik, fit_short$loglik)
  expect_equal(unname(vcov(fit_long)), unname(vcov(fit_short)))
})

test_that("a transformed response fits like the precomputed response", {
  data <- frame_test_data()
  fit_plain <- gkwreg(y ~ x1 | x2, data = data, family = "kw")

  fit_asis <- gkwreg(I(y) ~ x1 | x2, data = data, family = "kw")
  expect_true(all.equal(fit_summary(fit_asis), fit_summary(fit_plain)))

  data$num <- data$y * 7
  data$den <- 7
  fit_ratio <- gkwreg(I(num / den) ~ x1 | x2, data = data, family = "kw")
  expect_equal(coef(fit_ratio), coef(fit_plain))
  expect_equal(fit_ratio$loglik, fit_plain$loglik)
  expect_identical(names(model.frame(fit_ratio))[1], "I(num/den)")
})

test_that("a dot expands to all other variables in data", {
  data <- frame_test_data()[c("y", "x1", "x2")]

  fit_dot <- gkwreg(y ~ . | ., data = data, family = "kw")
  fit_explicit <- gkwreg(y ~ x1 + x2 | x1 + x2, data = data, family = "kw")

  expect_identical(names(coef(fit_dot)), names(coef(fit_explicit)))
  expect_true(all.equal(fit_summary(fit_dot), fit_summary(fit_explicit)))

  # A dot in one part only
  fit_mixed <- gkwreg(y ~ x1 | ., data = data, family = "kw")
  expect_identical(
    names(coef(fit_mixed)),
    c("alpha:(Intercept)", "alpha:x1", "beta:(Intercept)", "beta:x1", "beta:x2")
  )
})

test_that("factors and interactions build the usual design columns", {
  data <- frame_test_data()

  fit <- gkwreg(y ~ x1 * g | g, data = data, family = "kw")
  expect_identical(
    names(coef(fit)),
    c(
      "alpha:(Intercept)", "alpha:x1", "alpha:gb", "alpha:gc",
      "alpha:x1:gb", "alpha:x1:gc",
      "beta:(Intercept)", "beta:gb", "beta:gc"
    )
  )
  expect_identical(fit$levels, list(
    alpha = list(g = c("a", "b", "c")), beta = list(g = c("a", "b", "c"))
  ))
  expect_identical(fit$contrasts$alpha, list(g = "contr.treatment"))

  # Contrasts apply to every part that holds the factor
  fit_sum <- gkwreg(y ~ g | x2,
    data = data, family = "kw", contrasts = list(g = "contr.sum")
  )
  expect_identical(
    names(coef(fit_sum)),
    c("alpha:(Intercept)", "alpha:g1", "alpha:g2", "beta:(Intercept)", "beta:x2")
  )
  expect_identical(fit_sum$contrasts, list(alpha = list(g = "contr.sum"), beta = NULL))
  expect_equal(fit_sum$loglik, gkwreg(y ~ g | x2, data = data, family = "kw")$loglik)
})

test_that("parts map to the modeled parameters of the family in order", {
  data <- frame_test_data()

  # Omitted trailing parts are intercept-only
  fit_one <- gkwreg(y ~ x1, data = data, family = "kw")
  expect_identical(
    names(coef(fit_one)),
    c("alpha:(Intercept)", "alpha:x1", "beta:(Intercept)")
  )
  expect_identical(colnames(model.matrix(fit_one, part = "beta")), "(Intercept)")
  expect_identical(nrow(model.matrix(fit_one, part = "beta")), nrow(data))

  # The beta family models gamma and delta
  fit_beta <- gkwreg(y ~ x1 | x2, data = data, family = "beta")
  expect_identical(
    names(coef(fit_beta)),
    c("gamma:(Intercept)", "gamma:x1", "delta:(Intercept)", "delta:x2")
  )

  # More parts than modeled parameters
  expect_error(
    gkwreg(y ~ x1 | x2 | g, data = data, family = "kw"),
    "'formula' has 3 parts but family 'kw' models 2 parameters \\(alpha, beta\\)"
  )
  expect_error(
    gkwreg(y ~ 1 | 1 | 1 | x1, data = data, family = "mc"),
    "models 3 parameters \\(gamma, delta, lambda\\)"
  )
})

test_that("offset() terms in the formula are an error", {
  data <- frame_test_data()

  expect_error(
    gkwreg(y ~ x1 + offset(x2), data = data, family = "kw"),
    "offset\\(\\) terms are not supported"
  )
  expect_error(
    gkwreg(y ~ x1 | offset(x2), data = data, family = "kw"),
    "offset\\(\\) terms are not supported"
  )
})

test_that("a formula needs exactly one response", {
  data <- frame_test_data()

  expect_error(gkwreg(~x1, data = data, family = "kw"), "exactly one response")
  expect_error(
    gkwreg(y | x2 ~ x1, data = data, family = "kw"),
    "exactly one response"
  )
})

# =============================================================================
# Response and design checks
# =============================================================================

test_that("a response outside (0, 1) is an error", {
  data <- frame_test_data()

  for (bad in c(0, 1, 1.2, -0.1, Inf)) {
    data_bad <- data
    data_bad$y[7] <- bad
    expect_error(
      gkwreg(y ~ x1, data = data_bad, family = "kw"),
      "open interval \\(0, 1\\); 1 of 150 values",
      info = bad
    )
  }

  # The check applies to the transformed response
  expect_error(
    gkwreg(I(2 * y) ~ x1, data = data, family = "kw"),
    "open interval \\(0, 1\\)"
  )
  expect_error(
    gkwreg(g ~ x1, data = data, family = "kw"),
    "must be a numeric vector"
  )
  expect_error(
    gkwreg(cbind(y, y) ~ x1, data = data, family = "kw"),
    "must be a numeric vector"
  )
})

test_that("a rank-deficient design is an error naming the parameter", {
  data <- frame_test_data()
  data$one <- 1
  data$x1_twice <- 2 * data$x1
  data$g_copy <- data$g

  # Constant duplicate of the intercept
  expect_error(
    gkwreg(y ~ x1 + one | x2, data = data, family = "kw"),
    "design matrix for 'alpha' is rank deficient.*: one$"
  )
  # Collinear columns in the second part
  expect_error(
    gkwreg(y ~ x1 | x2 + x1 + x1_twice, data = data, family = "kw"),
    "design matrix for 'beta' is rank deficient.*: x1_twice$"
  )
  # Duplicated factor
  expect_error(
    gkwreg(y ~ g + g_copy, data = data, family = "kw"),
    "design matrix for 'alpha' is rank deficient"
  )
  # A part without any column
  expect_error(
    gkwreg(y ~ x1 | 0, data = data, family = "kw"),
    "formula part for 'beta' has no terms"
  )
  # An infinite covariate value
  expect_error(
    gkwreg(y ~ x1 | log(x2 - min(x2)), data = data, family = "kw"),
    "design matrix for 'beta' has missing or infinite values"
  )
})

test_that("strongly correlated but distinct columns still fit", {
  data <- frame_test_data()
  set.seed(5)
  data$x1_near <- data$x1 + rnorm(nrow(data), sd = 0.01)

  fit <- gkwreg(y ~ x1 + x1_near, data = data, family = "kw")
  expect_true(fit$convergence)
  expect_true(all(is.finite(fit$se)))
})

# =============================================================================
# Stored components and extractors
# =============================================================================

test_that("the fit stores terms, factor levels and contrasts per parameter", {
  data <- frame_test_data()
  fit <- gkwreg(y ~ poly(x1, 2) | x2 + g, data = data, family = "kw")

  expect_named(fit$terms, c("full", "alpha", "beta"))
  expect_s3_class(fit$terms$full, "terms")
  expect_identical(attr(fit$terms$alpha, "term.labels"), "poly(x1, 2)")
  expect_identical(attr(fit$terms$beta, "term.labels"), c("x2", "g"))
  expect_equal(attr(fit$terms$alpha, "response"), 0)

  # Part terms carry the prediction calls of the model frame
  predvars <- attr(fit$terms$alpha, "predvars")
  expect_true("coefs" %in% names(predvars[[2]]))

  expect_identical(fit$levels, list(
    alpha = stats::setNames(list(), character(0)), beta = list(g = c("a", "b", "c"))
  ))
  expect_named(fit$contrasts, c("alpha", "beta"))

  # x = TRUE keeps its meaning next to the other components
  expect_null(fit$x)
  expect_null(gkwreg(y ~ x1, data = data, family = "kw", model = FALSE)$model)
})

test_that("model.frame() and terms() cover all formula parts", {
  data <- frame_test_data()
  fit <- gkwreg(y ~ x1 | x2 + g, data = data, family = "kw")

  mf <- model.frame(fit)
  expect_identical(names(mf), c("y", "x1", "x2", "g"))
  expect_identical(nrow(mf), nrow(data))
  expect_equal(unname(stats::model.response(mf)), data$y)

  tt <- terms(fit)
  expect_s3_class(tt, "terms")
  expect_identical(tt, attr(mf, "terms"))
  expect_setequal(all.vars(tt), c("y", "x1", "x2", "g"))

  expect_identical(deparse(formula(fit)), "y ~ x1 | x2 + g")

  fit_no_model <- gkwreg(y ~ x1 | x2, data = data, family = "kw", model = FALSE)
  expect_error(model.frame(fit_no_model), "model = TRUE")
  expect_s3_class(terms(fit_no_model), "terms")
})

test_that("model.matrix() returns the design of the requested part", {
  data <- frame_test_data()
  fit <- gkwreg(y ~ x1 | x2 + g, data = data, family = "kw")
  fit_x <- gkwreg(y ~ x1 | x2 + g, data = data, family = "kw", x = TRUE)

  expect_identical(colnames(model.matrix(fit)), c("(Intercept)", "x1"))
  expect_identical(
    colnames(model.matrix(fit, part = "beta")),
    c("(Intercept)", "x2", "gb", "gc")
  )
  expect_identical(model.matrix(fit, part = 2), model.matrix(fit, part = "beta"))
  expect_identical(model.matrix(fit, part = "alpha"), model.matrix(fit))

  # The rebuilt matrices are the ones used in the fit
  expect_identical(model.matrix(fit, part = "alpha"), fit_x$x$alpha)
  expect_identical(model.matrix(fit, part = "beta"), fit_x$x$beta)
  expect_identical(model.matrix(fit_x, part = "beta"), fit_x$x$beta)

  # The design reproduces the stored parameter vector
  eta <- drop(model.matrix(fit, part = "beta") %*% coef(fit)[3:6])
  expect_equal(unname(exp(eta)), as.vector(fit$parameter_vectors$betaVec))

  expect_error(model.matrix(fit, part = "gamma"), "'part' must be one of")
  expect_error(model.matrix(fit, part = 3), "'part' must be one of")
  expect_error(model.matrix(fit, part = c(1, 2)), "'part' must be one of")
})

test_that("update() and predict() work on fits with factors in several parts", {
  data <- frame_test_data()
  fit <- gkwreg(y ~ x1 | x2, data = data, family = "kw")

  fit_up <- update(fit, . ~ . + g | . + g)
  expect_identical(names(model.frame(fit_up)), c("y", "x1", "g", "x2"))
  expect_identical(length(coef(fit_up)), 8L)

  # Arguments such as subset are evaluated in the data of the refit
  fit_sub <- update(fit, subset = x1 > 0)
  expect_identical(nobs(fit_sub), sum(data$x1 > 0))
  expect_equal(
    coef(fit_sub),
    coef(gkwreg(y ~ x1 | x2, data = data[data$x1 > 0, ], family = "kw"))
  )
  expect_identical(
    deparse(update(fit, subset = x1 > 0, evaluate = FALSE)$subset), "x1 > 0"
  )

  # New data reproduce the fitted alpha and beta of the same rows
  pars <- predict(fit_up, newdata = data[1:5, ], type = "parameter")
  expect_equal(pars$alpha, as.vector(fit_up$parameter_vectors$alphaVec[1:5]))
  expect_equal(pars$beta, as.vector(fit_up$parameter_vectors$betaVec[1:5]))
})
