# Test Suite for gkwreg Core Function
# Author: Lopes, J. E.
# Description: Comprehensive tests for the gkwreg() function covering
#              basic functionality, different families, edge cases, and error handling

library(testthat)
library(gkwreg)
library(gkwdist)

# Setup: Generate test data
setup_test_data <- function() {
  set.seed(2203)
  n <- 100
  x1 <- rnorm(n)
  x2 <- runif(n, -1, 1)

  # Generate Kumaraswamy response
  alpha <- exp(0.5 + 0.3 * x1)
  beta <- exp(1.0 - 0.2 * x2)
  y <- rkw(n, alpha = alpha, beta = beta)

  data.frame(y = y, x1 = x1, x2 = x2)
}

# =============================================================================
# CORE FUNCTION TESTS (20 tests for gkwreg)
# =============================================================================

test_that("Test 1: Basic intercept-only model fits successfully", {
  # Test that simplest possible model runs without error
  data <- setup_test_data()

  fit <- gkwreg(y ~ 1, data = data, family = "kw")

  expect_s3_class(fit, "gkwreg")
  expect_true(fit$convergence)
  expect_equal(length(coef(fit)), 2) # Only intercepts for alpha and beta
})

test_that("Test 2: Model with covariates produces correct coefficient count", {
  # Test that covariates are properly incorporated
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1 + x2, data = data, family = "kw")

  expect_equal(length(coef(fit)), 4) # 2 coefficients per parameter (intercept + 2 predictors)
  expect_true(all(!is.na(coef(fit))))
})

test_that("Test 3: Kumaraswamy family produces valid parameter estimates", {
  # Test KW family returns positive alpha and beta
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  expect_true(all(fit$parameter_vectors$alphaVec > 0))
  expect_true(all(fit$parameter_vectors$betaVec > 0))
  expect_true(all(fit$parameter_vectors$gammaVec == 1)) # Should be fixed at 1
})

test_that("Test 4: Beta family produces correct fixed parameters", {
  # Test Beta family fixes alpha=1, beta=1, lambda=1
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "beta")

  expect_equal(fit$family, "beta")
  expect_true(all(fit$parameter_vectors$alphaVec == 1))
  expect_true(all(fit$parameter_vectors$betaVec == 1))
  expect_true(all(fit$parameter_vectors$lambdaVec == 1))
})

test_that("Test 7: Different predictors per parameter specification works", {
  # Test extended formula syntax with different predictors
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1 | x2, data = data, family = "kw")

  coef_names <- names(coef(fit))
  expect_true(any(grepl("alpha:x1", coef_names)))
  expect_true(any(grepl("beta:x2", coef_names)))
  expect_false(any(grepl("alpha:x2", coef_names)))
})

test_that("Test 8: Custom log link function is applied correctly", {
  # Test custom link specification
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "kw", link = "log")

  expect_equal(fit$link$alpha, "log")
  expect_equal(fit$link$beta, "log")
})

test_that("Test 9: Named list of link functions works for different parameters", {
  # Test parameter-specific link functions
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    link = list(alpha = "log", beta = "logit")
  )

  expect_equal(fit$link$alpha, "log")
  expect_equal(fit$link$beta, "logit")
})

test_that("Test 10: Custom link scales are properly stored", {
  # Test link_scale parameter
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    link = list(alpha = "logit", beta = "probit"),
    link_scale = list(alpha = 5, beta = 15)
  )

  expect_equal(fit$link_scale$alpha, 5)
  expect_equal(fit$link_scale$beta, 15)
})

test_that("Test 11: Fitted values are within (0, 1) bounds", {
  # Test that predictions respect response bounds
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1 + x2, data = data, family = "kw")

  expect_true(all(fitted(fit) > 0))
  expect_true(all(fitted(fit) < 1))
  expect_equal(length(fitted(fit)), nrow(data))
})

test_that("Test 12: Residuals sum to approximately zero", {
  # Test residual properties
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  expect_lt(abs(sum(residuals(fit))), 1)
  expect_equal(length(residuals(fit)), nrow(data))
})

test_that("Test 13: Log-likelihood is finite", {
  # Test likelihood calculation
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  expect_true(is.finite(logLik(fit)))
})

test_that("Test 14: AIC and BIC are calculated correctly", {
  # Test information criteria
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  # AIC = -2*logLik + 2*npar
  expected_aic <- -2 * as.numeric(logLik(fit)) + 2 * fit$npar
  expect_equal(AIC(fit), expected_aic, tolerance = 1e-6)

  # BIC = -2*logLik + log(n)*npar
  expected_bic <- -2 * as.numeric(logLik(fit)) + log(fit$nobs) * fit$npar
  expect_equal(BIC(fit), expected_bic, tolerance = 1e-6)
})

test_that("Test 15: Variance-covariance matrix has correct dimensions", {
  # Test vcov output with Hessian enabled
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(hessian = TRUE)
  )

  vc <- vcov(fit)
  expect_equal(nrow(vc), length(coef(fit)))
  expect_equal(ncol(vc), length(coef(fit)))
  expect_true(isSymmetric(vc))
})

test_that("Test 16: Standard errors are positive when Hessian computed", {
  # Test standard error calculation
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(hessian = TRUE)
  )

  expect_true(all(fit$se > 0))
  expect_equal(length(fit$se), length(coef(fit)))
})

test_that("Test 17: No Hessian computation when disabled", {
  # Test that Hessian can be disabled
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(hessian = FALSE)
  )

  expect_null(fit$vcov)
  expect_null(fit$se)
})

test_that("Test 18: Both optimizers converge to the same maximum", {
  data <- setup_test_data()

  fit_nlminb <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(method = "nlminb")
  )
  fit_bfgs <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(method = "BFGS")
  )

  expect_true(fit_nlminb$convergence)
  expect_true(fit_bfgs$convergence)
  expect_equal(fit_nlminb$method, "nlminb")
  expect_equal(fit_bfgs$method, "BFGS")
  expect_lt(abs(fit_bfgs$loglik - fit_nlminb$loglik), 1e-6)
  expect_equal(coef(fit_bfgs), coef(fit_nlminb), tolerance = 1e-4)
})

test_that("Test 19: Model components returned when requested", {
  # Test model, x, y storage options
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    model = TRUE, x = TRUE, y = TRUE
  )

  expect_true("model" %in% names(fit))
  expect_true("x" %in% names(fit))
  expect_true("y" %in% names(fit))
  expect_s3_class(fit$model, "data.frame")
  expect_type(fit$x, "list")
})

test_that("Test 20: Model components not returned when disabled", {
  # Test minimal storage mode
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "ekw",
    model = FALSE, x = FALSE, y = FALSE
  )

  expect_false("model" %in% names(fit))
  expect_false("x" %in% names(fit))
  expect_false("y" %in% names(fit))
})

# =============================================================================
# ADDITIONAL TESTS: Error Handling and Edge Cases
# =============================================================================

test_that("Response outside (0,1) throws informative error", {
  # Test validation of response bounds
  data <- setup_test_data()
  data$y[1] <- 1.5 # Invalid value

  expect_error(
    gkwreg(y ~ x1, data = data, family = "kw"),
    regexp = "0.*1|bound|range"
  )
})

test_that("Invalid link function throws error", {
  # Test link validation
  data <- setup_test_data()

  expect_error(
    gkwreg(y ~ x1, data = data, family = "kw", link = "invalid_link"),
    regexp = "link"
  )
})

test_that("NA handling with na.omit works correctly", {
  # Test missing value handling
  data <- setup_test_data()
  data$y[1:5] <- NA

  fit <- gkwreg(y ~ x1, data = data, family = "kw", na.action = na.omit)

  expect_equal(fit$nobs, nrow(data) - 5)
  expect_true(fit$convergence)
})

test_that("Subset argument filters data correctly", {
  # Test subset functionality
  data <- setup_test_data()
  n_original <- nrow(data)

  fit <- gkwreg(y ~ x1, data = data, family = "kw", subset = data$x1 > 0)

  expect_true(fit$nobs < n_original)
  expect_true(fit$nobs > 0)
})

test_that("weights and offset are not arguments of gkwreg()", {
  data <- setup_test_data()
  w <- rep(1, nrow(data))

  expect_error(
    gkwreg(y ~ x1, data = data, family = "kw", weights = w),
    "unused argument"
  )
  expect_error(
    gkwreg(y ~ x1, data = data, family = "kw", offset = w),
    "unused argument"
  )
})

test_that("Formula object is properly stored", {
  # Test formula storage
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1 | x2, data = data, family = "kw")

  expect_s3_class(fit$formula, "formula")
})

test_that("Convergence message is informative", {
  # Test convergence reporting
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  expect_type(fit$message, "character")
  expect_true(nchar(fit$message) > 0)
})

test_that("Call is correctly stored in model object", {
  # Test call storage
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  expect_type(fit$call, "language")
  expect_true(as.character(fit$call[[1]]) == "gkwreg")
})

# =============================================================================
# TESTS: Different Families Comprehensive Coverage
# =============================================================================

test_that("KKw family (Kumaraswamy-Kumaraswamy) fits correctly", {
  # Test alternative four-parameter family
  data <- setup_test_data()

  # The kw data leave delta and lambda weakly identified: status warnings
  # are expected
  fit <- suppressWarnings(gkwreg(y ~ 1, data = data, family = "kkw"))

  expect_equal(fit$family, "kkw")
  expect_equal(length(coef(fit)), 4) # alpha, beta, delta, lambda
  expect_true(all(fit$parameter_vectors$gammaVec == 1)) # Gamma fixed
})

test_that("McDonald family fits correctly", {
  # Test McDonald (Beta Power) family
  data <- setup_test_data()

  fit <- gkwreg(y ~ 1, data = data, family = "mc")

  expect_equal(fit$family, "mc")
  expect_equal(length(coef(fit)), 3) # gamma, delta, lambda
  expect_true(all(fit$parameter_vectors$alphaVec == 1))
  expect_true(all(fit$parameter_vectors$betaVec == 1))
})

# =============================================================================
# TESTS: Prediction and Inference
# =============================================================================

test_that("Predict method works on new data", {
  # Test prediction functionality
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1 + x2, data = data, family = "kw")

  newdata <- data.frame(x1 = c(0, 1, -1), x2 = c(0, 0.5, -0.5))
  pred <- predict(fit, newdata = newdata, type = "response")

  expect_length(pred, 3)
  expect_true(all(pred > 0 & pred < 1))
})

test_that("Confidence intervals can be computed", {
  # Test confint method
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(hessian = TRUE)
  )

  ci <- confint(fit, level = 0.95)

  expect_equal(nrow(ci), length(coef(fit)))
  expect_equal(ncol(ci), 2)
  expect_true(all(ci[, 1] <= coef(fit)))
  expect_true(all(ci[, 2] >= coef(fit)))
})

# =============================================================================
# TESTS: Simulation-Based Parameter Recovery
# =============================================================================

test_that("Parameter recovery works for known Kumaraswamy data", {
  # Test that we can recover true parameters from simulated data
  set.seed(2024)
  n <- 500
  x <- rnorm(n)

  # True parameters: log(alpha) = 0.5 + 0.3*x, log(beta) = 1.0
  alpha_true <- exp(0.5 + 0.3 * x)
  beta_true <- exp(1.0)
  y <- rkw(n, alpha = alpha_true, beta = beta_true)

  data <- data.frame(y = y, x = x)
  fit <- gkwreg(y ~ x | 1, data = data, family = "kw")

  # Check recovery of intercepts (allowing for estimation error)
  expect_equal(as.numeric(coef(fit)["alpha:(Intercept)"]), 0.5, tolerance = 0.15)
  expect_equal(as.numeric(coef(fit)["alpha:x"]), 0.3, tolerance = 0.1)
  expect_equal(as.numeric(coef(fit)["beta:(Intercept)"]), 1.0, tolerance = 0.15)
})

# =============================================================================
# TESTS: Real Data Examples
# =============================================================================

test_that("GasolineYield dataset fits successfully", {
  # Test with real dataset from package
  data(GasolineYield)

  fit <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")

  expect_true(fit$convergence)
  expect_true(fit$nobs > 0)
})

test_that("Model comparison works with nested models", {
  # Test anova method for model comparison
  data <- setup_test_data()

  fit1 <- gkwreg(y ~ 1, data = data, family = "kw")
  fit2 <- gkwreg(y ~ x1, data = data, family = "kw")

  comparison <- anova(fit1, fit2)

  expect_s3_class(comparison, "anova")
  expect_true(logLik(fit2) >= logLik(fit1)) # More complex model should fit better
})

# =============================================================================
# TESTS: Edge Cases and Robustness
# =============================================================================

test_that("Very small sample size produces warning or still fits", {
  # Test behavior with minimal data
  set.seed(123)
  n <- 20
  x <- rnorm(n)
  y <- rkw(n, alpha = 2, beta = 3)
  data <- data.frame(y = y, x = x)

  # Should still fit but may be unstable
  expect_no_error(
    fit <- gkwreg(y ~ x, data = data, family = "kw")
  )
})

test_that("Perfect separation handled gracefully", {
  # Test extreme predictor values
  set.seed(456)
  n <- 100
  x <- c(rep(-10, 50), rep(10, 50))
  y <- c(rkw(50, alpha = 0.5, beta = 2), rkw(50, alpha = 5, beta = 2))
  data <- data.frame(y = y, x = x)

  # Should converge or provide informative message
  fit <- gkwreg(y ~ x,
    data = data, family = "kw",
    control = gkw_control(maxit = 1000)
  )

  expect_type(fit$convergence, "logical")
})

test_that("High collinearity in predictors still produces estimates", {
  # Test multicollinearity handling
  set.seed(789)
  n <- 100
  x1 <- rnorm(n)
  x2 <- x1 + rnorm(n, sd = 0.01) # Nearly perfect correlation
  y <- rkw(n, alpha = 2, beta = 2)
  data <- data.frame(y = y, x1 = x1, x2 = x2)

  fit <- gkwreg(y ~ x1 + x2, data = data, family = "kw")

  # Should fit but SEs may be large
  expect_s3_class(fit, "gkwreg")
})

# =============================================================================
# TESTS: Summary and Print Methods
# =============================================================================

test_that("Summary method produces informative output", {
  # Test summary.gkwreg
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(hessian = TRUE)
  )

  summ <- summary(fit)

  expect_s3_class(summ, "summary.gkwreg")
  expect_true("coefficients" %in% names(summ))
})

test_that("Print method works without errors", {
  # Test print.gkwreg
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  expect_output(print(fit), regexp = "gkwreg|Kumaraswamy")
})

test_that("Coef method extracts coefficients correctly", {
  # Test coef.gkwreg
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  cf <- coef(fit)

  expect_type(cf, "double")
  expect_true(is.numeric(cf))
  expect_true(!is.null(names(cf)))
})

# =============================================================================
# TESTS: Control Parameters
# =============================================================================

test_that("Maximum iterations parameter is respected", {
  data <- setup_test_data()

  expect_warning(
    fit <- gkwreg(y ~ x1,
      data = data, family = "kw",
      control = gkw_control(maxit = 3)
    ),
    "Optimizer did not converge"
  )

  expect_false(fit$convergence)
  expect_identical(fit$iterations, 3L)
})

test_that("Tolerance parameters affect convergence", {
  data <- setup_test_data()

  fit_tight <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(reltol = 1e-10)
  )
  fit_loose <- gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(reltol = 1e-2)
  )

  expect_lt(fit_loose$iterations, fit_tight$iterations)
  expect_lte(fit_loose$loglik, fit_tight$loglik)
})

test_that("Silent mode suppresses output", {
  # Test silent control
  data <- setup_test_data()

  expect_silent(
    fit <- gkwreg(y ~ x1,
      data = data, family = "kw",
      control = gkw_control(silent = TRUE)
    )
  )
})

# =============================================================================
# TESTS: Multiple Link Functions
# =============================================================================

test_that("Probit link functions work correctly", {
  # Test probit link for delta parameter
  set.seed(321)
  n <- 150
  x <- rnorm(n)
  gamma <- exp(0.5)
  delta <- pnorm(0.2 + 0.3 * x) # Probit scale
  lambda <- exp(1.0)
  y <- rgkw(n,
    alpha = 1, beta = 1, gamma = gamma,
    delta = delta, lambda = lambda
  )

  data <- data.frame(y = y, x = x)
  # The mc family models gamma | delta | lambda
  fit <- gkwreg(y ~ 1 | x | 1,
    data = data, family = "mc",
    link = list(delta = "probit")
  )

  expect_equal(fit$link$delta, "probit")
  expect_true(fit$convergence)
})

test_that("links other than log, logit, probit, cauchy and cloglog are errors", {
  data <- setup_test_data()

  for (bad in c("identity", "sqrt", "inverse", "inverse-square")) {
    expect_error(
      gkwreg(y ~ x1, data = data, family = "kw", link = bad),
      "Supported links: log, logit, probit, cauchy, cloglog"
    )
    expect_error(
      gkwreg(y ~ x1, data = data, family = "kw", link = list(alpha = bad)),
      "Supported links: log, logit, probit, cauchy, cloglog"
    )
  }
})

test_that("Cauchy link function works", {
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "kw",
    link = list(alpha = "cauchy")
  )

  expect_equal(fit$link$alpha, "cauchy")
  expect_true(fit$convergence)
})

test_that("Cloglog link function works", {
  # Test complementary log-log link
  data <- setup_test_data()

  # The beta family models gamma | delta
  fit <- gkwreg(y ~ 1 | 1,
    data = data, family = "beta",
    link = list(delta = "cloglog")
  )

  expect_equal(fit$link$delta, "cloglog")
})

# =============================================================================
# TESTS: Diagnostic Statistics
# =============================================================================

test_that("RMSE is computed correctly", {
  # Test root mean squared error
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  manual_rmse <- sqrt(mean(residuals(fit)^2))

  expect_equal(fit$rmse, manual_rmse, tolerance = 1e-10)
})

test_that("Efron R-squared is between 0 and 1", {
  # Test pseudo R-squared
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1 + x2, data = data, family = "kw")

  expect_true(fit$efron_r2 >= 0)
  expect_true(fit$efron_r2 <= 1)
})

test_that("Mean absolute error is positive", {
  # Test MAE
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1, data = data, family = "kw")

  expect_true(fit$mean_absolute_error > 0)
  manual_mae <- mean(abs(residuals(fit)))
  expect_equal(fit$mean_absolute_error, manual_mae, tolerance = 1e-10)
})

test_that("Degrees of freedom calculated correctly", {
  # Test df.residual
  data <- setup_test_data()
  fit <- gkwreg(y ~ x1 + x2, data = data, family = "kw")

  expected_df <- nrow(data) - length(coef(fit))
  expect_equal(fit$df.residual, expected_df)
})

test_that("gkw family returns per-observation parameter vectors", {
  # alphaVec must follow the alpha linear predictor, not repeat its mean
  data <- setup_test_data()
  fit <- suppressWarnings(gkwreg(y ~ x1, data = data, family = "gkw"))
  cf <- coef(fit)
  alpha_hat <- exp(cf[["alpha:(Intercept)"]] + cf[["alpha:x1"]] * data$x1)

  expect_length(fit$parameter_vectors$alphaVec, nrow(data))
  expect_gt(stats::sd(fit$parameter_vectors$alphaVec), 0)
  expect_equal(as.vector(fit$parameter_vectors$alphaVec), alpha_hat,
               tolerance = 1e-8)
})

# =============================================================================
# TESTS: Fit status
# =============================================================================

test_that("a collinear design is an error", {
  data <- setup_test_data()
  data$x1_twice <- 2 * data$x1

  expect_error(
    gkwreg(y ~ x1 + x1_twice, data = data, family = "kw"),
    "design matrix for 'alpha' is rank deficient"
  )
})

test_that("a fit that stops at the iteration limit warns and is not converged", {
  data <- setup_test_data()

  expect_warning(
    fit <- gkwreg(y ~ x1,
      data = data, family = "kw",
      control = gkw_control(maxit = 2, hessian = FALSE)
    ),
    "Optimizer did not converge"
  )
  expect_false(fit$convergence)
  expect_identical(fit$iterations, 2L)
})

test_that("a Hessian that is not positive definite warns", {
  data <- setup_test_data()
  local_mocked_bindings(
    sdreport = function(...) {
      list(cov.fixed = matrix(NaN, 3, 3), pdHess = FALSE)
    },
    .package = "TMB"
  )

  expect_warning(
    fit <- gkwreg(y ~ x1, data = data, family = "kw"),
    "not positive definite"
  )
  expect_length(fit$se, length(coef(fit)))
  expect_false(all(is.finite(fit$se)))
})

test_that("a failing sdreport() gives NA standard errors of full dimension", {
  data <- setup_test_data()
  local_mocked_bindings(
    sdreport = function(...) stop("forced failure"),
    .package = "TMB"
  )

  expect_warning(
    fit <- gkwreg(y ~ x1, data = data, family = "kw"),
    "Could not compute standard errors"
  )
  npar <- length(coef(fit))
  expect_identical(fit$se, stats::setNames(rep(NA_real_, npar), names(coef(fit))))
  expect_identical(dim(fit$vcov), c(npar, npar))
  expect_true(all(is.na(fit$vcov)))
  expect_identical(rownames(fit$vcov), names(coef(fit)))
})

test_that("a non-finite log-likelihood is not a converged fit", {
  data <- setup_test_data()
  # Optimizer that reports success with an infinite objective
  local_mocked_bindings(
    nlminb = function(start, ...) {
      list(
        par = start, objective = -Inf, convergence = 0L, message = "stub",
        iterations = 1L, evaluations = c("function" = 1L, gradient = 1L)
      )
    },
    .package = "stats"
  )

  expect_warning(
    fit <- gkwreg(y ~ x1,
      data = data, family = "kw",
      control = gkw_control(hessian = FALSE)
    ),
    "Log-likelihood is not finite"
  )
  expect_false(fit$convergence)
})

test_that("a converged fit with a positive definite Hessian does not warn", {
  data <- setup_test_data()

  expect_no_warning(fit <- gkwreg(y ~ x1, data = data, family = "kw"))
  expect_true(fit$convergence)
  expect_true(all(is.finite(fit$se)))
})

test_that("iterations and evaluations are stored separately", {
  data <- setup_test_data()

  fit_nlminb <- gkwreg(y ~ x1, data = data, family = "kw")
  expect_type(fit_nlminb$iterations, "integer")
  expect_gt(fit_nlminb$iterations, 0)
  expect_named(fit_nlminb$evaluations, c("function", "gradient"))

  # optim() counts evaluations only
  fit_bfgs <- suppressWarnings(gkwreg(y ~ x1,
    data = data, family = "kw",
    control = gkw_control(method = "BFGS")
  ))
  expect_true(is.na(fit_bfgs$iterations))
  expect_named(fit_bfgs$evaluations, c("function", "gradient"))
  expect_gt(fit_bfgs$evaluations[["function"]], 0)
})

# =============================================================================
# TESTS: Partial link specifications
# =============================================================================

test_that("a partial link list keeps the default links of the other parameters", {
  data <- setup_test_data()

  fit_kw <- gkwreg(y ~ x1,
    data = data, family = "kw",
    link = list(beta = "logit")
  )
  expect_identical(fit_kw$link, list(alpha = "log", beta = "logit"))
  expect_identical(fit_kw$link_scale, list(alpha = NA_real_, beta = 10))

  # delta keeps its default log link, which has no scale
  fit_beta <- gkwreg(y ~ x1,
    data = data, family = "beta",
    link = list(gamma = "log")
  )
  expect_identical(fit_beta$link, list(gamma = "log", delta = "log"))
  expect_identical(fit_beta$link_scale, list(gamma = NA_real_, delta = NA_real_))

  # Same fit as with the default links spelled out
  fit_default <- gkwreg(y ~ x1, data = data, family = "beta")
  expect_equal(coef(fit_beta), coef(fit_default), tolerance = 1e-10)
})

test_that("a partial link_scale list keeps the default scales of the other parameters", {
  data <- setup_test_data()

  fit <- gkwreg(y ~ x1,
    data = data, family = "beta",
    link = "logit", link_scale = list(delta = 5)
  )
  expect_identical(fit$link_scale, list(gamma = 10, delta = 5))
  expect_identical(fit$link, list(gamma = "logit", delta = "logit"))

  # One number applies to every parameter with a bounded link
  fit_one <- gkwreg(y ~ x1,
    data = data, family = "beta",
    link = list(delta = "probit"), link_scale = 7
  )
  expect_identical(fit_one$link_scale, list(gamma = NA_real_, delta = 7))
})

test_that("link_scale is validated against the links", {
  data <- setup_test_data()

  # The log link has no scale
  expect_error(
    gkwreg(y ~ x1, data = data, family = "beta", link_scale = list(delta = 5)),
    "delta uses the log link"
  )
  expect_error(
    gkwreg(y ~ x1, data = data, family = "kw", link_scale = 5),
    "no parameter has one"
  )
  expect_error(
    gkwreg(y ~ x1,
      data = data, family = "kw",
      link = "logit", link_scale = list(alpha = -1)
    ),
    "positive finite"
  )
  expect_error(
    gkwreg(y ~ x1,
      data = data, family = "kw",
      link = "logit", link_scale = list(gamma = 2)
    ),
    "must name modeled parameters"
  )
})

test_that("an indefinite Hessian warns and gives NA standard errors", {
  data <- setup_test_data()

  # One iteration from a point far from the maximum, where the negative
  # log-likelihood is not convex
  warnings <- character()
  fit <- withCallingHandlers(
    gkwreg(y ~ x1 | x1,
      data = data, family = "kw",
      control = gkw_control(
        start = list(alpha = c(-3, 0), beta = c(3, 0)), maxit = 1
      )
    ),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  hessian <- fit$tmb_object$he(unname(coef(fit)))
  expect_lt(min(eigen(hessian, symmetric = TRUE)$values), -1)

  expect_identical(sum(grepl("not positive definite", warnings)), 1L)
  expect_identical(sum(grepl("Optimizer did not converge", warnings)), 1L)
  expect_length(warnings, 2L)
  expect_true(all(is.na(fit$se)))
  expect_true(all(is.na(vcov(fit))))
  expect_identical(dim(vcov(fit)), c(4L, 4L))
  expect_identical(names(fit$se), names(coef(fit)))
})

test_that("non-finite objective evaluations give no optimizer warnings", {
  data <- setup_test_data()
  evaluations <- 0L
  real_object <- .gkw_tmb_object
  # The objective is NaN at its third to sixth evaluations
  local_mocked_bindings(
    .gkw_tmb_object = function(...) {
      obj <- real_object(...)
      fn <- obj$fn
      obj$fn <- function(par) {
        evaluations <<- evaluations + 1L
        if (evaluations %in% 3:6) NaN else fn(par)
      }
      obj
    }
  )

  for (method in c("nlminb", "BFGS")) {
    evaluations <- 0L
    expect_no_warning(
      fit <- gkwreg(y ~ x1 | x1,
        data = data, family = "kw",
        control = gkw_control(method = method, hessian = FALSE)
      )
    )
    expect_gt(evaluations, 6L)
    expect_true(fit$convergence)
  }
})

test_that("a fitted parameter at the boundary warns once and is stored", {
  # alpha = 5 in the data, bounded above by 2 in the model; one iteration
  # from a linear predictor of 30, where alpha is within 1e-12 of its bound
  set.seed(11)
  bounded <- data.frame(y = rkw(300, alpha = 5, beta = 2))
  for (method in c("nlminb", "BFGS")) {
    warnings <- character()
    fit <- withCallingHandlers(
      gkwreg(y ~ 1,
        data = bounded, family = "kw",
        link = list(alpha = "logit"), link_scale = list(alpha = 2),
        control = gkw_control(
          method = method, start = list(alpha = 30), maxit = 1,
          hessian = FALSE
        )
      ),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_gt(fit$fitted_parameters$alpha, 2 * (1 - 1e-9))
    expect_identical(
      sum(grepl("boundary of the parameter space \\(alpha\\)", warnings)), 1L
    )
    expect_true(fit$boundary)
  }

  # An interior fit has no boundary status
  interior <- gkwreg(y ~ x1, data = setup_test_data(), family = "kw")
  expect_false(interior$boundary)
})

test_that("the boundary is 1e-6, 1e6 (1e30 for beta) and a bounded link's scale", {
  link <- list(alpha = "log", beta = "log", delta = "logit")
  scale <- list(alpha = NA_real_, beta = NA_real_, delta = 10)
  at <- function(alpha, beta, delta) {
    .gkw_at_boundary(
      cbind(alpha = alpha, beta = beta, delta = delta), link, scale
    )
  }
  expect_identical(
    at(c(1e-6, 1e6), c(1e-6, 1e30), c(1e-6, 10 * (1 - 1e-6))), character()
  )
  expect_identical(at(c(1, 0.9e-6), 1, 5), "alpha")
  expect_identical(at(c(1, 1.1e6), 1, 5), "alpha")
  expect_identical(at(1, c(1e17, 1.1e30), 5), "beta")
  expect_identical(at(1, 1, 10 * (1 - 1e-7)), "delta")
  expect_identical(at(1, 1, 1e-7), "delta")
  expect_identical(at(Inf, NA, NaN), c("alpha", "beta", "delta"))
})

test_that("a large standard error of a linear predictor warns and is stored", {
  data <- setup_test_data()

  # A regular fit: no warning, no weak parameter
  expect_no_warning(fit <- gkwreg(y ~ x1, data = data, family = "kw"))
  expect_identical(fit$weak, c(alpha = FALSE, beta = FALSE))

  # Without a covariance matrix the status is NA
  no_hessian <- gkwreg(y ~ x1,
    data = data, family = "kw", control = gkw_control(hessian = FALSE)
  )
  expect_identical(no_hessian$weak, c(alpha = NA, beta = NA))

  # A covariance matrix with a standard error of 30 for the beta intercept
  local_mocked_bindings(
    sdreport = function(...) {
      list(cov.fixed = diag(c(1e-4, 1e-4, 900)), pdHess = TRUE)
    },
    .package = "TMB"
  )
  warnings <- character()
  weak_fit <- withCallingHandlers(
    gkwreg(y ~ x1, data = data, family = "kw"),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(warnings, 1L)
  expect_match(warnings, "Weakly identified parameters \\(beta\\)")
  expect_identical(weak_fit$weak, c(alpha = FALSE, beta = TRUE))
})

test_that("the standard error of a linear predictor is sqrt(x' V x)", {
  X <- list(
    alpha = cbind(1, c(0, 2, -1)), beta = matrix(1, 3, 1)
  )
  V <- matrix(0, 3, 3)
  V[1:2, 1:2] <- c(4, 1, 1, 9)
  V[3, 3] <- 0.25
  # x' V x at x = (1, 2): 4 + 2 * 2 * 1 + 4 * 9 = 44
  expect_equal(
    .gkw_predictor_se(X, V), c(alpha = sqrt(44), beta = 0.5),
    tolerance = 1e-14
  )
  expect_identical(
    .gkw_predictor_se(X, NULL), c(alpha = NA_real_, beta = NA_real_)
  )
  expect_identical(
    .gkw_predictor_se(X, V * NA), c(alpha = NA_real_, beta = NA_real_)
  )
})
