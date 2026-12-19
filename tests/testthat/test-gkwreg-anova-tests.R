# Test Suite for anova.gkwreg Method
# Author: Lopes, J. E.
# Description: Comprehensive tests for the anova() method for gkwreg objects
#              covering single models, nested model comparisons, likelihood ratio tests,
#              and edge cases

library(testthat)
library(gkwreg)
library(gkwdist)

# Setup: Generate test data and fit models
setup_anova_models <- function() {
  set.seed(98765)
  n <- 1500
  x1 <- rnorm(n)
  x2 <- runif(n, -1, 1)
  x3 <- rnorm(n, mean = 1, sd = 0.5)

  # Generate Kumaraswamy response
  alpha <- exp(0.5 + 0.2 * x1)
  beta <- exp(1.2 - 0.15 * x2)
  y <- rkw(n, alpha = alpha, beta = beta)

  data <- data.frame(y = y, x1 = x1, x2 = x2, x3 = x3)

  # Fit nested sequence of models
  fit0 <- gkwreg(y ~ 1, data = data, family = "kw")
  fit1 <- gkwreg(y ~ x1, data = data, family = "kw")
  fit2 <- gkwreg(y ~ x1 + x2, data = data, family = "kw")
  fit3 <- gkwreg(y ~ x1 + x2 + x3, data = data, family = "kw")

  list(data = data, fit0 = fit0, fit1 = fit1, fit2 = fit2, fit3 = fit3)
}

models <- setup_anova_models()

# =============================================================================
# BASIC FUNCTIONALITY TESTS
# =============================================================================

test_that("Test 1: Single model anova returns correct structure", {
  # Test anova on single model produces proper output
  # models <- setup_anova_models()

  result <- anova(models$fit1)

  expect_s3_class(result, c("anova.gkwreg", "anova", "data.frame"))
  expect_true("Resid. Df" %in% names(result))
  expect_true("Resid. Dev" %in% names(result))
  expect_equal(nrow(result), 1)
})

test_that("Test 2: Single model shows correct degrees of freedom", {
  # Test that residual df matches model specification
  # models <- setup_anova_models()

  result <- anova(models$fit1)

  expected_df <- models$fit1$df.residual
  expect_equal(result[1, "Resid. Df"], expected_df)
})

test_that("Test 3: Single model shows correct deviance", {
  # Test deviance calculation for single model
  # models <- setup_anova_models()

  result <- anova(models$fit1)

  expected_dev <- -2 * as.numeric(logLik(models$fit1))
  expect_equal(result[1, "Resid. Dev"], expected_dev, tolerance = 1e-6)
})

test_that("Test 4: Two nested models produce comparison", {
  # Test basic two-model comparison
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1)

  expect_equal(nrow(result), 2)
  expect_true("Df" %in% names(result))
  expect_true("Deviance" %in% names(result))
  expect_true(!is.na(result[2, "Df"]))
})

test_that("Test 5: Multiple nested models all appear in output", {
  # Test three-model comparison
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2)

  expect_equal(nrow(result), 3)
  expect_equal(sum(!is.na(result$Df)), 2) # Two comparisons
})

# =============================================================================
# LIKELIHOOD RATIO TEST STATISTICS
# =============================================================================

test_that("Test 6: LRT statistic calculated correctly", {
  # Test likelihood ratio test statistic computation
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, test = "Chisq")

  # Manual calculation
  ll0 <- as.numeric(logLik(models$fit0))
  ll1 <- as.numeric(logLik(models$fit1))
  expected_lrt <- -2 * (ll0 - ll1)

  expect_equal(result[2, "Deviance"], expected_lrt, tolerance = 1e-6)
})

test_that("Test 7: LRT statistic is positive for better fitting model", {
  # Test that more complex model has better fit (positive LRT)
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit2, test = "Chisq")

  expect_true(result[2, "Deviance"] > 0)
})

test_that("Test 8: Degrees of freedom difference calculated correctly", {
  # Test df calculation between models
  # models <- setup_anova_models()

  result <- anova(models$fit1, models$fit2)

  df_diff <- models$fit1$npar - models$fit2$npar
  expect_equal(result[2, "Df"], -df_diff)
})

test_that("Test 9: P-values are between 0 and 1", {
  # Test p-value validity
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2, test = "Chisq")

  p_values <- result$`Pr(>Chi)`[!is.na(result$`Pr(>Chi)`)]
  expect_true(all(p_values >= 0 & p_values <= 1))
})

test_that("Test 10: P-values match manual chi-squared calculation", {
  # Test p-value computation accuracy
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, test = "Chisq")

  # Manual p-value
  lrt_stat <- result[2, "Deviance"]
  df_diff <- abs(result[2, "Df"])
  expected_pval <- pchisq(lrt_stat, df = df_diff, lower.tail = FALSE)

  expect_equal(result[2, "Pr(>Chi)"], expected_pval, tolerance = 1e-8)
})

# =============================================================================
# TEST ARGUMENT VARIATIONS
# =============================================================================

test_that("Test 11: test='none' suppresses p-values", {
  # Test that test='none' removes hypothesis testing
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, test = "none")

  expect_false("Pr(>Chi)" %in% names(result))
})

test_that("Test 12: test='Chisq' includes p-values", {
  # Test that test='Chisq' includes chi-squared test
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, test = "Chisq")

  expect_true("Pr(>Chi)" %in% names(result))
  expect_false(is.na(result[2, "Pr(>Chi)"]))
})

test_that("Test 13: Default test is Chisq", {
  # Test default behavior includes chi-squared test
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1)

  expect_true("Pr(>Chi)" %in% names(result))
})

# =============================================================================
# MODEL ORDERING
# =============================================================================

test_that("Test 14: Models automatically ordered by complexity", {
  # Test that models are sorted by degrees of freedom
  # models <- setup_anova_models()

  # Provide models in reverse order
  result <- anova(models$fit3, models$fit0, models$fit2)

  # Should be ordered from simplest to most complex
  expect_true(all(diff(result$`Resid. Df`) <= 0))
})

test_that("Test 15: Reversed model order produces same results", {
  # Test that order of input doesn't matter
  # models <- setup_anova_models()

  result1 <- anova(models$fit0, models$fit1, models$fit2)
  result2 <- anova(models$fit2, models$fit1, models$fit0)

  expect_equal(result1$`Resid. Df`, result2$`Resid. Df`)
  expect_equal(result1$`Resid. Dev`, result2$`Resid. Dev`)
})

# =============================================================================
# DIFFERENT FAMILIES
# =============================================================================

test_that("Test 16: Nested families comparison works (kw vs ekw)", {
  # Test comparison between Kumaraswamy and Exponentiated Kumaraswamy
  # models <- setup_anova_models()

  fit_kw <- gkwreg(y ~ x1, data = models$data, family = "kw")
  fit_ekw <- gkwreg(y ~ x1, data = models$data, family = "ekw")

  result <- anova(fit_kw, fit_ekw)

  expect_equal(nrow(result), 2)
  expect_true(result[2, "Deviance"] >= 0) # ekw should fit better or equal
})

test_that("Test 17: Nested families comparison (beta vs mc)", {
  # Test Beta vs McDonald comparison
  # models <- setup_anova_models()

  fit_beta <- gkwreg(y ~ x1, data = models$data, family = "beta")
  fit_mc <- gkwreg(y ~ x1, data = models$data, family = "mc")

  result <- anova(fit_beta, fit_mc)

  expect_s3_class(result, "anova.gkwreg")
  expect_equal(nrow(result), 2)
})

# =============================================================================
# DIFFERENT FORMULA SPECIFICATIONS
# =============================================================================

test_that("Test 19: Different predictors per parameter are compared", {
  # Test models with different parameter specifications
  # models <- setup_anova_models()

  fit_same <- gkwreg(y ~ x1, data = models$data, family = "kw")
  fit_diff <- gkwreg(y ~ x1 | x2, data = models$data, family = "kw")

  result <- anova(fit_same, fit_diff)

  expect_equal(nrow(result), 2)
  expect_true(abs(result[2, "Df"]) > 0)
})

test_that("Test 20: Intercept-only vs predictors comparison", {
  # Test adding predictors to intercept-only model
  # models <- setup_anova_models()

  fit_int <- gkwreg(y ~ 1 | 1, data = models$data, family = "kw")
  fit_pred <- gkwreg(y ~ x1 | x2, data = models$data, family = "kw")

  result <- anova(fit_int, fit_pred, test = "Chisq")

  expect_true(result[2, "Pr(>Chi)"] >= 0)
  expect_true(result[2, "Deviance"] > 0)
})

test_that("Test 21: Interaction terms comparison", {
  # Test models with and without interactions
  # models <- setup_anova_models()

  fit_main <- gkwreg(y ~ x1 + x2, data = models$data, family = "kw")
  fit_inter <- gkwreg(y ~ x1 * x2, data = models$data, family = "kw")

  result <- anova(fit_main, fit_inter)

  expect_equal(nrow(result), 2)
  # Interaction model should have more parameters
  expect_true(result[2, "Resid. Df"] < result[1, "Resid. Df"])
})

# =============================================================================
# OUTPUT STRUCTURE VALIDATION
# =============================================================================

test_that("Test 22: Output has correct class attributes", {
  # Test return object class
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1)

  expect_s3_class(result, "anova.gkwreg")
  expect_s3_class(result, "anova")
  expect_s3_class(result, "data.frame")
})

test_that("Test 23: All required columns present", {
  # Test that all expected columns exist
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, test = "Chisq")

  required_cols <- c("Resid. Df", "Resid. Dev", "Df", "Deviance", "Pr(>Chi)")
  expect_true(all(required_cols %in% names(result)))
})

test_that("Test 24: Row names are informative", {
  # Test that rows have meaningful names
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2)

  expect_true(!is.null(rownames(result)))
  expect_equal(length(rownames(result)), 3)
})

test_that("Test 25: First row has NA for comparison columns", {
  # Test that baseline model has NA for Df and Deviance
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1)

  expect_true(is.na(result[1, "Df"]))
  expect_true(is.na(result[1, "Deviance"]))
})

# =============================================================================
# EDGE CASES AND ERROR HANDLING
# =============================================================================

test_that("Test 26: Models with the same number of coefficients; no test is computed give no test", {
  fit_a <- gkwreg(y ~ x1, data = models$data, family = "kw")
  fit_b <- gkwreg(y ~ x1, data = models$data, family = "kw")

  expect_warning(result <- anova(fit_a, fit_b), "same number of coefficients; no test is computed")

  expect_equal(result[2, "Df"], 0)
  expect_true(is.na(result[2, "Deviance"]))
  expect_true(is.na(result[2, "Pr(>Chi)"]))
})

test_that("Test 27: Single model with test='Chisq' doesn't error", {
  # Test that test argument doesn't break single model anova
  # models <- setup_anova_models()

  expect_no_error(
    result <- anova(models$fit1, test = "Chisq")
  )
})

test_that("Test 28: Models with different predictors and equal size warn", {
  fit_x1 <- gkwreg(y ~ x1, data = models$data, family = "kw")
  fit_x2 <- gkwreg(y ~ x2, data = models$data, family = "kw")

  expect_warning(result <- anova(fit_x1, fit_x2), "same number of coefficients; no test is computed")
  expect_equal(nrow(result), 2)
  expect_true(is.na(result[2, "Pr(>Chi)"]))
})

test_that("Test 29: Very similar models produce small deviance difference", {
  # Test numerical stability with nearly identical models
  # models <- setup_anova_models()

  # Add tiny predictor effect
  models$data$x_tiny <- rnorm(nrow(models$data), sd = 0.0001)

  fit_base <- gkwreg(y ~ x1, data = models$data, family = "kw")
  fit_tiny <- gkwreg(y ~ x1 + x_tiny, data = models$data, family = "kw")

  result <- anova(fit_base, fit_tiny)

  expect_true(is.finite(result[2, "Deviance"]))
  expect_true(result[2, "Deviance"] >= 0)
})

# =============================================================================
# STATISTICAL VALIDITY TESTS
# =============================================================================

test_that("Test 30: Significant predictor produces small p-value", {
  # Test that truly important predictor is detected
  set.seed(2468)
  n <- 200
  x_important <- rnorm(n)
  alpha <- exp(0.5 + 0.5 * x_important) # Strong effect
  beta <- exp(1.0)
  y <- rkw(n, alpha = alpha, beta = beta)
  data <- data.frame(y = y, x_important = x_important)

  fit0 <- gkwreg(y ~ 1, data = data, family = "kw")
  fit1 <- gkwreg(y ~ x_important, data = data, family = "kw")

  result <- anova(fit0, fit1, test = "Chisq")

  expect_true(result[2, "Pr(>Chi)"] < 0.05)
})

test_that("Test 31: Irrelevant predictor produces large p-value", {
  # Test that noise predictor is not significant
  set.seed(3690)
  n <- 150
  x_noise <- rnorm(n)
  y <- rkw(n, alpha = 2, beta = 2) # No relationship with x
  data <- data.frame(y = y, x_noise = x_noise)

  fit0 <- gkwreg(y ~ 1, data = data, family = "kw")
  fit1 <- gkwreg(y ~ x_noise, data = data, family = "kw")

  result <- anova(fit0, fit1, test = "Chisq")

  expect_true(result[2, "Pr(>Chi)"] > 0.10)
})

test_that("Test 32: Deviance decreases with model complexity", {
  # Test that more complex models have lower (more negative) deviance
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2, models$fit3)

  # Residual deviance should decrease (or stay same) with complexity
  expect_true(all(diff(result$`Resid. Dev`) <= 0))
})

test_that("Test 33: Sequential tests all have correct df", {
  # Test degrees of freedom in sequential comparisons
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2)

  df_changes <- result$Df[!is.na(result$Df)]
  expect_true(all(df_changes != 0))
})

# =============================================================================
# REAL DATA EXAMPLES
# =============================================================================

test_that("Test 34: GasolineYield dataset produces valid anova", {
  # Test with real dataset from betareg package
  data(GasolineYield)

  fit1 <- gkwreg(yield ~ 1, data = GasolineYield, family = "kw")
  fit2 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")

  result <- anova(fit1, fit2, test = "Chisq")

  expect_s3_class(result, "anova.gkwreg")
  expect_equal(nrow(result), 2)
  expect_true(all(is.finite(result$`Resid. Dev`)))
})

# =============================================================================
# MULTIPLE MODEL COMPARISONS
# =============================================================================

test_that("Test 35: Four nested models compared correctly", {
  # Test with four models in sequence
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2, models$fit3)

  expect_equal(nrow(result), 4)
  expect_equal(sum(!is.na(result$Df)), 3) # Three pairwise comparisons
})

test_that("Test 36: All pairwise comparisons have positive LRT", {
  # Test that each step improves fit
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2, test = "Chisq")

  deviance_changes <- result$Deviance[!is.na(result$Deviance)]
  expect_true(all(deviance_changes >= 0))
})

# =============================================================================
# PRINT AND DISPLAY TESTS
# =============================================================================

test_that("Test 37: Print method works without error", {
  # Test that anova object can be printed
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1)

  expect_output(print(result), regexp = "Resid")
})

test_that("Test 38: Summary statistics are all finite", {
  # Test numerical validity of all output
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, models$fit2)

  numeric_cols <- sapply(result, is.numeric)
  numeric_data <- as.matrix(result[, numeric_cols])

  expect_true(all(is.finite(numeric_data[!is.na(numeric_data)])))
})

# =============================================================================
# COMPARISON WITH EXTERNAL FUNCTIONS
# =============================================================================

test_that("Test 39: Results consistent with manual LRT calculation", {
  # Test that anova results match manual likelihood ratio test
  # models <- setup_anova_models()

  result <- anova(models$fit0, models$fit1, test = "Chisq")

  # Manual calculation
  ll0 <- as.numeric(logLik(models$fit0))
  ll1 <- as.numeric(logLik(models$fit1))
  manual_lrt <- 2 * (ll1 - ll0)
  df_diff <- models$fit1$npar - models$fit0$npar
  manual_pval <- pchisq(manual_lrt, df = df_diff, lower.tail = FALSE)

  expect_equal(result[2, "Deviance"], manual_lrt, tolerance = 1e-6)
  expect_equal(result[2, "Pr(>Chi)"], manual_pval, tolerance = 1e-8)
})

# =============================================================================
# SPECIAL CASES WITH DIFFERENT LINK FUNCTIONS
# =============================================================================

test_that("Test 40: Models that differ only in a link give no test", {
  fit_log <- gkwreg(y ~ x1,
    data = models$data, family = "kw",
    link = "log"
  )
  fit_logit <- gkwreg(y ~ x1,
    data = models$data, family = "kw",
    link = list(alpha = "logit", beta = "log")
  )

  expect_warning(result <- anova(fit_log, fit_logit), "same number of coefficients; no test is computed")
  expect_true(is.na(result[2, "Deviance"]))
})

test_that("Test 41: Same family, different complexity levels", {
  # Test systematic comparison within same family
  # models <- setup_anova_models()

  beta0 <- gkwreg(y ~ 1, data = models$data, family = "beta")
  beta1 <- gkwreg(y ~ x1, data = models$data, family = "beta")
  beta2 <- gkwreg(y ~ x1 + x2, data = models$data, family = "beta")

  result <- anova(beta0, beta1, beta2, test = "Chisq")

  expect_equal(nrow(result), 3)
  expect_true(all(result$`Resid. Dev`[1] >= result$`Resid. Dev`[3]))
})

# =============================================================================
# NEGATIVE TESTS (Expected Failures)
# =============================================================================

test_that("Test 42: Non-gkwreg object produces error", {
  # Test that function requires gkwreg objects
  # models <- setup_anova_models()

  fake_model <- list(loglik = -100, npar = 3)

  expect_error(
    anova(models$fit0, fake_model),
    regexp = "gkwreg|class"
  )
})

test_that("Test 43: Empty model list handled gracefully", {
  # Test edge case of no models
  expect_error(
    anova(),
    regexp = ".*"
  )
})

# =============================================================================
# SAME RESPONSE AND NESTING
# =============================================================================

test_that("Models with different numbers of observations are an error", {
  fit_all <- gkwreg(y ~ x1, data = models$data, family = "kw")
  fit_sub <- gkwreg(y ~ 1, data = models$data[-1, ], family = "kw")

  expect_error(anova(fit_sub, fit_all), "same number of observations")
  expect_error(lrtest(fit_sub, fit_all), "same number of observations")
})

test_that("Models with different response values are an error", {
  other <- models$data
  other$y <- rev(other$y)
  fit_other <- gkwreg(y ~ 1, data = other, family = "kw")

  expect_error(anova(fit_other, models$fit1), "same response values")
  expect_error(lrtest(fit_other, models$fit1), "same response values")

  # A response that differs in one value by one unit in the last place
  fit_shift <- models$fit0
  fit_shift$y[1] <- fit_shift$y[1] * (1 + .Machine$double.eps)
  expect_error(anova(fit_shift, models$fit1), "same response values")
})

test_that("The response check uses the model frame when y is not stored", {
  fit_frame <- gkwreg(y ~ 1, data = models$data, family = "kw", y = FALSE)
  expect_no_warning(result <- anova(fit_frame, models$fit1))
  expect_equal(
    result[2, "Deviance"],
    2 * (models$fit1$loglik - fit_frame$loglik)
  )

  other <- models$data
  other$y <- rev(other$y)
  fit_other <- gkwreg(y ~ 1, data = other, family = "kw", y = FALSE)
  expect_error(anova(fit_other, models$fit1), "same response values")
})

test_that("Nested families are compared without warning", {
  d <- models$data
  fits <- lapply(
    c(kw = "kw", ekw = "ekw", beta = "beta", mc = "mc"),
    function(fam) gkwreg(y ~ x1, data = d, family = fam)
  )

  expect_no_warning(a <- anova(fits$kw, fits$ekw))
  expect_equal(a[2, "Df"], 1)
  expect_equal(a[2, "Deviance"], max(2 * (fits$ekw$loglik - fits$kw$loglik), 0))
  expect_equal(
    a[2, "Pr(>Chi)"],
    pchisq(a[2, "Deviance"], df = 1, lower.tail = FALSE)
  )

  expect_no_warning(b <- anova(fits$beta, fits$mc))
  expect_equal(b[2, "Df"], 1)
  expect_false(is.na(b[2, "Pr(>Chi)"]))
})

test_that("The family nesting follows the modeled parameters", {
  # Objects with the components the nesting rule reads
  mock <- function(family) {
    info <- gkwreg:::.get_family_param_info(family)
    tt <- terms(~1)
    structure(list(
      family = family, param_names = info$names, fixed_params = info$fixed,
      link = setNames(as.list(rep("log", length(info$names))), info$names),
      link_scale = setNames(as.list(rep(NA_real_, length(info$names))), info$names),
      terms = setNames(rep(list(tt), length(info$names)), info$names)
    ), class = "gkwreg")
  }
  nested <- function(small, large) {
    is.null(gkwreg:::.gkw_not_nested(mock(small), mock(large)))
  }

  expect_true(nested("kw", "ekw"))
  expect_true(nested("ekw", "kkw"))
  expect_true(nested("kkw", "gkw"))
  expect_true(nested("kw", "bkw"))
  expect_true(nested("bkw", "gkw"))
  expect_true(nested("beta", "mc"))
  expect_true(nested("beta", "bkw"))
  expect_true(nested("mc", "gkw"))

  expect_false(nested("kw", "beta"))
  expect_false(nested("kw", "mc"))
  expect_false(nested("ekw", "bkw"))
  expect_false(nested("mc", "bkw"))
  expect_false(nested("mc", "kkw"))
  expect_false(nested("beta", "kkw"))
})

test_that("Families that are not nested give a warning and no p-value", {
  d <- models$data
  fit_kw <- gkwreg(y ~ x1, data = d, family = "kw")
  fit_mc <- gkwreg(y ~ x1, data = d, family = "mc")

  expect_warning(a <- anova(fit_kw, fit_mc), "not nested \\(family 'kw'")
  expect_equal(a[2, "Df"], 1)
  expect_equal(a[2, "Deviance"], 2 * (fit_mc$loglik - fit_kw$loglik))
  expect_true(is.na(a[2, "Pr(>Chi)"]))

  expect_warning(h <- lrtest(fit_kw, fit_mc), "not nested")
  expect_true(is.na(h$p.value))
})

test_that("Linear predictors that are not contained give a warning", {
  d <- models$data
  fit_small <- gkwreg(y ~ x3, data = d, family = "kw")
  fit_large <- gkwreg(y ~ x1 + x2, data = d, family = "kw")

  expect_warning(a <- anova(fit_small, fit_large), "linear predictor of alpha")
  expect_true(is.na(a[2, "Pr(>Chi)"]))

  # Without model frames the term labels decide
  fit_small0 <- gkwreg(y ~ x3, data = d, family = "kw", model = FALSE)
  fit_large0 <- gkwreg(y ~ x1 + x2, data = d, family = "kw", model = FALSE)
  expect_warning(anova(fit_small0, fit_large0), "linear predictor of alpha")
  fit_nested0 <- gkwreg(y ~ x1, data = d, family = "kw", model = FALSE)
  expect_no_warning(anova(fit_nested0, fit_large0))
})

test_that("Equal column spaces under different term labels are nested", {
  d <- models$data
  fit_small <- gkwreg(y ~ x1, data = d, family = "kw")
  fit_large <- gkwreg(y ~ poly(x1, 2), data = d, family = "kw")

  expect_no_warning(a <- anova(fit_small, fit_large))
  expect_false(is.na(a[2, "Pr(>Chi)"]))
})

test_that("Different links of a shared parameter give a warning", {
  d <- models$data
  fit_log <- gkwreg(y ~ 1, data = d, family = "kw")
  fit_logit <- gkwreg(y ~ x1, data = d, family = "kw", link = list(alpha = "logit"))

  expect_warning(a <- anova(fit_log, fit_logit), "link of alpha differs")
  expect_true(is.na(a[2, "Pr(>Chi)"]))
})

test_that("A decreasing log-likelihood gives a warning and no statistic", {
  # The larger model with a log-likelihood below that of the smaller one
  fit_low <- models$fit1
  fit_low$loglik <- models$fit0$loglik - 1e-3

  expect_warning(a <- anova(models$fit0, fit_low), "did not reach its maximum")
  expect_true(is.na(a[2, "Deviance"]))
  expect_true(is.na(a[2, "Pr(>Chi)"]))

  expect_warning(h <- lrtest(models$fit0, fit_low), "did not reach its maximum")
  expect_true(is.na(h$statistic))
  expect_true(is.na(h$p.value))
})

test_that("A decrease within the tolerance gives a statistic of zero", {
  fit_low <- models$fit1
  fit_low$loglik <- models$fit0$loglik - 1e-7

  expect_no_warning(a <- anova(models$fit0, fit_low))
  expect_equal(a[2, "Deviance"], 0)
  expect_equal(a[2, "Pr(>Chi)"], 1)

  expect_no_warning(h <- lrtest(models$fit0, fit_low))
  expect_equal(unname(h$statistic), 0)
  expect_equal(h$p.value, 1)
})

test_that("lrtest agrees with anova and orders the models itself", {
  h <- lrtest(models$fit2, models$fit0)
  a <- anova(models$fit0, models$fit2)

  expect_s3_class(h, "htest")
  expect_equal(unname(h$statistic), a[2, "Deviance"])
  expect_equal(unname(h$parameter), a[2, "Df"])
  expect_equal(h$p.value, a[2, "Pr(>Chi)"])
  expect_equal(h$data.name, "models$fit0 vs models$fit2")

  expect_warning(h0 <- lrtest(models$fit1, models$fit1), "same number of coefficients; no test is computed")
  expect_true(is.na(h0$statistic))
})

test_that("logLik, AIC, BIC and nobs count coefficients and observations", {
  fit <- models$fit2
  ll <- logLik(fit)
  n <- nrow(models$data)
  p <- length(coef(fit))

  expect_equal(attr(ll, "df"), p)
  expect_equal(attr(ll, "nobs"), n)
  expect_equal(nobs(fit), n)
  expect_equal(AIC(fit), -2 * as.numeric(ll) + 2 * p)
  expect_equal(AIC(fit, k = 3), -2 * as.numeric(ll) + 3 * p)
  expect_equal(BIC(fit), -2 * as.numeric(ll) + log(n) * p)

  tab <- AIC(models$fit0, fit)
  expect_equal(tab$df, c(length(coef(models$fit0)), p))
  expect_equal(tab$AIC, c(AIC(models$fit0), AIC(fit)))
})

test_that("The heading names the formula and the family of each model", {
  d <- models$data
  fit_kw <- gkwreg(y ~ x1, data = d, family = "kw")
  fit_ekw <- gkwreg(y ~ x1, data = d, family = "ekw")

  expect_identical(
    attr(anova(fit_kw, fit_ekw), "heading"),
    c(
      "Analysis of Deviance Table\n",
      "Model 1: y ~ x1, family = \"kw\"",
      "Model 2: y ~ x1, family = \"ekw\""
    )
  )
  expect_identical(
    attr(anova(models$fit0, models$fit2), "heading")[-1],
    c("Model 1: y ~ 1, family = \"kw\"", "Model 2: y ~ x1 + x2, family = \"kw\"")
  )
  expect_output(print(anova(fit_kw, fit_ekw)), "Model 2: y ~ x1, family = \"ekw\"", fixed = TRUE)
})
