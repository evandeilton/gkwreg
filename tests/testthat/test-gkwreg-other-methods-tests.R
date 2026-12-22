library(testthat)
library(gkwreg)
data("GasolineYield")

test_that("Basic model update works for simple formulas", {
  # Fit initial model
  m0 <- gkwreg(yield ~ 1, data = GasolineYield, family = "kw")

  # Add predictor
  m1 <- update(m0, . ~ . + temp)
  expect_s3_class(m1, "gkwreg")
  expect_gt(AIC(m0), AIC(m1)) # Better fit expected

  # Remove predictor (back to intercept-only)
  m2 <- update(m1, . ~ . - temp)
  expect_equal(AIC(m0), AIC(m2), tolerance = 1e-6)
})

test_that("Multi-part formula updates work correctly", {
  # Start with two-part model
  m0 <- gkwreg(yield ~ 1 | 1, data = GasolineYield, family = "kw")

  # Add temp to alpha only
  m1 <- update(m0, . ~ . + temp | .)
  expect_s3_class(m1, "gkwreg")

  # Add batch to beta only
  m2 <- update(m1, . ~ . | . + batch)
  expect_s3_class(m2, "gkwreg")

  # Verify both predictors are included appropriately
  expect_true(any(grepl("temp", names(coef(m1)))))
  expect_true(any(grepl("batch", names(coef(m2)))))
})

# Text of the formula of an updated call
updated <- function(fit, ...) {
  new <- update(fit, ..., evaluate = FALSE)$formula
  paste(deparse(new, width.cutoff = 500L), collapse = " ")
}

test_that("update() keeps the environment of the formula", {
  # Variables and a function that exist only here, one with the name of a
  # function of base R
  local({
    y <- GasolineYield$yield
    x <- GasolineYield$temp / 100
    z <- GasolineYield$pressure
    scale <- function(v, ...) v^2
    fit <- gkwreg(y ~ scale(x), family = "kw")
    expect_equal(
      coef(update(fit, . ~ . | z)),
      coef(gkwreg(y ~ scale(x) | z, family = "kw"))
    )
    expect_equal(
      coef(update(fit, . ~ . + z)),
      coef(gkwreg(y ~ scale(x) + z, family = "kw"))
    )
    # The name of a variable that the update itself could use
    i <- 3
    expect_equal(
      logLik(update(fit, . ~ . | I((x - i)^2))),
      logLik(gkwreg(y ~ scale(x) | I((x - i)^2), family = "kw"))
    )
  })
})

test_that("update() uses the environment of the fit, not of the update", {
  shift <- 300
  fit <- gkwreg(yield ~ I(temp - shift), data = GasolineYield, family = "kw")
  change <- local({
    shift <- 0
    . ~ . | I(temp - shift)
  })
  expect_equal(
    coef(update(fit, change)),
    coef(gkwreg(yield ~ I(temp - shift) | I(temp - shift),
      data = GasolineYield, family = "kw"
    ))
  )
})

test_that("update() changes each part of the formula", {
  D <- GasolineYield
  # Only the formulas matter, not the quality of these fits
  suppressWarnings({
    one <- gkwreg(yield ~ temp, data = D, family = "ekw")
    two <- gkwreg(yield ~ temp | pressure, data = D, family = "ekw")
  })

  expect_identical(updated(one, . ~ . + pressure), "yield ~ temp + pressure")
  expect_identical(updated(one, . ~ . | . + temp), "yield ~ temp | temp")
  # A part between others that is not given
  expect_identical(updated(one, . ~ . | . | temp), "yield ~ temp | 1 | temp")
  expect_identical(
    updated(two, . ~ . + pressure), "yield ~ temp + pressure | pressure"
  )
  expect_identical(updated(two, . ~ . - temp | .), "yield ~ 1 | pressure")
  expect_identical(updated(two, . ~ . | 1), "yield ~ temp")
  expect_identical(updated(two, ~ . | . - pressure), "yield ~ temp")
  expect_identical(
    updated(two, . ~ . | 0 + pressure), "yield ~ temp | pressure - 1"
  )
  expect_identical(updated(two, sqrt(.) ~ .), "sqrt(yield) ~ temp | pressure")
  expect_identical(
    updated(two, I(./2) ~ . | .), "I(yield/2) ~ temp | pressure"
  )
  expect_identical(updated(two, .^2 ~ .), "yield^2 ~ temp | pressure")
  expect_identical(updated(two, ". ~ . | temp"), "yield ~ temp | temp")
  expect_identical(updated(two, "sqrt(.) ~ ."), "sqrt(yield) ~ temp | pressure")

  # Every intercept at the end is dropped
  three <- suppressWarnings(update(two, . ~ . | . | temp))
  expect_identical(updated(three, . ~ . | 1 | 1), "yield ~ temp")

  # Formula objects as the update, and the class of the result
  expect_identical(updated(one, formula(two)), "yield ~ temp | pressure")
  expect_identical(
    updated(two, Formula::as.Formula(. ~ . | temp)), "yield ~ temp | temp"
  )
  expect_identical(
    updated(two, Formula::as.Formula(. ~ temp)), "yield ~ temp | pressure"
  )
  call <- update(one, . ~ . | temp, evaluate = FALSE)
  expect_s3_class(call$formula, "Formula")
  call <- update(two, . ~ . | 1, evaluate = FALSE)
  expect_identical(class(call$formula), "formula")
})

test_that("update() works with long formulas and '|' inside a term", {
  D <- GasolineYield
  long <- paste0("a_rather_long_covariate_name_", 1:4)
  D[long] <- lapply(1:4, function(i) sin(i * seq_len(nrow(D))))
  fit <- gkwreg(reformulate(long, "yield"), data = D, family = "kw")
  new <- update(fit, . ~ . + temp | temp)
  expect_identical(
    names(coef(new)),
    c(
      paste0("alpha:", c("(Intercept)", long, "temp")),
      "beta:(Intercept)", "beta:temp"
    )
  )

  fit <- gkwreg(yield ~ I(temp > 400 | pressure > 8), data = D, family = "kw")
  expect_equal(
    logLik(update(fit, . ~ . + temp)),
    logLik(gkwreg(yield ~ I(temp > 400 | pressure > 8) + temp, D, family = "kw"))
  )
  fit <- gkwreg(yield ~ temp, data = D, family = "kw")
  expect_equal(
    logLik(update(fit, . ~ . | I(temp > 400 | pressure > 8))),
    logLik(gkwreg(yield ~ temp | I(temp > 400 | pressure > 8), D, family = "kw"))
  )
})

test_that("update() works when the formula of the fit has '.'", {
  D <- GasolineYield[c("yield", "temp", "pressure", "gravity")]
  fit <- gkwreg(yield ~ ., data = D, family = "kw")
  expect_identical(updated(fit, . ~ . - pressure), "yield ~ temp + gravity")
  fit <- gkwreg(yield ~ . | temp, data = D, family = "kw")
  expect_identical(
    updated(fit, . ~ . - pressure | .), "yield ~ temp + gravity | temp"
  )
  # Each part has its own terms, by the parameters of the family
  fit <- gkwreg(yield ~ temp | . - gravity, data = D, family = "beta")
  expect_identical(
    updated(fit, . ~ . | . - temp), "yield ~ temp | pressure"
  )
  # The former response does not become a covariate
  D$other <- D$yield^2
  fit <- gkwreg(yield ~ . - other, data = D, family = "kw")
  expect_identical(updated(fit, other ~ .), "other ~ temp + pressure + gravity")
})

test_that("AIC() and BIC() name the models of a list", {
  fits <- list(
    gkwreg(yield ~ temp, data = GasolineYield, family = "kw"),
    gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
  )
  first <- fits[[1]]
  for (criterion in list(AIC, BIC)) {
    table <- do.call(criterion, fits)
    expect_identical(rownames(table), c("Model1", "Model2"))
    expect_equal(table[[2]], vapply(fits, criterion, 0))
    expect_identical(
      rownames(criterion(first, fits[[2]])), c("first", "fits[[2]]")
    )
    # A long call gives one name
    table <- criterion(first, gkwreg(yield ~ temp + pressure + gravity + temp10,
      data = GasolineYield, family = "kw", subset = seq_len(32) > 0
    ))
    expect_identical(nrow(table), 2L)
    expect_match(rownames(table)[2], "gravity.*data = GasolineYield.*subset")
  }
})

test_that("summary() checks the confidence level", {
  fit <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
  for (level in list(95, 0, 1, NA_real_, "0.9", c(0.9, 0.95))) {
    expect_error(summary(fit, conf.level = level), "between 0 and 1")
  }
})
