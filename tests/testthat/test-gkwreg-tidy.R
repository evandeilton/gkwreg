# tidy(), glance() and augment(), and the tables of gtsummary built on them.

tidy_data <- function(n = 60, seed = 5) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(n, -1, 1), z = stats::rnorm(n))
  d$g <- factor(rep(c("a", "b", "c"), length.out = n))
  d$y <- gkwdist::rkw(n, exp(0.6 + 0.4 * d$x), exp(1 + 0.3 * d$z))
  d
}

test_that("tidy() has the values of summary() and confint()", {
  skip_if_not_installed("generics")
  fit <- gkwreg(y ~ x * g | x + z, data = tidy_data(), family = "kw")
  table <- unname(as.matrix(coef(summary(fit))))
  out <- generics::tidy(fit, conf.int = TRUE, conf.level = 0.9)
  expect_s3_class(out, c("tbl_df", "tbl", "data.frame"), exact = TRUE)
  expect_named(out, c(
    "component", "term", "estimate", "std.error", "statistic", "p.value",
    "conf.low", "conf.high"
  ))
  expect_identical(out$term, names(coef(fit)))
  expect_identical(out$component, rep(c("alpha", "beta"), c(6L, 3L)))
  expect_equal(unname(as.matrix(as.data.frame(out)[3:6])), table)
  expect_equal(
    unname(as.matrix(as.data.frame(out)[7:8])),
    unname(confint(fit, level = 0.9))
  )
  expect_named(generics::tidy(fit), names(out)[1:6])
})

test_that("tidy() uses the covariance matrix it is given", {
  skip_if_not_installed("generics")
  fit <- gkwreg(y ~ x | z, data = tidy_data(), family = "kw")
  V <- vcov(fit) * c(4, 1, 9, 1) * rep(c(4, 1, 9, 1), each = 4)
  V <- V / 4
  se <- unname(sqrt(diag(V)))
  shuffled <- V[c(3, 1, 4, 2), c(3, 1, 4, 2)]
  one_named <- list(shuffled, shuffled)
  rownames(one_named[[1]]) <- NULL
  colnames(one_named[[2]]) <- NULL
  for (value in c(list(V, shuffled, unname(V), function(m) V), one_named)) {
    out <- generics::tidy(fit, vcov = value, conf.int = TRUE)
    expect_equal(out$std.error, se)
    expect_equal(out$p.value, 2 * stats::pnorm(-abs(out$estimate / se)))
    expect_equal(out$conf.high - out$estimate, stats::qnorm(0.975) * se)
  }
  expect_error(generics::tidy(fit, vcov = V[1:2, 1:2]), "covariance matrix")
  expect_error(generics::tidy(fit, vcov = "HC0"), "covariance matrix")
  wrong <- V
  dimnames(wrong) <- list(letters[1:4], letters[1:4])
  expect_error(generics::tidy(fit, vcov = wrong), "names of 'vcov'")
  wrong <- V
  rownames(wrong) <- rev(rownames(V))
  expect_error(generics::tidy(fit, vcov = wrong), "names of 'vcov'")
})

test_that("tidy() handles the arguments of other packages", {
  skip_if_not_installed("generics")
  fit <- gkwreg(y ~ x | z, data = tidy_data(), family = "kw")
  expect_identical(
    generics::tidy(fit, coef_rename = NULL, exponentiate = FALSE),
    generics::tidy(fit)
  )
  expect_error(generics::tidy(fit, exponentiate = TRUE), "exponentiate")
  expect_error(generics::tidy(fit, conf.level = 95), "conf.level")

  no_hessian <- update(fit, control = gkw_control(hessian = FALSE))
  out <- generics::tidy(no_hessian, conf.int = TRUE)
  expect_equal(out$estimate, unname(coef(fit)))
  expect_true(all(is.na(out[4:8])))
})

test_that("glance() has one row with the statistics of the fit", {
  skip_if_not_installed("generics")
  d <- tidy_data()
  d$w <- rep(c(0, 1, 2), 20)
  fit <- gkwreg(y ~ x | z, data = d, family = "kw", weights = w)
  out <- generics::glance(fit)
  expect_identical(dim(out), c(1L, 6L))
  expect_identical(
    unname(vapply(out, typeof, "")),
    c("double", "double", "double", "integer", "integer", "logical")
  )
  expect_equal(out$logLik, as.numeric(logLik(fit)))
  expect_equal(c(out$AIC, out$BIC), c(AIC(fit), BIC(fit)))
  expect_identical(c(out$nobs, out$df.residual), c(40L, 36L))
  expect_true(out$converged)

  stopped <- suppressWarnings(update(fit, control = gkw_control(maxit = 2)))
  expect_false(generics::glance(stopped)$converged)
})

test_that("augment() of the fit has its fitted values and residuals", {
  skip_if_not_installed("generics")
  d <- tidy_data()
  d$x[4] <- NA
  fit <- gkwreg(y ~ x | z, data = d, family = "kw", subset = z < 1)
  out <- generics::augment(fit, type.residuals = "quantile")
  expect_identical(out$.fitted, as.vector(fitted(fit)))
  expect_identical(out$.resid, residuals(fit, type = "quantile"))
  expect_identical(out$.rownames, rownames(model.frame(fit)))
  expect_false("4" %in% out$.rownames)
  out <- generics::augment(fit, type.predict = "variance")
  expect_identical(out$.fitted, as.vector(predict(fit, type = "variance")))

  expect_error(
    generics::augment(update(fit, model = FALSE)), "give the data"
  )
  expect_error(generics::augment(fit, se_fit = TRUE), "unused argument")
  expect_error(generics::augment(fit, data = d, newdata = d), "not both")
})

test_that("augment() of data follows the rows of the data", {
  skip_if_not_installed("generics")
  d <- tidy_data()
  d$x[4] <- NA
  fit <- gkwreg(y ~ x * g | z, data = d, family = "kw", subset = z < 1)
  shuffled <- d[sample(nrow(d)), ]
  rownames(shuffled) <- NULL
  for (type in c("response", "quantile", "cox-snell", "pearson")) {
    out <- generics::augment(fit, data = shuffled, type.residuals = type)
    expect_identical(nrow(out), nrow(d))
    expect_identical(as.data.frame(out)[names(d)], shuffled)
    # Same values as in the fit, matched by the response
    rows <- match(fit$y, out$y)
    expect_equal(out$.fitted[rows], as.vector(fitted(fit)))
    expect_equal(out$.resid[rows], residuals(fit, type = type))
    expect_identical(is.na(out$.fitted), is.na(shuffled$x))
    expect_identical(is.na(out$.resid), is.na(shuffled$x))
  }

  new <- shuffled[c("x", "z", "g")]
  out <- generics::augment(fit, newdata = new, type.predict = "alpha")
  expect_named(out, c("x", "z", "g", ".fitted"))
  expect_identical(out$.fitted, as.vector(predict(fit, new, type = "alpha")))
  expect_error(generics::augment(fit, data = new), "use 'newdata'")
  # A response of the workspace is not that of the data
  y <- rep(0.5, nrow(new))
  fit <- gkwreg(y ~ x * g | z, data = d, family = "kw")
  expect_error(generics::augment(fit, data = new), "use 'newdata'")
  y <- 0.5
  expect_error(generics::augment(fit, data = new[1, ]), "use 'newdata'")

  # Columns of an earlier call are replaced
  again <- generics::augment(fit, newdata = generics::augment(fit, data = d))
  expect_false(".resid" %in% names(again))
  named <- d
  rownames(named) <- paste0("r", seq_len(nrow(d)))
  named$.rownames <- "old"
  expect_identical(
    generics::augment(fit, data = named)$.rownames, rownames(named)
  )
})

test_that("augment() evaluates a transformed response", {
  skip_if_not_installed("generics")
  fit <- gkwreg(I(food / income) ~ persons,
    data = FoodExpenditure, family = "kw"
  )
  out <- generics::augment(fit, data = FoodExpenditure)
  expect_equal(out$.resid, residuals(fit))

  # A response at the limits has no density
  d <- FoodExpenditure
  d$food[1] <- 0
  out <- generics::augment(fit, data = d, type.residuals = "quantile")
  expect_identical(which(is.na(out$.resid)), 1L)
  out <- generics::augment(fit, data = d)
  expect_equal(out$.resid[1], -fitted(fit)[[1]])

  # A constant of the response can be outside the data
  unit <- 2
  d <- transform(FoodExpenditure, twice = 2 * food / income)
  fit <- gkwreg(I(twice / unit) ~ persons, data = d, family = "kw")
  expect_equal(generics::augment(fit, data = d)$.resid, residuals(fit))

  # but not one of its variables
  income <- rev(FoodExpenditure$income)
  fit <- gkwreg(I(food / income) ~ persons,
    data = FoodExpenditure, family = "kw"
  )
  expect_error(
    generics::augment(fit, data = FoodExpenditure[c("food", "persons")]),
    "does not have the response \\(income\\)"
  )
})

test_that("augment() of data works when a parameter overflows", {
  skip_if_not_installed("generics")
  d <- tidy_data()
  fit <- gkwreg(y ~ 1, data = d, family = "kw")
  fit$coefficients[] <- c(log(1150), 800)
  d$y <- seq(0.4995, 0.5005, length.out = nrow(d))
  out <- generics::augment(fit, data = d, type.residuals = "cox-snell")
  # -log(1 - F(y)) = -beta log(1 - y^alpha), and y^alpha is tiny
  expect_equal(out$.resid, exp(800 + 1150 * log(d$y)), tolerance = 1e-9)
})

# Coefficients of a gtsummary table, in the order of coef()
table_estimates <- function(fit, ...) {
  body <- suppressMessages(
    gtsummary::tbl_regression(fit, intercept = TRUE, ...)
  )$table_body
  rows <- as.data.frame(body[!is.na(body$estimate), ])
  names <- paste(rows$component, rows$term, sep = ":")
  expect_setequal(names, names(coef(fit)))
  rows[match(names(coef(fit)), names), ]
}

test_that("gtsummary tables have every coefficient with its label", {
  skip_if_not_installed("gtsummary")
  skip_if_not_installed("broom.helpers")
  d <- tidy_data()
  # Terms that differ between the parts, an interaction, a factor
  fit <- gkwreg(y ~ g + x | z * g, data = d, family = "kw")
  rows <- table_estimates(fit)
  expect_equal(rows$estimate, unname(coef(fit)))
  expect_equal(rows$std.error, unname(sqrt(diag(vcov(fit)))))
  expect_identical(rows$component, rep(c("alpha", "beta"), c(4L, 6L)))
  expect_identical(rows$label, c(
    "(Intercept)", "b", "c", "x",
    "(Intercept)", "z", "b", "c", "z * b", "z * c"
  ))

  # The reference level once, whatever the other part has
  for (f in list(y ~ g | 0 + x, y ~ 0 + x | g, y ~ g | 0 + x:g)) {
    fit <- suppressWarnings(gkwreg(f, data = d, family = "kw"))
    body <- suppressMessages(gtsummary::tbl_regression(fit))$table_body
    expect_equal(sum(body$reference_row, na.rm = TRUE), 1)
    slopes <- !grepl("(Intercept)", names(coef(fit)), fixed = TRUE)
    expect_equal(sum(!is.na(body$estimate)), sum(slopes))
  }

  # Characters, logicals and names that need backticks
  d$text <- rep(c("u", "v"), each = 30)
  d$flag <- d$z > 0
  d$`my var` <- d$x
  fit <- gkwreg(y ~ text + `my var` | flag, data = d, family = "kw")
  rows <- table_estimates(fit)
  expect_identical(
    rows$label, c("(Intercept)", "v", "my var", "(Intercept)", "TRUE")
  )
  expect_identical(rows$var_type, c(
    "intercept", "dichotomous", "continuous", "intercept", "dichotomous"
  ))
  # A tidy_fun with the full names
  expect_equal(
    table_estimates(fit, tidy_fun = function(x, ...) generics::tidy(x, ...)),
    rows
  )

  # A factor with a reference level in one part only
  fit <- gkwreg(y ~ g | 0 + g, data = d, family = "kw")
  rows <- table_estimates(fit)
  expect_equal(rows$estimate, unname(coef(fit)))
  expect_identical(
    rows$label, c("(Intercept)", "gb", "gc", "ga", "gb", "gc")
  )

  selected <- suppressMessages(
    gtsummary::tbl_regression(fit, include = g, label = list(g ~ "Group"))
  )$table_body
  expect_true("Group" %in% selected$label)

  V <- 4 * vcov(fit)
  expect_equal(table_estimates(fit, vcov = V)$std.error, unname(sqrt(diag(V))))
  expect_error(gtsummary::tbl_regression(fit, exponentiate = TRUE), "available")
})
