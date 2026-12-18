# Skip on CRAN to reduce check time
skip_on_cran()

library(testthat)
library(gkwreg)
library(gkwdist)

# Simulated Kumaraswamy and beta responses with covariates in both parts
control_test_data <- function() {
  set.seed(2203)
  n <- 200
  x1 <- rnorm(n)
  x2 <- runif(n, -1, 1)
  data.frame(
    x1 = x1, x2 = x2,
    y_kw = rkw(n, alpha = exp(0.5 + 0.3 * x1), beta = exp(1 - 0.2 * x2)),
    y_beta = rbeta(n, exp(0.8 + 0.4 * x1), exp(1.2 - 0.3 * x2))
  )
}

# =============================================================================
# Control object
# =============================================================================

test_that("gkw_control() has exactly the documented arguments", {
  expect_identical(
    names(formals(gkw_control)),
    c("method", "start", "hessian", "maxit", "reltol", "trace", "silent")
  )
})

test_that("the control object stores the validated arguments and nothing else", {
  ctrl <- gkw_control()

  expect_s3_class(ctrl, "gkw_control")
  expect_named(ctrl, names(formals(gkw_control)))
  expect_identical(ctrl$method, "nlminb")
  expect_null(ctrl$start)
  expect_true(ctrl$hessian)
  expect_identical(ctrl$maxit, 500L)
  expect_identical(ctrl$reltol, 1e-10)
  expect_identical(ctrl$trace, 0L)
  expect_true(ctrl$silent)
})

test_that("unknown arguments are an error", {
  expect_error(gkw_control(foo = 1), "unused argument")
  for (arg in c(
    "fixed", "abstol", "fnscale", "parscale", "ndeps", "eval.max",
    "iter.max", "rel.tol", "x.tol", "factr", "REPORT"
  )) {
    expect_error(do.call(gkw_control, stats::setNames(list(1), arg)),
      "unused argument",
      info = arg
    )
  }
})

test_that("only nlminb and BFGS are accepted as methods", {
  expect_identical(gkw_control(method = "nlminb")$method, "nlminb")
  expect_identical(gkw_control(method = "BFGS")$method, "BFGS")

  for (m in c("Nelder-Mead", "CG", "SANN", "L-BFGS-B", "bfgs", "")) {
    expect_error(gkw_control(method = m), "\"nlminb\" or \"BFGS\"", info = m)
  }
  expect_error(gkw_control(method = c("nlminb", "BFGS")), "\"nlminb\" or \"BFGS\"")
  expect_error(gkw_control(method = 1), "\"nlminb\" or \"BFGS\"")
})

test_that("maxit is validated", {
  expect_identical(gkw_control(maxit = 100)$maxit, 100L)
  expect_error(gkw_control(maxit = -10), "must be a single positive integer")
  expect_error(gkw_control(maxit = 0), "must be a single positive integer")
  expect_error(gkw_control(maxit = 10.5), "must be a single positive integer")
  expect_error(gkw_control(maxit = c(10, 20)), "must be a single positive integer")
  expect_error(gkw_control(maxit = "100"), "must be a single positive integer")
  expect_error(gkw_control(maxit = NA_real_), "must be a single positive integer")
  expect_error(gkw_control(maxit = Inf), "must be a single positive integer")
  expect_error(gkw_control(maxit = 1e10), "must be a single positive integer")
  expect_identical(
    gkw_control(maxit = .Machine$integer.max)$maxit, .Machine$integer.max
  )
})

test_that("reltol is validated", {
  msg <- "must be a single number above .Machine\\$double.eps and at most 0.1"
  expect_identical(gkw_control(reltol = 1e-8)$reltol, 1e-8)
  expect_identical(gkw_control(reltol = 0.1)$reltol, 0.1)
  expect_error(gkw_control(reltol = 0), msg)
  expect_error(gkw_control(reltol = .Machine$double.eps), msg)
  expect_error(gkw_control(reltol = 0.11), msg)
  expect_error(gkw_control(reltol = -1e-8), msg)
  expect_error(gkw_control(reltol = "1e-8"), msg)
  expect_error(gkw_control(reltol = c(1e-8, 1e-6)), msg)
  expect_error(gkw_control(reltol = NA_real_), msg)
})

test_that("trace is validated", {
  expect_identical(gkw_control(trace = 2)$trace, 2L)
  expect_error(gkw_control(trace = -1), "must be a single non-negative integer")
  expect_error(gkw_control(trace = 1.5), "must be a single non-negative integer")
  expect_error(gkw_control(trace = "1"), "must be a single non-negative integer")
})

test_that("hessian and silent are validated", {
  expect_false(gkw_control(hessian = FALSE)$hessian)
  expect_false(gkw_control(silent = FALSE)$silent)
  expect_error(gkw_control(hessian = 1), "must be a single logical value")
  expect_error(gkw_control(hessian = "TRUE"), "must be a single logical value")
  expect_error(gkw_control(hessian = NA), "must be a single logical value")
  expect_error(gkw_control(silent = c(TRUE, FALSE)), "must be a single logical value")
  expect_error(gkw_control(silent = NA), "must be a single logical value")
})

test_that("start is validated", {
  start <- list(alpha = c(0.5, 0.2), beta = 1)
  expect_identical(gkw_control(start = start)$start, start)
  expect_error(gkw_control(start = c(1, 2, 3)), "must be NULL or a named list")
  expect_error(gkw_control(start = list(1, 2)), "must be a named list")
  expect_error(gkw_control(start = list(alpha = 1, 2)), "must be a named list")
  expect_error(
    gkw_control(start = list(alpha = 1, alpha = 2)),
    "must name each parameter once"
  )
})

test_that("print shows the settings in use", {
  out <- capture.output(print(gkw_control(method = "BFGS", maxit = 77, reltol = 1e-6)))
  expect_match(out, "Method: +BFGS", all = FALSE)
  expect_match(out, "Max iterations: +77", all = FALSE)
  expect_match(out, "Relative tolerance: *1e-06", all = FALSE)
  expect_no_match(out, "Trace level")
  expect_no_match(out, "Starting values")

  out <- capture.output(print(gkw_control(
    silent = FALSE, trace = 3, start = list(alpha = 1)
  )))
  expect_match(out, "Trace level: +3", all = FALSE)
  expect_match(out, "Custom values provided for: alpha", all = FALSE)
})

# =============================================================================
# Optimizer paths
# =============================================================================

test_that("BFGS and nlminb reach the same maximum (kw and beta)", {
  data <- control_test_data()
  formulas <- list(kw = y_kw ~ x1 | x2, beta = y_beta ~ x1 | x2)

  for (fam in names(formulas)) {
    fit_nlminb <- gkwreg(formulas[[fam]], data = data, family = fam)
    fit_bfgs <- gkwreg(formulas[[fam]],
      data = data, family = fam,
      control = gkw_control(method = "BFGS")
    )

    expect_true(fit_nlminb$convergence, info = fam)
    expect_true(fit_bfgs$convergence, info = fam)
    expect_identical(fit_bfgs$method, "BFGS")
    expect_lt(abs(fit_bfgs$loglik - fit_nlminb$loglik), 1e-6)
    expect_equal(coef(fit_bfgs), coef(fit_nlminb), tolerance = 1e-4)
    expect_equal(fit_bfgs$se, fit_nlminb$se, tolerance = 1e-3)

    # The maximum is a stationary point of the log-likelihood
    expect_lt(max(abs(fit_bfgs$tmb_object$gr(coef(fit_bfgs)))), 1e-2)
  }
})

test_that("maxit = 1 stops either optimizer after one iteration with a warning", {
  data <- control_test_data()
  full <- gkwreg(y_kw ~ x1 | x2, data = data, family = "kw")

  expect_warning(
    fit_nlminb <- gkwreg(y_kw ~ x1 | x2,
      data = data, family = "kw",
      control = gkw_control(maxit = 1, hessian = FALSE)
    ),
    "Optimizer did not converge"
  )
  expect_false(fit_nlminb$convergence)
  expect_identical(fit_nlminb$iterations, 1L)
  expect_match(fit_nlminb$message, "iteration limit")
  expect_lt(fit_nlminb$loglik, full$loglik - 1)

  expect_warning(
    fit_bfgs <- gkwreg(y_kw ~ x1 | x2,
      data = data, family = "kw",
      control = gkw_control(method = "BFGS", maxit = 1, hessian = FALSE)
    ),
    "Optimizer did not converge"
  )
  expect_false(fit_bfgs$convergence)
  expect_match(fit_bfgs$message, "iteration limit")
  # One BFGS iteration: the initial gradient and the gradient after the step
  expect_identical(fit_bfgs$evaluations[["gradient"]], 2L)
  expect_lt(fit_bfgs$loglik, full$loglik - 1)
})

test_that("every gkw_control() argument changes the fit or its output", {
  data <- control_test_data()
  fit_call <- function(...) {
    gkwreg(y_kw ~ x1 | x2, data = data, family = "kw", control = gkw_control(...))
  }
  base <- fit_call()

  # method: a different optimizer and evaluation count
  fit_method <- fit_call(method = "BFGS")
  expect_identical(fit_method$method, "BFGS")
  expect_true(is.na(fit_method$iterations))
  expect_false(identical(fit_method$evaluations, base$evaluations))

  # start: starting at the estimates needs fewer iterations
  cf <- coef(base)
  fit_start <- fit_call(start = list(
    alpha = unname(cf[grepl("^alpha:", names(cf))]),
    beta = unname(cf[grepl("^beta:", names(cf))])
  ))
  expect_lt(fit_start$iterations, base$iterations)
  expect_equal(fit_start$loglik, base$loglik, tolerance = 1e-8)

  # hessian: no standard errors
  fit_hessian <- fit_call(hessian = FALSE)
  expect_null(fit_hessian$se)
  expect_null(fit_hessian$vcov)
  expect_false(is.null(base$se))

  # maxit: fewer iterations and a lower log-likelihood
  fit_maxit <- suppressWarnings(fit_call(maxit = 3))
  expect_identical(fit_maxit$iterations, 3L)
  expect_lt(fit_maxit$loglik, base$loglik)

  # reltol: a loose tolerance stops earlier, for both optimizers
  fit_reltol <- fit_call(reltol = 1e-2)
  expect_lt(fit_reltol$iterations, base$iterations)
  expect_lt(fit_reltol$loglik, base$loglik)
  fit_reltol_bfgs <- fit_call(method = "BFGS", reltol = 1e-2)
  expect_lt(
    fit_reltol_bfgs$evaluations[["gradient"]],
    fit_method$evaluations[["gradient"]]
  )

  # silent: progress messages
  expect_silent(fit_call())
  expect_message(
    capture.output(fit_call(silent = FALSE)),
    "Optimizing with nlminb"
  )

  # trace: optimizer progress lines, only when not silent
  trace_lines <- function(...) {
    out <- suppressMessages(capture.output(fit_call(...)))
    sum(grepl("^ *[0-9]+: ", out))
  }
  expect_gt(trace_lines(silent = FALSE, trace = 1), 0)
  expect_identical(trace_lines(silent = FALSE, trace = 0), 0L)
  expect_identical(trace_lines(silent = TRUE, trace = 1), 0L)
  out_bfgs <- suppressMessages(capture.output(
    fit_call(method = "BFGS", silent = FALSE, trace = 1)
  ))
  expect_match(out_bfgs, "^final +value", all = FALSE)
})

# =============================================================================
# gkwreg() interface
# =============================================================================

test_that("gkwreg() rejects arguments it does not have", {
  data <- control_test_data()
  w <- rep(1, nrow(data))

  expect_error(
    gkwreg(y_kw ~ x1, data = data, family = "kw", weights = w),
    "unused argument"
  )
  expect_error(
    gkwreg(y_kw ~ x1, data = data, family = "kw", offset = w),
    "unused argument"
  )
  expect_error(
    gkwreg(y_kw ~ x1, data = data, family = "kw", method = "BFGS"),
    "unused argument"
  )
  expect_error(
    gkwreg(y_kw ~ x1, data = data, family = "kw", hessian = FALSE),
    "unused argument"
  )
  expect_false("..." %in% names(formals(gkwreg)))
})

test_that("control must come from gkw_control()", {
  data <- control_test_data()

  expect_error(
    gkwreg(y_kw ~ x1, data = data, family = "kw", control = list(maxit = 10)),
    "must be an object from gkw_control"
  )
})

test_that("starting values that do not fit the model are an error", {
  data <- control_test_data()
  fit_start <- function(start, family = "kw") {
    gkwreg(y_kw ~ x1,
      data = data, family = family,
      control = gkw_control(start = start)
    )
  }

  # A name that is not a modeled parameter of the family
  expect_error(
    fit_start(list(alfa = c(0, 0))),
    "'start' names 'alfa', which is not a modeled parameter of family 'kw' \\(alpha, beta\\)"
  )
  expect_error(
    fit_start(list(alpha = c(0, 0)), family = "beta"),
    "not a modeled parameter of family 'beta' \\(gamma, delta\\)"
  )

  # Wrong length, non-numeric and non-finite values
  msg <- "'start\\$alpha' must have 2 finite numeric value\\(s\\)"
  expect_error(fit_start(list(alpha = c(0.1, 0.2, 0.3))), msg)
  expect_error(fit_start(list(alpha = 0.1)), msg)
  expect_error(fit_start(list(alpha = c("a", "b"))), msg)
  expect_error(fit_start(list(alpha = c(0.1, NA))), msg)
  expect_error(fit_start(list(alpha = c(0.1, Inf))), msg)
  expect_error(
    fit_start(list(alpha = c(0, 0), beta = c(0, 0))),
    "'start\\$beta' must have 1 finite numeric value\\(s\\)"
  )

  # Valid starting values for one parameter are used
  base <- gkwreg(y_kw ~ x1, data = data, family = "kw")
  fit <- fit_start(list(alpha = unname(coef(base)[1:2])))
  expect_equal(fit$loglik, base$loglik, tolerance = 1e-8)
})
