# Search for a better maximum in kw, beta, ekw and mc fits

# Response with two covariates; the log-likelihood of kw and ekw has several
# local maxima at these seeds
search_data <- function(seed, n, precision) {
  set.seed(seed)
  x <- rnorm(n)
  z <- rnorm(n)
  mu <- plogis(0.5 * as.numeric(scale(x)) + 0.3 * as.numeric(scale(z)))
  data.frame(y = rbeta(n, mu * precision, (1 - mu) * precision), x, z)
}

# The fit from zero only, as a list with the TMB object and the designs
search_parts <- function(data, family, link = "log") {
  modeled <- .get_family_param_info(family)$names
  X <- list(
    stats::model.matrix(~ x + z, data), stats::model.matrix(~x, data),
    matrix(1, nrow(data), 1L)
  )[seq_along(modeled)]
  names(X) <- modeled
  links <- stats::setNames(as.list(rep(link, length(modeled))), modeled)
  scales <- stats::setNames(as.list(rep(10, length(modeled))), modeled)
  obj <- .gkw_tmb_object(family, X, data$y, links, scales)
  list(
    obj = obj, family = family, X = X, y = data$y, link = links,
    link_scale = scales, control = gkw_control()
  )
}

test_that("a fit that stops at a lower local maximum is improved", {
  cases <- list(list(5043, 200, 5000, "kw"), list(5267, 200, 5000, "ekw"))
  for (case in cases) {
    d <- search_data(case[[1L]], case[[2L]], case[[3L]])
    parts <- search_parts(d, case[[4L]])
    zero <- suppressWarnings(do.call(.gkw_fit, parts))
    fit <- gkwreg(y ~ x + z | x, data = d, family = case[[4L]])
    expect_gt(fit$loglik, -zero$objective + 1)
    expect_true(fit$convergence)
    expect_true(all(is.finite(fit$se)))
    # The estimates are those of the TMB objective
    expect_equal(fit$loglik, -fit$tmb_object$fn(coef(fit)), tolerance = 1e-12)
    expect_lt(max(abs(fit$tmb_object$gr(coef(fit)) * fit$se)), 1e-2)
  }
})

test_that("a fit at the best maximum is not changed", {
  d <- search_data(1, 100, 10)
  for (family in c("kw", "beta", "ekw", "mc")) {
    parts <- search_parts(d, family)
    fit <- do.call(.gkw_fit, parts)
    expect_identical(do.call(.gkw_improve, c(list(fit), parts)), fit)
  }
})

test_that("the search keeps the fit when it fails", {
  d <- search_data(1, 50, 10)
  parts <- search_parts(d, "kw")
  fit <- do.call(.gkw_fit, parts)
  parts$X$beta <- cbind(parts$X$beta, parts$X$beta[, 2L])
  expect_identical(do.call(.gkw_improve, c(list(fit), parts)), fit)
})

test_that("starting values turn the search off", {
  d <- search_data(5043, 200, 5000)
  parts <- search_parts(d, "kw")
  zero <- do.call(.gkw_optimize, list(parts$obj, parts$obj$par, gkw_control()))
  fit <- suppressWarnings(gkwreg(y ~ x + z | x,
    data = d, family = "kw",
    control = gkw_control(start = list(alpha = c(0, 0, 0)))
  ))
  expect_equal(fit$loglik, -zero$objective, tolerance = 1e-12)
})

test_that("a confirmed maximum counts as converged", {
  d <- search_data(1, 100, 10)
  parts <- search_parts(d, "beta")
  fit <- do.call(.gkw_fit, parts)
  stopped <- fit
  stopped$convergence <- FALSE
  stopped$message <- "false convergence (8)"
  out <- do.call(.gkw_improve, c(list(stopped), parts))
  expect_true(out$convergence)
  expect_identical(out$message, "false convergence (8); maximum confirmed")
  expect_identical(out$coefficients, fit$coefficients)
  # A point that is not a maximum does not, and a better fit replaces it
  away <- stopped
  away$coefficients <- away$coefficients + 1e-3
  away$objective <- parts$obj$fn(away$coefficients)
  expect_false(do.call(.gkw_improve, c(list(away), parts))$convergence)
})

test_that("orthonormal designs keep the linear predictors", {
  set.seed(1)
  X <- list(
    alpha = cbind(1, 1000 + 200 * rnorm(40)),
    beta = cbind(1, rnorm(40), rexp(40))
  )
  o <- .gkw_orthonormal(X)
  b <- c(0.5, 0.002, -1, 0.3, 0.1)
  expect_equal(o$to_x(o$to_z(b)), b, tolerance = 1e-10)
  expect_equal(
    drop(o$Z$alpha %*% o$to_z(b)[1:2]), drop(X$alpha %*% b[1:2]),
    tolerance = 1e-12
  )
  expect_equal(crossprod(o$Z$beta) / 40, diag(3), tolerance = 1e-12)
})

test_that("a small iteration limit turns the search off", {
  d <- search_data(5043, 200, 5000)
  fit <- suppressWarnings(gkwreg(y ~ x + z | x,
    data = d, family = "kw", control = gkw_control(maxit = 2)
  ))
  expect_false(fit$convergence)
  expect_identical(fit$iterations, 2L)
})

test_that("a bounded link fit is improved", {
  parts <- search_parts(search_data(82, 30, 200), "kw", "probit")
  parts$link_scale[] <- list(1000)
  parts$obj <- do.call(
    .gkw_tmb_object, parts[c("family", "X", "y", "link", "link_scale")]
  )
  fit <- suppressWarnings(do.call(.gkw_fit, parts))
  out <- do.call(.gkw_improve, c(list(fit), parts))
  expect_lt(out$objective, fit$objective - 0.05)
})

test_that("a solution where the log-likelihood is flat is not used", {
  parts <- search_parts(search_data(12, 15, 2), "ekw")
  fit <- suppressWarnings(do.call(.gkw_fit, parts))
  design <- .gkw_orthonormal(parts$X)
  solutions <- .gkw_search(
    "ekw", design$Z, parts$y, parts$link, parts$link_scale, 150L
  )
  # The best solution is higher by more than 1, at a limit
  expect_lt(solutions[[1L]]$objective, fit$objective - 1)
  expect_false(solutions[[1L]]$regular)
  expect_identical(do.call(.gkw_improve, c(list(fit), parts)), fit)
})

test_that("a better solution without standard errors is not used", {
  fit <- gkwreg(y ~ x + z | x,
    data = search_data(42, 30, 2), family = "beta", link = "probit",
    link_scale = 100
  )
  expect_true(all(is.finite(fit$se)))
})

test_that("a new run that is not better leaves the fit and the TMB object", {
  d <- search_data(5043, 200, 5000)
  parts <- search_parts(d, "kw")
  fit <- do.call(.gkw_fit, parts)
  states <- c("last.par", "last.par.best", "value.best")
  before <- mget(states, parts$obj$env)
  optimize <- .gkw_optimize
  bad <- list(
    failure = function(obj, start, control) stop("no"),
    elsewhere = function(obj, start, control) optimize(obj, 0 * start, control),
    stopped = function(obj, start, control) {
      b <- start + 1e-4
      list(
        coefficients = b, objective = obj$fn(b), convergence = TRUE,
        message = ""
      )
    },
    nonfinite = function(obj, start, control) {
      list(
        coefficients = start, objective = NaN, convergence = TRUE,
        message = ""
      )
    }
  )
  for (run in bad) {
    local_mocked_bindings(.gkw_optimize = run)
    expect_identical(do.call(.gkw_improve, c(list(fit), parts)), fit)
    expect_identical(mget(states, parts$obj$env), before)
  }
})

test_that("a point next to a limit of the parameter space is not confirmed", {
  # Without a y near 0 for group b, its delta tends to 0
  k <- 20
  n <- 10000
  set.seed(n + k)
  d <- data.frame(
    y = c(qbeta(ppoints(k), 2, 0.8), rbeta(n - k, 2, 3)),
    g = factor(rep(c("b", "a"), c(k, n - k)), levels = c("a", "b"))
  )
  X <- stats::model.matrix(~g, d)
  X <- list(gamma = X, delta = X)
  link <- list(gamma = "log", delta = "log")
  design <- .gkw_orthonormal(X)
  nll <- .gkw_closed_form("beta", design$Z, d$y, link, list())
  fit <- suppressWarnings(gkwreg(y ~ g | g,
    data = d, family = "beta", control = gkw_control(reltol = 1e-14)
  ))
  expect_lt(coef(fit)[["delta:gb"]], -10)
  expect_false(.gkw_is_regular(nll, design$Z, design$to_z(unname(coef(fit)))))
  expect_false(grepl("maximum confirmed", fit$message))
})

test_that("standard errors are not lost, and not required if there are none", {
  parts <- search_parts(search_data(5043, 200, 5000), "kw")
  fit <- do.call(.gkw_fit, parts)
  hessian <- parts$obj$he
  # No Hessian at the new solution only
  parts$obj$he <- function(b) {
    if (identical(b, fit$coefficients)) hessian(b) else matrix(NaN, 5L, 5L)
  }
  expect_identical(do.call(.gkw_improve, c(list(fit), parts)), fit)
  # No Hessian at either solution
  parts$obj$he <- function(b) matrix(NaN, 5L, 5L)
  improved <- do.call(.gkw_improve, c(list(fit), parts))
  expect_lt(improved$objective, fit$objective - 1)
})
