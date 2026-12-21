# A fit is not below the fits of its nested families

order_families <- c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")

order_data <- function(seed, n, precision) {
  set.seed(seed)
  x <- rnorm(n)
  mu <- plogis(0.5 * x)
  data.frame(y = rbeta(n, mu * precision, (1 - mu) * precision), x)
}

# Arguments of .gkw_finish() without the fit; every parameter in `varying` has
# the covariate
order_parts <- function(data, family, varying = c("alpha", "beta"),
                        control = gkw_control()) {
  modeled <- .get_family_param_info(family)$names
  X <- lapply(stats::setNames(nm = modeled), function(p) {
    if (p %in% varying) cbind(1, data$x) else matrix(1, nrow(data), 1L)
  })
  links <- stats::setNames(as.list(rep("log", length(modeled))), modeled)
  scales <- stats::setNames(as.list(rep(10, length(modeled))), modeled)
  list(
    obj = .gkw_tmb_object(family, X, data$y, links, scales), family = family,
    X = X, y = data$y, link = links, link_scale = scales, control = control
  )
}

# The point with every coefficient at zero, as if the optimizer stopped there
stopped_at_zero <- function(parts) {
  b <- unname(parts$obj$par)
  list(
    coefficients = b, objective = parts$obj$fn(b), convergence = TRUE,
    message = "", iterations = 0L,
    evaluations = c(`function` = 1L, gradient = 1L)
  )
}

tmb_state <- function(obj) {
  mget(c("last.par", "last.par.best", "value.best"), obj$env)
}

test_that("every nested family is covered, directly or through another one", {
  below <- function(f) {
    unique(unlist(lapply(.gkw_order[[f]], function(g) c(g, below(g)))))
  }
  for (large in order_families) {
    nested <- Filter(function(small) {
      a <- .get_family_param_info(small)$names
      b <- .get_family_param_info(large)$names
      length(a) < length(b) && all(a %in% b)
    }, order_families)
    expect_setequal(as.character(below(large)), nested)
  }
})

test_that("a fit below its nested fits is raised to at least their level", {
  d <- order_data(1, 60, 20)
  for (family in names(.gkw_order)) {
    parts <- order_parts(d, family)
    poor <- stopped_at_zero(parts)
    local_mocked_bindings(.gkw_improve = function(fit, ...) fit)
    fits <- new.env()
    final <- new.env()
    fit <- suppressWarnings(do.call(
      .gkw_finish, c(list(poor), parts, list(fits = fits, final = final))
    ))
    expect_lt(fit$objective, poor$objective - 1)
    for (nested in .gkw_order[[family]]) {
      expect_lte(fit$objective, final[[nested]]$objective + 1e-6)
    }
    # The fit belongs to the TMB object of the larger family
    expect_equal(
      fit$objective, parts$obj$fn(fit$coefficients),
      tolerance = 1e-12
    )
  }
})

test_that("a fit that is not below its nested fits is not changed", {
  parts <- order_parts(order_data(2, 60, 20), "bkw")
  fit <- suppressWarnings(do.call(.gkw_fit, parts))
  before <- tmb_state(parts$obj)
  expect_identical(do.call(.gkw_finish, c(list(fit), parts)), fit)
  expect_identical(tmb_state(parts$obj), before)
})

test_that("each family is finished once and the first fits are kept", {
  parts <- order_parts(order_data(3, 40, 20), "gkw")
  fits <- new.env()
  fit <- suppressWarnings(do.call(.gkw_fit, c(parts, list(fits = fits))))
  first <- as.list(fits)
  searched <- character()
  local_mocked_bindings(.gkw_improve = function(fit, obj, family, ...) {
    searched <<- c(searched, family)
    fit$objective <- fit$objective - 1e-9
    fit
  })
  do.call(.gkw_finish, c(list(fit), parts, list(fits = fits)))
  expect_identical(sort(searched), c("beta", "ekw", "kw", "mc"))
  expect_identical(as.list(fits)[names(first)], first)
})

test_that("a nested family that fails leaves the fit to the others", {
  parts <- order_parts(order_data(4, 60, 20), "bkw")
  poor <- stopped_at_zero(parts)
  start <- .gkw_nested_start
  local_mocked_bindings(
    .gkw_nested_start = function(nested, ...) {
      if (nested == "kw") stop("no") else start(nested, ...)
    }
  )
  expect_lt(
    do.call(.gkw_finish, c(list(poor), parts))$objective, poor$objective - 1
  )
  before <- tmb_state(parts$obj)
  local_mocked_bindings(.gkw_nested_start = function(...) stop("no"))
  expect_identical(do.call(.gkw_finish, c(list(poor), parts)), poor)
  expect_identical(tmb_state(parts$obj), before)
})

test_that("a run that is not better leaves the fit and the TMB object", {
  parts <- order_parts(order_data(5, 60, 20), "ekw")
  poor <- stopped_at_zero(parts)
  before <- tmb_state(parts$obj)
  final <- new.env()
  final$kw <- do.call(.gkw_fit, order_parts(order_data(5, 60, 20), "kw"))
  runs <- list(
    function(obj, start, control) stop("no"),
    function(obj, start, control) {
      obj$fn(start)
      list(coefficients = start, objective = NaN)
    },
    function(obj, start, control) {
      obj$fn(start)
      list(coefficients = start, objective = poor$objective + 1)
    }
  )
  for (run in runs) {
    local_mocked_bindings(.gkw_optimize = run)
    raised <- do.call(.gkw_raise, c(
      list(poor, nested = "kw", final = final),
      parts[c("obj", "X", "y", "link", "link_scale", "control")]
    ))
    expect_identical(raised, poor)
    expect_identical(tmb_state(parts$obj), before)
  }
})

test_that("a fit without a finite log-likelihood is replaced", {
  parts <- order_parts(order_data(6, 60, 20), "mc", "gamma")
  bad <- stopped_at_zero(parts)
  bad$objective <- NaN
  local_mocked_bindings(.gkw_improve = function(fit, ...) fit)
  fit <- do.call(.gkw_finish, c(list(bad), parts))
  expect_true(is.finite(fit$objective))
})

# A kkw fit whose nested ekw fit has a log-likelihood higher by `gap`, and the
# call of .gkw_raise()
raise_case <- function(gap) {
  parts <- order_parts(order_data(5, 60, 20), "kkw")
  fit <- stopped_at_zero(parts)
  final <- new.env()
  final$ekw <- stopped_at_zero(order_parts(order_data(5, 60, 20), "ekw"))
  final$ekw$objective <- fit$objective - gap
  raise <- function() {
    do.call(.gkw_raise, c(
      list(fit, nested = "ekw", final = final),
      parts[c("obj", "X", "y", "link", "link_scale", "control")]
    ))
  }
  list(fit = fit, obj = parts$obj, raise = raise)
}

test_that("delta starts closer to the limit only while the fit is below", {
  deltas <- numeric()
  gain <- 0
  local_mocked_bindings(.gkw_optimize = function(obj, start, control) {
    deltas <<- c(deltas, exp(start[5L]))
    list(coefficients = start, objective = obj$fn(numeric(6)) - gain)
  })
  # A difference within the tolerance of anova() is not a fall
  raise_case(5e-7)$raise()
  expect_length(deltas, 0L)
  raise_case(2e-6)$raise()
  expect_equal(deltas, c(.gkw_delta_start, .gkw_delta_limit), tolerance = 1e-12)
  deltas <- numeric()
  gain <- 1
  raise_case(1)$raise()
  expect_equal(deltas, .gkw_delta_start)
})

test_that("the start next to the limit has the nested log-likelihood", {
  d <- order_data(1, 20, 2)
  parts <- order_parts(d, "kkw")
  fits <- new.env()
  fits$ekw <- do.call(.gkw_fit, order_parts(d, "ekw"))
  loss <- function(delta) {
    start <- do.call(.gkw_nested_start, c(
      list("ekw", fits = fits, delta = delta),
      parts[c("X", "y", "link", "link_scale", "control")]
    ))
    parts$obj$fn(start) - fits$ekw$objective
  }
  expect_lt(loss(.gkw_delta_limit), 1e-6)
  # The loss is proportional to delta
  expect_gt(loss(100 * .gkw_delta_limit), 1e-6)
})

test_that("a raised fit comes with its TMB state, also after an error", {
  case <- raise_case(1)
  better <- function(obj, start, control) {
    obj$fn(start)
    list(coefficients = start, objective = case$fit$objective - 1)
  }
  local_mocked_bindings(.gkw_optimize = better)
  fit <- case$raise()
  expect_equal(unname(case$obj$env$last.par), fit$coefficients)
  local_mocked_bindings(
    .gkw_optimize = function(...) stop("no"), .gkw_optimize_guarded = better
  )
  expect_equal(case$raise()$objective, case$fit$objective - 1)
})

test_that("the bound is the finished fit of the nested family", {
  bound <- NULL
  local_mocked_bindings(
    .gkw_improve = function(fit, ...) {
      fit$objective <- -1e5
      fit
    },
    .gkw_raise = function(fit, obj, nested, X, y, link, link_scale, control,
                          final, weights = NULL) {
      bound <<- final[[nested]]$objective
      fit
    }
  )
  parts <- order_parts(order_data(5, 30, 20), "ekw")
  do.call(.gkw_finish, c(list(stopped_at_zero(parts)), parts))
  expect_identical(bound, -1e5)
})

test_that("a fit whose runs all fail uses the guarded optimizer", {
  local_mocked_bindings(
    .gkw_optimize = function(...) stop("no"),
    .gkw_optimize_guarded = function(obj, start, control) {
      list(coefficients = unname(start))
    }
  )
  for (link in c("log", "logit")) {
    for (family in c("kw", "kkw")) {
      parts <- order_parts(order_data(9, 20, 20), family)
      parts$link[] <- link
      fit <- do.call(.gkw_fit, parts)
      expect_identical(fit$coefficients, unname(parts$obj$par))
    }
  }
})

test_that("a value that the larger family cannot represent changes nothing", {
  d <- order_data(7, 60, 20)
  parts <- order_parts(d, "kkw")
  # delta close to 0 for all observations needs a constant design
  parts$X$delta <- matrix(d$x, ncol = 1L)
  parts$obj <- do.call(
    .gkw_tmb_object, parts[c("family", "X", "y", "link", "link_scale")]
  )
  local_mocked_bindings(.gkw_improve = function(fit, ...) fit)
  poor <- stopped_at_zero(parts)
  poor$objective <- 1e6
  expect_identical(do.call(.gkw_finish, c(list(poor), parts)), poor)
})

test_that("the optimizer goes on after a gradient that is not finite", {
  # The minimum is at 1; the objective falls to -1 above 0.5, without a gradient
  env <- list2env(list(last.par = 0, last.par.best = 0, value.best = Inf))
  obj <- list(
    env = env,
    fn = function(b) {
      value <- if (b > 0.5) -1 else (b - 1)^2
      env$last.par <- b
      if (value < env$value.best) {
        env$last.par.best <- b
        env$value.best <- value
      }
      value
    },
    gr = function(b) if (b > 0.5) NaN else 2 * (b - 1)
  )
  control <- gkw_control()
  expect_error(.gkw_optimize(obj, 0, control), "failed")
  env$last.par.best <- 0
  env$value.best <- Inf
  run <- .gkw_optimize_guarded(obj, 0, control)
  expect_true(is.finite(run$objective))
  expect_lte(run$coefficients, 0.5)
  # The best point of the object is one the optimizer accepted
  expect_lte(env$last.par.best, 0.5)
  expect_gte(env$value.best, 0.25)
  env$last.par.best <- 0
  env$value.best <- Inf
  expect_identical(.gkw_optimize_retry(obj, 0, control), run)
  expect_lte(env$last.par.best, 0.5)
})

test_that("nested fits are compared only without start and a small maxit", {
  d <- order_data(8, 60, 20)
  local_mocked_bindings(.gkw_finish = function(...) stop("compared"))
  expect_error(gkwreg(y ~ x, data = d, family = "kkw"), "compared")
  limited <- gkw_control(maxit = 149)
  expect_no_error(suppressWarnings(
    gkwreg(y ~ x, data = d, family = "ekw", control = limited)
  ))
  searched <- gkw_control(maxit = 150)
  expect_error(
    gkwreg(y ~ x, data = d, family = "ekw", control = searched), "compared"
  )
  started <- gkw_control(start = list(alpha = c(0, 0)))
  expect_no_error(suppressWarnings(
    gkwreg(y ~ x, data = d, family = "ekw", control = started)
  ))
  local_mocked_bindings(.gkw_optimize_retry = function(...) stop("retry"))
  expect_error(
    gkwreg(y ~ x, data = d, family = "ekw", control = started), "retry"
  )
})

test_that("the log-likelihood does not fall along nested families", {
  # The first fits of mc and ekw stop below those of beta and kw
  cases <- list(
    list(order_data(66, 20, 2), c("gamma", "delta"), c("beta", "mc")),
    list(order_data(44, 20, 5000), c("alpha", "beta"), c("kw", "ekw"))
  )
  for (case in cases) {
    ll <- vapply(order_families, function(family) {
      parts <- order_parts(case[[1L]], family, case[[2L]])
      fits <- new.env()
      fit <- do.call(.gkw_fit, c(parts, list(fits = fits)))
      -do.call(.gkw_finish, c(list(fit), parts, list(fits = fits)))$objective
    }, 0)
    for (large in names(.gkw_order)) {
      expect_gte(ll[[large]], max(ll[.gkw_order[[large]]]) - 1e-6)
    }
  }
})

test_that("anova() compares nested families that differ in their maxima", {
  d <- order_data(44, 20, 5000)
  fits <- suppressWarnings(lapply(c("kw", "ekw"), function(family) {
    gkwreg(y ~ x | x, data = d, family = family)
  }))
  expect_no_warning(table <- anova(fits[[1L]], fits[[2L]]))
  expect_true(is.finite(table[2L, "Pr(>Chi)"]))
})
