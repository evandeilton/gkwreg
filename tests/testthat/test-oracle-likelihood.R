# Objective, gradient and standard errors of the compiled model against an
# independent reference (gkwdist density, numDeriv derivatives); see
# helper-oracle.R.

skip_if_not_installed("numDeriv")

oracle_families <- c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")

for (fam in oracle_families) {
  test_that(paste0("likelihood matches the oracle for family '", fam, "'"), {
    oracle_data <- oracle_sim(fam)
    fit <- suppressWarnings(
      gkwreg(y ~ x | x, data = oracle_data, family = fam)
    )

    # At a fixed coefficient vector the objective is minus the sum of gkwdist
    # log-densities, to a relative error of 1e-8.
    par <- oracle_par(fit)
    ref_loglik <- oracle_loglik(fit, par)
    expect_lt(
      abs(fit$tmb_object$fn(par) + ref_loglik), 1e-8 * max(1, abs(ref_loglik))
    )

    # There the gradient equals the numerical gradient of the oracle; the
    # tolerance covers the numDeriv error.
    num_grad <- oracle_grad(fit, par)
    ad_grad <- as.numeric(fit$tmb_object$gr(par))
    expect_lt(max(abs(ad_grad - num_grad)), 1e-5)

    # The stored per-observation parameters are the inverse links of coef(),
    # with the fixed parameters at their family values.
    stored <- do.call(cbind, fit$parameter_vectors)
    ref_params <- oracle_params(fit)
    expect_identical(colnames(stored), paste0(colnames(ref_params), "Vec"))
    expect_lt(max(abs(stored - ref_params) / pmax(abs(ref_params), 1)), 1e-12)

    # The reported log-likelihood is the oracle's at the estimate.
    ref_fit <- oracle_loglik(fit)
    expect_lt(abs(fit$loglik - ref_fit), 1e-8 * max(1, abs(ref_fit)))

    # Convergence, score and standard errors at the estimate are checked
    # where the likelihood determines every coefficient well; kkw, bkw and
    # gkw have nearly flat directions.
    if (fam %in% c("kw", "beta", "ekw", "mc")) {
      expect_true(fit$convergence)

      # Standard errors agree with the inverse numerical Hessian.
      se <- oracle_se(fit)
      expect_lt(max(abs(fit$se / se - 1)), 1e-3)

      # The estimate is within 1% of a standard error of the stationary point:
      # the Newton step H^{-1} g is compared with the standard errors.
      newton_step <- oracle_vcov(fit) %*% oracle_grad(fit)
      expect_lt(max(abs(newton_step) / se), 1e-2)
    }
  })
}

# Every link on every family: the log link for all parameters, and each
# bounded link on two parameters (delta where the family models it) with
# upper bounds other than the default.
for (fam in oracle_families) {
  for (link_name in c("log", "logit", "probit", "cauchy", "cloglog")) {
    test_that(paste0(
      "objective and gradient match the oracle: ", fam, ", ", link_name
    ), {
      modeled <- oracle_modeled[[fam]]
      link <- link_scale <- NULL
      if (link_name != "log") {
        bounded <- unique(c(intersect("delta", modeled), modeled))[1:2]
        link <- stats::setNames(as.list(rep(link_name, 2L)), bounded)
        link_scale <- stats::setNames(list(7.5, 6), bounded)
      }
      fit <- oracle_object(fam, oracle_sim(fam, n = 60), link, link_scale)
      design <- oracle_design(fit)
      nll <- function(b) -oracle_loglik(fit, b, design)

      # 20 coefficient vectors with linear predictors in (-1, 1)
      set.seed(4321)
      value_error <- grad_error <- numeric(20)
      for (i in seq_len(20)) {
        par <- stats::runif(length(coef(fit)), -0.5, 0.5)
        ref_value <- nll(par)
        ref_grad <- numDeriv::grad(nll, par)
        value_error[i] <- abs(fit$tmb_object$fn(par) - ref_value) /
          max(1, abs(ref_value))
        grad_error[i] <- max(
          abs(as.numeric(fit$tmb_object$gr(par)) - ref_grad) /
            pmax(1, abs(ref_grad))
        )
      }
      expect_lt(max(value_error), 1e-8)
      expect_lt(max(grad_error), 1e-5)
    })
  }
}

# Log-density at responses next to 0 and 1 and at small and large
# parameters, where powers such as y^alpha and (1 - y^alpha)^beta round to 0
# or 1: agreement with gkwdist to 1e-10 (relative, absolute below 1), finite
# values and finite gradients.
test_that("the log-density is accurate at extreme responses and parameters", {
  values <- c(0.05, 1, 50)
  for (fam in oracle_families) {
    modeled <- oracle_modeled[[fam]]
    X <- stats::setNames(rep(list(matrix(1, 1L, 1L)), length(modeled)), modeled)
    links <- stats::setNames(as.list(rep("log", length(modeled))), modeled)
    grid <- as.matrix(expand.grid(rep(list(values), length(modeled))))
    worst <- 0
    finite <- TRUE
    for (y in c(1e-300, 1e-12, 1e-6, 0.5, 1 - 1e-6, 1 - 1e-12)) {
      obj <- .gkw_tmb_object(fam, X, y, links, list())
      for (i in seq_len(nrow(grid))) {
        p <- c(alpha = 1, beta = 1, gamma = 1, delta = 0, lambda = 1)
        p[modeled] <- grid[i, ]
        ref <- gkwdist::dgkw(y, p[["alpha"]], p[["beta"]], p[["gamma"]],
          p[["delta"]], p[["lambda"]],
          log = TRUE
        )
        value <- -obj$fn(log(grid[i, ]))
        finite <- finite && is.finite(value) &&
          all(is.finite(obj$gr(log(grid[i, ]))))
        worst <- max(worst, abs(value - ref) / max(1, abs(ref)))
      }
    }
    expect_true(finite, info = fam)
    expect_lt(worst, 1e-10)
  }
})

# Large alpha with a small lambda: alpha log(y) and log(v) are both huge and
# cancel in the density, which is of ordinary size. The reference values are
# the log-density and its gradient in the log-parameters from 400-digit
# arithmetic; gkwdist loses digits at these points.
test_that("the log-density is accurate where alpha log(y) and log(v) cancel", {
  # Columns: y, log-parameters (alpha, beta, gamma, delta, lambda),
  # log-density, gradient
  exact <- matrix(c(
    0.3, 30, 0, 0.5, 0.2, -30, 0.4110744099642147, -0.35478598442799714,
    1.052978638736273e-13, -0.25137380473230974, 0.3730239099558113,
    -0.35478598442799714,
    0.3, 50, 2, 0.5, -1, -51, 0.026739447359729859, 0.56215752204238005,
    7.0141834579536482e-23, 0.52651158174100956, -0.0012918210030499032,
    0.56215752204238005,
    0.9, 33, -3, -1, 1, -31, -0.28273820021716139, 2.5096963938547829,
    -6.6756541278565339e-14, 1.2194787713503035, -1.3782324731470309,
    2.5096963938549831,
    0.02, 40, 9, -20, -4, -20, 6.1280832541969618e-11, -2.912023005428146,
    4.248354255291589e-18, -2.9120230053668652, 6.0476352863189594e-11,
    -2.912023005428146,
    0.5, 60, 20, 1, 0.7, -60, 0.59474268873260355, 0.51165762616439695,
    6.1692168305695217e-27, 0.43013908199282332, 0.070409604279376453,
    0.51165762616439695,
    0.99, 45, 5, 0.3, 2, -41, -0.086514277193702614, 5.8055335628659971,
    -1.3687034258029494e-17, 2.4152510194605474, -5.203609264947283,
    5.805533562865997
  ), ncol = 12L, byrow = TRUE)
  modeled <- oracle_modeled[["gkw"]]
  expect_identical(modeled, c("alpha", "beta", "gamma", "delta", "lambda"))
  X <- stats::setNames(rep(list(matrix(1, 1L, 1L)), 5L), modeled)
  links <- stats::setNames(as.list(rep("log", 5L)), modeled)
  value_error <- grad_error <- numeric(nrow(exact))
  for (i in seq_len(nrow(exact))) {
    obj <- .gkw_tmb_object("gkw", X, exact[i, 1L], links, list())
    eta <- exact[i, 2:6]
    value_error[i] <- abs(-obj$fn(eta) - exact[i, 7L])
    grad_error[i] <- max(abs(-as.numeric(obj$gr(eta)) - exact[i, 8:12]))
  }
  # Observed: 6e-15 and 1e-14 at most
  expect_lt(max(value_error), 1e-12)
  expect_lt(max(grad_error), 1e-12)
})

# Every link at linear predictors from -30 to 30, one parameter at a time, in
# a one-observation model: the objective agrees with the gkwdist log-density
# at the oracle's inverse link to 1e-10 (relative, absolute below 1), and the
# gradient is finite; it agrees with the numerical gradient to 1e-5 for
# linear predictors in [-3, 3], where numerical differentiation is accurate.
test_that("every link is accurate for linear predictors up to 30 in size", {
  etas <- c(-30, -20, -10, -3, 3, 10, 20, 30)
  for (fam in oracle_families) {
    modeled <- oracle_modeled[[fam]]
    X <- stats::setNames(rep(list(matrix(1, 1L, 1L)), length(modeled)), modeled)
    worst <- worst_grad <- 0
    finite <- TRUE
    for (link_name in c("log", "logit", "probit", "cauchy", "cloglog")) {
      for (target in modeled) {
        links <- stats::setNames(as.list(rep("log", length(modeled))), modeled)
        scales <- stats::setNames(as.list(rep(NA_real_, length(modeled))), modeled)
        links[[target]] <- link_name
        if (link_name != "log") scales[[target]] <- 7
        obj <- .gkw_tmb_object(fam, X, 0.3, links, scales)
        # Negative gkwdist log-density at the linear predictors `eta`
        nll <- function(eta) {
          p <- c(alpha = 1, beta = 1, gamma = 1, delta = 0, lambda = 1)
          for (k in seq_along(modeled)) {
            p[[modeled[k]]] <- oracle_linkinv(
              eta[k], links[[modeled[k]]], scales[[modeled[k]]]
            )
          }
          -gkwdist::dgkw(0.3, p[["alpha"]], p[["beta"]], p[["gamma"]],
            p[["delta"]], p[["lambda"]],
            log = TRUE
          )
        }
        for (eta_value in etas) {
          eta <- rep(0.3, length(modeled))
          eta[match(target, modeled)] <- eta_value
          ref <- nll(eta)
          value <- obj$fn(eta)
          grad <- as.numeric(obj$gr(eta))
          finite <- finite && is.finite(value) && all(is.finite(grad))
          worst <- max(worst, abs(value - ref) / max(1, abs(ref)))
          if (abs(eta_value) <= 3) {
            ref_grad <- numDeriv::grad(nll, eta)
            worst_grad <- max(
              worst_grad, abs(grad - ref_grad) / pmax(1, abs(ref_grad))
            )
          }
        }
      }
    }
    expect_true(finite, info = fam)
    expect_lt(worst, 1e-10)
    expect_lt(worst_grad, 1e-5)
  }
})

# The beta family is the Beta(gamma, delta + 1) distribution.
test_that("the beta family reproduces the dbeta log-density", {
  X <- list(gamma = matrix(1, 1L, 1L), delta = matrix(1, 1L, 1L))
  links <- list(gamma = "log", delta = "log")
  worst <- 0
  for (y in c(1e-12, 0.003, 0.2, 0.5, 0.8, 0.997, 1 - 1e-12)) {
    obj <- .gkw_tmb_object("beta", X, y, links, list())
    for (shape in list(c(2, 15), c(0.3, 0.7), c(40, 3), c(1, 1e-8))) {
      ref <- stats::dbeta(y, shape[1], shape[2] + 1, log = TRUE)
      worst <- max(worst, abs(-obj$fn(log(shape)) - ref) / max(1, abs(ref)))
    }
  }
  # Relative error, absolute below 1 (observed: 2e-15 at most)
  expect_lt(worst, 1e-13)
})

# kkw (gamma = 1) and bkw (lambda = 1) are special cases of gkw: with the
# log-link coefficient of gamma or lambda at 0, the gkw objective equals
# theirs at the same remaining coefficients.
test_that("gkw objective reproduces the kkw and bkw objectives", {
  nested_data <- oracle_sim("gkw", n = 300)
  nll <- lapply(c(gkw = "gkw", kkw = "kkw", bkw = "bkw"), function(f) {
    oracle_object(f, nested_data)$tmb_object$fn
  })
  # Coefficient order in gkw: alpha (2), beta (2), gamma, delta, lambda.
  ab <- c(0.1, 0.1, 0.1, 0.1)
  bkw_value <- nll$bkw(c(ab, 0.2, -0.3))
  kkw_value <- nll$kkw(c(ab, -0.3, 0.2))
  expect_lt(abs(nll$gkw(c(ab, 0.2, -0.3, 0)) / bkw_value - 1), 1e-12)
  expect_lt(abs(nll$gkw(c(ab, 0, -0.3, 0.2)) / kkw_value - 1), 1e-12)
})

# The estimates of kkw and bkw are points of gkw, and that of beta a point of
# bkw; they are among the starting points of the larger family.
test_that("gkw and bkw fits are not below their nested fits", {
  nested_data <- oracle_sim("kkw", n = 200, seed = 7)
  loglik <- vapply(c("beta", "kkw", "bkw", "gkw"), function(f) {
    suppressWarnings(gkwreg(y ~ x | x,
      data = nested_data, family = f, control = gkw_control(hessian = FALSE)
    ))$loglik
  }, numeric(1))
  expect_gte(loglik[["gkw"]], loglik[["kkw"]] - 1e-8)
  expect_gte(loglik[["gkw"]], loglik[["bkw"]] - 1e-8)
  expect_gte(loglik[["bkw"]], loglik[["beta"]] - 1e-8)
})

test_that("user starting values are the only starting point", {
  nested_data <- oracle_sim("kkw", n = 200, seed = 7)
  start <- list(alpha = c(0.2, 0), beta = c(0.1, 0), gamma = 0.3)
  fit <- suppressWarnings(gkwreg(y ~ x | x,
    data = nested_data, family = "gkw",
    control = gkw_control(start = start, maxit = 1, hessian = FALSE)
  ))
  # One iteration from the given point: the objective there bounds the result
  at_start <- fit$tmb_object$fn(c(0.2, 0, 0.1, 0, 0.3, 0, 0))
  expect_lte(-fit$loglik, at_start)
  expect_identical(fit$iterations, 1L)
})

test_that("a response next to 1 is used as given", {
  sim <- oracle_sim("kw", n = 200, seed = 99)
  sim$y[which.max(sim$y)] <- 1 - 1e-9
  fit <- gkwreg(y ~ x | x, data = sim, family = "kw")
  expect_true(fit$convergence)

  # Direct maximization of the gkwdist likelihood
  X <- cbind(1, sim$x)
  nll <- function(b) {
    -sum(gkwdist::dkw(sim$y,
      alpha = exp(drop(X %*% b[1:2])), beta = exp(drop(X %*% b[3:4])),
      log = TRUE
    ))
  }
  direct <- stats::nlminb(rep(0, 4), nll, control = list(rel.tol = 1e-12))
  expect_lt(abs(fit$loglik + direct$objective), 1e-6)
  expect_lt(abs(fit$loglik - oracle_loglik(fit)), 1e-8 * abs(fit$loglik))
})

test_that("the beta family with default links maximizes the Beta likelihood", {
  set.seed(15)
  beta_data <- data.frame(y = stats::rbeta(300, shape1 = 2, shape2 = 15))
  fit <- gkwreg(y ~ 1, data = beta_data, family = "beta")
  expect_true(fit$convergence)
  expect_identical(fit$link, list(gamma = "log", delta = "log"))

  # Direct maximization over log(shape1) and log(shape2)
  direct <- stats::optim(c(0, 0), function(b) {
    -sum(stats::dbeta(beta_data$y, exp(b[1]), exp(b[2]), log = TRUE))
  }, method = "BFGS", control = list(reltol = 1e-14))
  expect_lt(abs(fit$loglik + direct$value), 1e-6)
  # shape1 = gamma and shape2 = delta + 1
  expect_equal(
    unname(c(exp(coef(fit)[1]), exp(coef(fit)[2]) + 1)), exp(direct$par),
    tolerance = 1e-3
  )

  # betareg fits the same distribution in the mean-precision parameterization
  skip_if_not_installed("betareg")
  ref <- betareg::betareg(y ~ 1, data = beta_data)
  expect_lt(abs(fit$loglik - as.numeric(stats::logLik(ref))), 1e-6)
})

test_that("all families use the one compiled model of the package", {
  sim <- oracle_sim("kw", n = 60)
  for (fam in oracle_families) {
    fit <- oracle_object(fam, sim)
    expect_identical(fit$tmb_object$env$DLL, "gkwreg")
    expect_true(is.finite(fit$loglik))
  }
  dll_names <- vapply(getLoadedDLLs(), function(d) d[["name"]], "")
  expect_identical(sum(dll_names == "gkwreg"), 1L)
})

test_that("the covariance matrix of the coefficients is exactly symmetric", {
  fit <- gkwreg(y ~ x | x, data = oracle_sim("mc"), family = "mc")
  expect_true(isSymmetric(vcov(fit), tol = 0))
  expect_true(all(diag(vcov(fit)) > 0))
})
