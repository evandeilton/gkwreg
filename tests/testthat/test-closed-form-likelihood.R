# Closed-form value, gradient and Hessian of src/likelihood.cpp against the
# automatic differentiation of TMB, numerical derivatives and 400-digit values.

closed_form_families <- c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")

# Design matrices, links and link scales of a family with one link for all
# parameters
closed_form_case <- function(family, link_name, n = 50) {
  modeled <- .get_family_param_info(family)$names
  set.seed(1234)
  x <- stats::runif(n, -1, 1)
  z <- stats::rnorm(n)
  designs <- list(cbind(1, x), cbind(1, z), matrix(1, n, 1L), cbind(1, x, z), cbind(1, z))
  scale <- if (link_name == "log") NA_real_ else 6
  list(
    family = family,
    X = stats::setNames(designs[seq_along(modeled)], modeled),
    y = stats::runif(n, 0.01, 0.99),
    link = stats::setNames(as.list(rep(link_name, length(modeled))), modeled),
    link_scale = stats::setNames(as.list(rep(scale, length(modeled))), modeled)
  )
}

for (fam in closed_form_families) {
  test_that(paste0("closed-form derivatives match TMB: ", fam), {
    relative <- function(a, b) max(abs(a - b)) / max(1, abs(b))
    for (link_name in names(.gkw_links)) {
      case <- closed_form_case(fam, link_name)
      tmb <- do.call(.gkw_tmb_object, case)
      closed <- do.call(.gkw_closed_form, case)
      # Coefficients of ordinary and of large size
      for (size in c(0.5, 2)) {
        b <- stats::runif(length(tmb$par), -size, size)
        out <- closed(b)
        expect_lt(relative(out$value, tmb$fn(b)), 1e-11)
        expect_lt(relative(out$gradient, as.numeric(tmb$gr(b))), 1e-10)
        expect_lt(relative(out$hessian, tmb$he(b)), 1e-9)
        expect_identical(out$hessian, t(out$hessian))
      }
    }
  })
}

test_that("closed-form derivatives match numerical derivatives", {
  skip_if_not_installed("numDeriv")
  for (link_name in c("log", "logit", "cloglog")) {
    closed <- do.call(.gkw_closed_form, closed_form_case("gkw", link_name))
    b <- rep(c(0.3, -0.2), 5L)
    out <- closed(b)
    gradient <- numDeriv::grad(function(b) closed(b, 0L)$value, b)
    hessian <- numDeriv::jacobian(function(b) closed(b, 1L)$gradient, b)
    expect_lt(max(abs(out$gradient - gradient)) / max(abs(gradient)), 1e-7)
    expect_lt(max(abs(out$hessian - hessian)) / max(abs(hessian)), 1e-7)
  }
})

test_that("closed-form derivatives match 400-digit values", {
  modeled <- .gkw_all_params
  X <- stats::setNames(rep(list(matrix(1, 1L, 1L)), 5L), modeled)
  links <- stats::setNames(as.list(rep("log", 5L)), modeled)
  for (i in seq_len(nrow(oracle_exact))) {
    out <- .gkw_closed_form("gkw", X, oracle_exact[i, 1L], links, list())(
      oracle_exact[i, 2:6]
    )
    # lower.tri() by column is the upper triangle by row
    hessian <- -out$hessian[lower.tri(out$hessian, diag = TRUE)]
    expect_lt(abs(-out$value - oracle_exact[i, 7L]), 1e-12)
    expect_lt(max(abs(-out$gradient - oracle_exact[i, 8:12])), 1e-12)
    expect_lt(max(abs(hessian - oracle_exact_hessian[i, ])), 1e-12)
  }
})

test_that("closed-form derivatives match exact values in the limit forms", {
  modeled <- .gkw_all_params
  X <- stats::setNames(rep(list(matrix(1, 1L, 1L)), 5L), modeled)
  for (i in seq_len(nrow(oracle_exact_limits))) {
    row <- oracle_exact_limits[i, ]
    links <- stats::setNames(as.list(rep("log", 5L)), modeled)
    if (i == nrow(oracle_exact_limits)) links$alpha <- "probit"
    out <- .gkw_closed_form("gkw", X, row[1L], links, list(alpha = 1))(row[2:6])
    value <- -c(
      out$value, out$gradient, out$hessian[lower.tri(out$hessian, diag = TRUE)]
    )
    expect_lt(max(abs(value - row[7:27]) / pmax(1, abs(row[7:27]))), 1e-9)
  }
})

test_that("closed-form derivatives are finite next to the parameter limits", {
  modeled <- .gkw_all_params
  X <- stats::setNames(rep(list(matrix(1, 3L, 1L)), 5L), modeled)
  links <- stats::setNames(as.list(rep("log", 5L)), modeled)
  closed <- .gkw_closed_form("gkw", X, c(1e-6, 0.4, 1 - 1e-6), links, list())
  # gamma to 0 with delta and lambda to infinity, and a huge alpha
  points <- list(
    c(0, 0, -20, 650, 20), c(0, 0, -700, 0, 0), c(400, 0, 0, 0, -400),
    c(0, -30, 5, -50, 0), c(0.3, -0.2, -400, 650, 6.5)
  )
  for (b in points) {
    out <- closed(b)
    expect_true(all(is.finite(unlist(out))))
  }
  # A coefficient that is not a number gives Inf, not an error
  expect_identical(closed(c(NaN, 0, 0, 0, 0), 0L)$value, Inf)
  expect_error(closed(c(0, 0)), "length 5")
})
