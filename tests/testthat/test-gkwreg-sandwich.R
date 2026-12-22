# estfun() and bread() for package sandwich: scores against numerical
# derivatives of the gkwdist density, weights, clusters and failure cases.

sandwich_data <- function(n = 80, seed = 7) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(n, -1, 1), z = stats::rnorm(n))
  d$y <- gkwdist::rkw(n, exp(0.6 + 0.4 * d$x), exp(1 + 0.3 * d$z))
  d$w <- round(stats::rexp(n), 2) + 0.1
  d$w[c(3, 11, 40)] <- 0
  d$id <- rep(seq_len(n / 4), 4)
  d
}

inverse_link <- function(eta, link, scale) {
  switch(link,
    log = exp(eta),
    logit = scale * stats::plogis(eta),
    probit = scale * stats::pnorm(eta)
  )
}

# Scores of a fit by numerical differentiation of the gkwdist log-density
numerical_scores <- function(fit) {
  X <- fit$x
  part <- rep(seq_along(X), vapply(X, ncol, 1L))
  log_density <- function(b) {
    p <- as.list(unlist(fit$fixed_params))
    for (k in seq_along(X)) {
      name <- names(X)[k]
      p[[name]] <- inverse_link(
        drop(X[[k]] %*% b[part == k]), fit$link[[name]], fit$link_scale[[name]]
      )
    }
    gkwdist::dgkw(fit$y, p$alpha, p$beta, p$gamma, p$delta, p$lambda,
      log = TRUE
    )
  }
  numDeriv::jacobian(log_density, unname(coef(fit)))
}

test_that("scores match numerical derivatives in every family", {
  skip_if_not_installed("sandwich")
  skip_if_not_installed("numDeriv")
  d <- sandwich_data()
  for (fam in c("gkw", "bkw", "kkw", "ekw", "mc", "kw", "beta")) {
    for (link in list(NULL, "logit")) {
      fit <- suppressWarnings(gkwreg(y ~ x | z,
        data = d, family = fam, link = link, weights = w, x = TRUE
      ))
      # Away from the maximum, where the sum of the scores is not zero, and
      # inside the parameter space
      fit$coefficients[] <- rep(c(0.3, -0.2), length.out = length(coef(fit)))
      scores <- sandwich::estfun(fit)
      expect_equal(unname(scores), d$w * numerical_scores(fit),
        tolerance = 1e-7, info = paste(fam, link)
      )
      expect_identical(colnames(scores), names(coef(fit)))
      expect_true(all(scores[d$w == 0, ] == 0))
    }
  }
})

test_that("the scores of a fit sum to zero", {
  skip_if_not_installed("sandwich")
  d <- sandwich_data()
  fit <- gkwreg(y ~ x | z, data = d, family = "kw")
  scores <- sandwich::estfun(fit)
  expect_identical(dim(scores), c(80L, 4L))
  expect_true(all(abs(colSums(scores)) < 1e-3 * sqrt(colSums(scores^2))))
})

test_that("beta scores and robust covariance match betareg", {
  skip_if_not_installed("sandwich")
  skip_if_not_installed("betareg")
  # One mean and one precision per group: the same model in both packages
  d <- sandwich_data()
  d$g <- factor(rep(1:2, 40))
  fit <- gkwreg(y ~ g - 1 | g - 1, data = d, family = "beta")
  ref <- betareg::betareg(y ~ g - 1 | g - 1, data = d, link.phi = "log")
  # Logarithms of the shapes gamma = mu phi and delta + 1 = (1 - mu) phi, and
  # their derivatives in the coefficients of betareg
  mu <- stats::plogis(coef(ref)[1:2])
  phi <- exp(coef(ref)[3:4])
  delta <- (1 - mu) * phi - 1
  expect_equal(unname(coef(fit)), unname(log(c(mu * phi, delta))),
    tolerance = 1e-4
  )
  J <- rbind(
    cbind(diag(1 - mu), diag(2)),
    cbind(diag(-mu * (delta + 1) / delta), diag((delta + 1) / delta))
  )
  expect_equal(unname(sandwich::sandwich(fit)),
    unname(J %*% sandwich::sandwich(ref) %*% t(J)),
    tolerance = 1e-3
  )
})

test_that("sandwich() is V S V with squared weights", {
  skip_if_not_installed("sandwich")
  d <- sandwich_data()
  fit <- gkwreg(y ~ x | z, data = d, family = "kw", weights = w)
  scores <- sandwich::estfun(fit)
  V <- vcov(fit)
  robust <- sandwich::sandwich(fit)
  expect_equal(robust, V %*% crossprod(scores) %*% V, tolerance = 1e-12)

  # Rows with zero weight do not count
  kept <- gkwreg(y ~ x | z, data = d[d$w > 0, ], family = "kw", weights = w)
  expect_equal(sandwich::sandwich(kept), robust, tolerance = 1e-6)

  # Neither does the scale of the weights
  scaled <- gkwreg(y ~ x | z, data = d, family = "kw", weights = 7 * w)
  expect_equal(sandwich::sandwich(scaled), robust, tolerance = 1e-6)
})

test_that("an excluded row with an infinite score does not matter", {
  skip_if_not_installed("sandwich")
  d <- sandwich_data()
  d$x[3] <- 1e5
  fit <- suppressWarnings(
    gkwreg(y ~ x | z, data = d, family = "kw", weights = w)
  )
  expect_true(all(is.finite(sandwich::sandwich(fit))))
})

test_that("weights are repeated rows clustered by observation", {
  skip_if_not_installed("sandwich")
  d <- sandwich_data()
  d$m <- rep(1:4, 20)
  weighted <- gkwreg(y ~ x | z, data = d, family = "kw", weights = m)
  rows <- rep(seq_len(80), d$m)
  repeated <- gkwreg(y ~ x | z, data = d[rows, ], family = "kw")
  expect_equal(
    sandwich::vcovCL(repeated, rows, cadjust = FALSE),
    sandwich::sandwich(weighted),
    tolerance = 1e-5
  )
})

test_that("clusters follow the rows of the fit", {
  skip_if_not_installed("sandwich")
  d <- sandwich_data()
  fit <- gkwreg(y ~ x | z, data = d, family = "kw")
  sums <- rowsum(sandwich::estfun(fit), d$id)
  by_hand <- vcov(fit) %*% crossprod(sums) %*% vcov(fit) * 20 / 19
  expect_equal(sandwich::vcovCL(fit, d$id), by_hand, tolerance = 1e-12)
  expect_equal(sandwich::vcovCL(fit, ~id), by_hand, tolerance = 1e-12)

  # Missing values in either formula part
  d$x[5] <- NA
  d$z[30] <- NA
  complete <- d[-c(5, 30), ]
  reference <- sandwich::vcovCL(
    gkwreg(y ~ x | z, data = complete, family = "kw"), complete$id
  )
  incomplete <- gkwreg(y ~ x | z, data = d, family = "kw", model = FALSE)
  expect_identical(as.vector(incomplete$na.action), c(5L, 30L))
  expect_equal(sandwich::vcovCL(incomplete, d$id), reference,
    tolerance = 1e-10
  )
})

test_that("the methods do not need the optional components or the session", {
  skip_if_not_installed("sandwich")
  d <- sandwich_data()
  full <- gkwreg(y ~ x | z, data = d, family = "kw", weights = w)
  bare <- gkwreg(y ~ x | z,
    data = d, family = "kw", weights = w, model = FALSE, x = FALSE, y = FALSE
  )
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  saveRDS(bare, file)
  expect_equal(sandwich::sandwich(readRDS(file)), sandwich::sandwich(full),
    tolerance = 1e-12
  )
})

test_that("the warning on weak identification ignores the weight scale", {
  skip_if_not_installed("sandwich")
  set.seed(17)
  d <- data.frame(x = stats::runif(300))
  d$y <- gkwdist::rkw(300, exp(0.5 + 0.5 * d$x), 3)
  d$w <- stats::runif(300, 1, 5)
  for (scale in c(1e-3, 1, 1e3)) {
    fit <- suppressWarnings(
      gkwreg(y ~ x, data = d, family = "gkw", weights = scale * w)
    )
    expect_false(fit$boundary)
    expect_warning(sandwich::bread(fit), "far too small")
    regular <- suppressWarnings(update(fit, family = "kw"))
    expect_no_warning(sandwich::bread(regular))
  }
})

test_that("fits without a usable covariance matrix are reported", {
  skip_if_not_installed("sandwich")
  d <- sandwich_data()
  no_hessian <- gkwreg(y ~ x,
    data = d, family = "kw", control = gkw_control(hessian = FALSE)
  )
  expect_error(sandwich::sandwich(no_hessian), "hessian = TRUE")

  fit <- gkwreg(y ~ x, data = d, family = "kw")
  expect_no_warning(sandwich::bread(fit))
  # The dimensions do not match for more than one linear predictor
  expect_error(sandwich::vcovHC(fit))

  boundary <- fit
  boundary$boundary <- TRUE
  expect_warning(sandwich::bread(boundary), "far too small")
  no_vcov <- fit
  no_vcov$vcov[] <- NA_real_
  expect_true(all(is.na(sandwich::sandwich(no_vcov))))

  old <- fit
  old$tmb_object <- NULL
  expect_error(sandwich::estfun(old), "refit the model")
})
