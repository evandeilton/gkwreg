# Fits shared by the tests
data("GasolineYield", package = "gkwreg", envir = environment())
fit_kw <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")

# Keeps the generator state of the session around code that changes it
with_rng_state <- function(code) {
  global <- globalenv()
  old <- global[[".Random.seed"]]
  on.exit(if (is.null(old)) {
    suppressWarnings(rm(".Random.seed", envir = global))
  } else {
    assign(".Random.seed", old, envir = global)
  })
  force(code)
}

test_that("simulate() returns one row per observation and one column per draw", {
  s <- simulate(fit_kw, nsim = 3, seed = 1)
  expect_s3_class(s, "data.frame")
  expect_identical(names(s), c("sim_1", "sim_2", "sim_3"))
  expect_identical(dim(s), c(nrow(GasolineYield), 3L))
  expect_true(all(s > 0 & s < 1))
  expect_identical(dim(simulate(fit_kw, seed = 1)), c(nrow(GasolineYield), 1L))
  expect_identical(simulate(fit_kw, seed = 1)$sim_1, s$sim_1)
})

test_that("the seed works as in simulate() for lm objects", {
  with_rng_state({
    set.seed(10)
    before <- .GlobalEnv$.Random.seed
    s <- simulate(fit_kw, 2, seed = 5)
    expect_identical(.GlobalEnv$.Random.seed, before)
    lm_fit <- lm(yield ~ temp, GasolineYield)
    expect_identical(attr(s, "seed"), attr(simulate(lm_fit, 2, seed = 5), "seed"))
    expect_identical(simulate(fit_kw, 2, seed = 5), s)

    # Without a seed the stream goes on, and the attribute replays the draws
    s1 <- simulate(fit_kw, 2)
    expect_identical(attr(s1, "seed"), before)
    s2 <- simulate(fit_kw, 2)
    expect_false(identical(s1$sim_1, s2$sim_1))
    assign(".Random.seed", attr(s1, "seed"), envir = globalenv())
    expect_identical(simulate(fit_kw, 2), s1)

    # A session without a generator state
    rm(".Random.seed", envir = globalenv())
    expect_no_error(simulate(fit_kw))
    expect_true(exists(".Random.seed", envir = globalenv()))
  })
})

test_that("draws are the fitted quantiles at uniform numbers", {
  with_rng_state({
    n <- nrow(GasolineYield)
    s <- simulate(fit_kw, 2, seed = 3)
    set.seed(3)
    u <- matrix(runif(2 * n), n)
    p <- fit_kw$parameter_vectors
    # Kumaraswamy quantile in closed form
    q <- (-expm1(log1p(-u) / p$betaVec))^(1 / p$alphaVec)
    expect_equal(unname(as.matrix(s)), q, tolerance = 1e-12)
    # The expression given in the help page for new data
    set.seed(3)
    expect_equal(
      as.vector(predict(fit_kw, GasolineYield,
        type = "quantile",
        at = runif(n), elementwise = TRUE
      )),
      s$sim_1,
      tolerance = 1e-12
    )
  })
})

test_that("draws of every family follow the fitted distribution", {
  for (family in c("gkw", "bkw", "kkw", "ekw", "mc", "kw", "beta")) {
    fit <- suppressWarnings(
      gkwreg(yield ~ temp, data = GasolineYield, family = family)
    )
    s <- as.matrix(simulate(fit, 400, seed = 1))
    # The distribution function maps the draws back to the same uniforms
    with_rng_state({
      set.seed(1)
      u <- matrix(runif(length(s)), nrow(s))
    })
    p <- vapply(1:3, function(j) {
      as.vector(predict(fit, GasolineYield,
        type = "probability", at = s[, j], elementwise = TRUE
      ))
    }, numeric(nrow(s)))
    expect_equal(p, u[, 1:3], tolerance = 1e-8, info = family)
    # Mean over 400 draws against the fitted mean, in standard errors
    z <- (rowMeans(s) - fitted(fit)) /
      sqrt(as.vector(predict(fit, type = "variance")) / 400)
    expect_lt(max(abs(z)), 5)
    expect_lt(abs(mean(z)), 5 / sqrt(nrow(s)))
  }
})

test_that("rows with a parameter beyond double precision are drawn", {
  fit <- suppressWarnings(
    gkwreg(yield ~ batch + temp, data = GasolineYield, family = "gkw")
  )
  expect_true(any(is.infinite(fit$parameter_vectors$betaVec)))
  expect_no_warning(s <- simulate(fit, 500, seed = 1))
  expect_false(anyNA(s))
  expect_true(all(s > 0 & s < 1))
  expect_lt(max(abs(rowMeans(s) - fitted(fit))), 0.01)
})

test_that("zero-weight rows are drawn and weights do not change the draws", {
  w <- rep(c(0, 1, 3), length.out = nrow(GasolineYield))
  fit <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw", weights = w)
  s <- simulate(fit, 2, seed = 1)
  expect_identical(nrow(s), nrow(GasolineYield))
  expect_false(anyNA(s))
  unweighted <- fit
  unweighted$weights <- NULL
  expect_identical(simulate(unweighted, 2, seed = 1), s)
  # The draws can be fitted with the same weights
  d <- transform(GasolineYield, yield = s$sim_1)
  expect_no_error(gkwreg(yield ~ temp, data = d, family = "kw", weights = w))
})

test_that("row names follow the rows used in the fit", {
  d <- GasolineYield
  rownames(d) <- paste0("r", seq_len(nrow(d)))
  d$yield[4] <- NA
  fit <- gkwreg(yield ~ temp,
    data = d, family = "kw", subset = temp > 250, na.action = na.omit
  )
  used <- rownames(d)[d$temp > 250 & !is.na(d$yield)]
  expect_identical(rownames(simulate(fit)), used)
  # Without the stored response, the model frame gives the names
  expect_identical(rownames(simulate(update(fit, y = FALSE))), used)
  only_x <- update(fit, y = FALSE, model = FALSE, x = TRUE)
  expect_identical(rownames(simulate(only_x)), used)
  bare <- update(fit, y = FALSE, model = FALSE)
  expect_identical(nrow(simulate(bare)), length(used))
})

test_that("values of exactly 0 or 1 and missing parameters give one warning", {
  fit <- fit_kw
  # Most of the mass of kw(0.001, 0.001) rounds to 0 or 1
  fit$parameter_vectors$alphaVec[] <- 0.001
  fit$parameter_vectors$betaVec[] <- 0.001
  expect_warning(s <- simulate(fit, 5, seed = 1), "are 0 or 1 in double")
  expect_true(any(s == 0 | s == 1))

  fit <- fit_kw
  fit$parameter_vectors$alphaVec[2] <- NA
  expect_warning(s <- simulate(fit, 3, seed = 1), "for 1 observation")
  expect_true(all(is.na(s[2, ])))
  expect_false(anyNA(s[-2, ]))
})

test_that("invalid arguments are errors that leave the generator unchanged", {
  with_rng_state({
    set.seed(1)
    before <- .GlobalEnv$.Random.seed
    for (nsim in list(0, -1, 2.5, NA, Inf, c(1, 2), "a", NULL)) {
      expect_error(simulate(fit_kw, nsim), "'nsim' must be a positive integer")
    }
    for (seed in list("a", NA, c(1, 2))) {
      expect_error(simulate(fit_kw, seed = seed), "'seed' must be NULL")
    }
    expect_error(simulate(fit_kw, newdata = GasolineYield), "unused argument")
    # A seed that set.seed() refuses
    expect_error(suppressWarnings(simulate(fit_kw, seed = 1e10)))
    expect_identical(.GlobalEnv$.Random.seed, before)
  })
})
