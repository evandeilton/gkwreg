# Diagnostic plots of fitted gkwreg models

skip_on_cran()

# Kumaraswamy data and fit shared by the tests
plot_data <- local({
  set.seed(36925)
  n <- 300
  x1 <- rnorm(n)
  x2 <- runif(n, -1, 1)
  data.frame(
    y = gkwdist::rkw(n, alpha = exp(0.6 + 0.3 * x1), beta = exp(1.1 - 0.2 * x2)),
    x1 = x1, x2 = x2
  )
})
plot_fit <- gkwreg(y ~ x1 | x2, data = plot_data, family = "kw")

# Draws on a null device and returns the value of plot()
quiet_plot <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(...)
}

# State of the RNG of the session; NULL when it has none
rng_state <- function() globalenv()[[".Random.seed"]]

# Envelope computed one simulation at a time: responses by inversion,
# residuals from residuals-type definitions, row quantiles of type 7
naive_envelope <- function(fit, type, nsim, level, seed) {
  p <- do.call(cbind, fit$parameter_vectors)
  n <- nrow(p)
  mu <- fitted(fit)
  v <- predict(fit, type = "variance")
  set.seed(seed)
  u <- matrix(runif(n * nsim), n, nsim)
  sim <- matrix(NA_real_, n, nsim)
  for (j in seq_len(nsim)) {
    y <- gkwdist::qgkw(u[, j], p[, 1], p[, 2], p[, 3], p[, 4], p[, 5])
    cdf <- gkwdist::pgkw(y, p[, 1], p[, 2], p[, 3], p[, 4], p[, 5])
    r <- switch(type,
      quantile = qnorm(cdf),
      "cox-snell" = -log(1 - cdf),
      pearson = (y - mu) / sqrt(v),
      response = y - mu
    )
    sim[, j] <- sort(abs(r))
  }
  probs <- c((1 - level) / 2, 0.5, (1 + level) / 2)
  q <- t(apply(sim, 1, quantile, probs = probs, type = 7, names = FALSE))
  data.frame(hn_lower = q[, 1], hn_median = q[, 2], hn_upper = q[, 3])
}

test_that("diagnostics hold the residuals and fitted means of the fit", {
  for (type in c("quantile", "pearson", "cox-snell", "response")) {
    d <- quiet_plot(plot_fit, which = 1:4, type = type, save_diagnostics = TRUE)
    expect_identical(d$type, type)
    expect_identical(d$data$resid, residuals(plot_fit, type))
    expect_identical(d$data$fitted, fitted(plot_fit))
    expect_identical(d$data$y, plot_data$y)
    expect_identical(d$data$index, seq_len(nrow(plot_data)))
    expect_identical(
      d$data$linpred,
      unname(predict(plot_fit, type = "link")[[1]])
    )
  }
  expect_identical(d$level, 0.9)
  expect_identical(d$nsim, 100)
})

test_that("diagnostics have the documented columns", {
  base_cols <- c("index", "y", "fitted", "resid", "linpred")
  hn_cols <- c("hn_quantile", "hn_lower", "hn_median", "hn_upper")
  d <- quiet_plot(plot_fit, save_diagnostics = TRUE)
  expect_named(d, c("data", "type", "level", "nsim"))
  expect_named(d$data, c(base_cols, hn_cols))
  expect_identical(nrow(d$data), nrow(plot_data))
  expect_named(
    quiet_plot(plot_fit, which = c(1, 4), save_diagnostics = TRUE)$data,
    base_cols
  )

  # Without the design the linear predictor is left out
  fit_y <- update(plot_fit, model = FALSE)
  expect_named(
    quiet_plot(fit_y, which = c(1, 3, 4), save_diagnostics = TRUE)$data,
    c(setdiff(base_cols, "linpred"), hn_cols)
  )
  expect_error(quiet_plot(fit_y, which = 2), "model = TRUE")
})

test_that("half-normal coordinates follow the ranks of the absolute residuals", {
  d <- quiet_plot(plot_fit, which = 3, seed = 1, save_diagnostics = TRUE)$data
  n <- nrow(d)
  ord <- order(abs(d$resid))
  expect_equal(
    d$hn_quantile[ord],
    qnorm((seq_len(n) + n - 1 / 8) / (2 * n + 1 / 2))
  )
  expect_true(all(d$hn_lower <= d$hn_median & d$hn_median <= d$hn_upper))
  expect_false(is.unsorted(d$hn_median[ord]))
})

test_that("the envelope equals a simulation-by-simulation reference", {
  small <- gkwreg(y ~ x1, data = plot_data[1:40, ], family = "kw")
  cols <- c("hn_lower", "hn_median", "hn_upper")
  for (type in c("quantile", "cox-snell", "pearson", "response")) {
    d <- quiet_plot(small,
      which = 3, type = type, nsim = 19, level = 0.8, seed = 42,
      save_diagnostics = TRUE
    )$data
    ord <- order(abs(d$resid))
    expect_equal(
      d[ord, cols], naive_envelope(small, type, 19, 0.8, 42),
      tolerance = 1e-8, ignore_attr = TRUE
    )
  }
})

test_that("row quantiles equal stats::quantile of type 7", {
  set.seed(7)
  m <- t(apply(matrix(rnorm(12 * 25), 12, 25), 1, sort))
  for (prob in c(0.025, 0.05, 0.5, 0.9, 0.975, 1)) {
    expect_equal(
      gkwreg:::.row_quantile(m, prob),
      apply(m, 1, quantile, probs = prob, type = 7, names = FALSE)
    )
  }
  # Infinite order statistics stay infinite
  m[, 25] <- Inf
  expect_identical(gkwreg:::.row_quantile(m, 1), rep(Inf, 12))
  expect_identical(gkwreg:::.row_quantile(m, 0.99), rep(Inf, 12))
})

test_that("the same seed gives identical diagnostics", {
  d1 <- quiet_plot(plot_fit, seed = 11, save_diagnostics = TRUE)
  d2 <- quiet_plot(plot_fit, seed = 11, save_diagnostics = TRUE)
  d3 <- quiet_plot(plot_fit, seed = 12, save_diagnostics = TRUE)
  expect_identical(d1, d2)

  # Another seed changes the envelope only
  envelope <- c("hn_lower", "hn_median", "hn_upper")
  others <- setdiff(names(d1$data), envelope)
  expect_identical(d1$data[others], d3$data[others])
  expect_false(isTRUE(all.equal(d1$data[envelope], d3$data[envelope])))
})

test_that("the RNG state of the session is unchanged", {
  old <- rng_state()
  on.exit(
    if (is.null(old)) {
      suppressWarnings(rm(".Random.seed", envir = globalenv()))
    } else {
      assign(".Random.seed", old, envir = globalenv())
    }
  )

  set.seed(99)
  before <- rng_state()
  quiet_plot(plot_fit, which = 1)
  expect_identical(rng_state(), before)
  quiet_plot(plot_fit, which = c(1, 2, 4), use_ggplot = FALSE)
  expect_identical(rng_state(), before)
  quiet_plot(plot_fit, which = 3)
  expect_identical(rng_state(), before)
  quiet_plot(plot_fit, which = 3, seed = 5)
  expect_identical(rng_state(), before)
  quiet_plot(plot_fit, which = 3, type = "pearson", seed = 5)
  expect_identical(rng_state(), before)

  # A session without RNG state is left without one
  rm(".Random.seed", envir = globalenv())
  quiet_plot(plot_fit, which = 1)
  expect_null(rng_state())
  quiet_plot(plot_fit, which = 3)
  expect_null(rng_state())
  quiet_plot(plot_fit, which = 3, seed = 5)
  expect_null(rng_state())
})

test_that("plot() prints nothing and keeps the graphical parameters", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
  settings <- c("mfrow", "mfcol", "mar", "oma", "mgp", "cex", "ask", "pch", "col")
  before <- par(settings)

  expect_identical(capture.output(value <- plot(plot_fit)), character(0))
  expect_identical(value, plot_fit)
  expect_identical(par(settings), before)
  expect_false(grDevices::devAskNewPage())

  expect_silent(plot(plot_fit, type = "pearson", pch = 19, col = "blue", cex = 0.5))
  expect_silent(plot(plot_fit,
    which = 2:3, main = "Model", sub.caption = NULL,
    caption = c("3" = "Envelope"), xlab = "x", ylim = c(0, 5)
  ))
  expect_silent(plot(plot_fit, caption = c("a", "b", "c", "d")))
  expect_identical(par(settings), before)
})

test_that("the envelope of a correctly specified model covers the residuals", {
  d <- quiet_plot(plot_fit,
    which = 3, level = 0.95, nsim = 200, seed = 2024, save_diagnostics = TRUE
  )$data
  outside <- mean(abs(d$resid) < d$hn_lower | abs(d$resid) > d$hn_upper)
  expect_lt(outside, 0.05)

  # The median curve follows the half-normal quantiles for quantile residuals
  expect_lt(max(abs(d$hn_median - d$hn_quantile)), 0.15)
})

test_that("the ggplot2 path returns a named list of plots", {
  skip_if_not_installed("ggplot2")
  panel_names <- c("index", "linpred", "half_normal", "observed")

  for (i in 1:4) {
    out <- capture.output(p <- quiet_plot(plot_fit, which = i, use_ggplot = TRUE, seed = 1))
    expect_identical(out, character(0))
    expect_named(p, panel_names[i])
    expect_s3_class(p[[1]], "ggplot")
  }
  p <- quiet_plot(plot_fit,
    use_ggplot = TRUE, seed = 1, main = "Model",
    theme_fn = ggplot2::theme_bw
  )
  expect_named(p, panel_names)
  expect_identical(p$half_normal$labels$title, "Model - Half-normal plot")

  # The diagnostics carry the plots
  d <- quiet_plot(plot_fit, use_ggplot = TRUE, seed = 1, save_diagnostics = TRUE)
  expect_named(d, c("data", "type", "level", "nsim", "plots"))
  expect_identical(
    d$data,
    quiet_plot(plot_fit, seed = 1, save_diagnostics = TRUE)$data
  )

  # Arguments of base graphics are errors
  expect_error(quiet_plot(plot_fit, use_ggplot = TRUE, pch = 19), "unused argument: pch")
  expect_error(quiet_plot(plot_fit, use_ggplot = TRUE, ask = FALSE), "base graphics only")
})

test_that("the ggplot2 panels are arranged in a grid", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("gridExtra")
  out <- capture.output(
    p <- quiet_plot(plot_fit, use_ggplot = TRUE, arrange_plots = TRUE, seed = 1)
  )
  expect_identical(out, character(0))
  expect_length(p, 4)
})

test_that("invalid arguments are errors", {
  expect_error(quiet_plot(plot_fit, which = 5), "between 1 and 4")
  expect_error(quiet_plot(plot_fit, which = 0:2), "between 1 and 4")
  expect_error(quiet_plot(plot_fit, which = integer(0)), "between 1 and 4")
  expect_error(quiet_plot(plot_fit, type = "deviance"), "should be one of")
  expect_error(quiet_plot(plot_fit, sample_size = 50), "unused argument: sample_size")
  expect_error(quiet_plot(plot_fit, family = "beta"), "unused argument: family")
  expect_error(quiet_plot(plot_fit, nsim = 0), "'nsim'")
  expect_error(quiet_plot(plot_fit, nsim = 2.5), "'nsim'")
  expect_error(quiet_plot(plot_fit, level = 1), "'level'")
  expect_error(quiet_plot(plot_fit, seed = "a"), "'seed'")
  expect_error(quiet_plot(plot_fit, caption = c("a", "b")), "'caption'")
  expect_error(quiet_plot(plot_fit, caption = c("7" = "a")), "'caption'")

  # Arguments of the ggplot2 path are errors with base graphics
  expect_error(quiet_plot(plot_fit, arrange_plots = TRUE), "use_ggplot = TRUE")
  expect_error(quiet_plot(plot_fit, theme_fn = identity), "use_ggplot = TRUE")
})

test_that("every family draws the four panels", {
  dat <- plot_data[1:120, ]
  for (fam in c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")) {
    fit <- suppressWarnings(gkwreg(y ~ x1, data = dat, family = fam))
    d <- suppressWarnings(
      quiet_plot(fit, nsim = 20, seed = 1, save_diagnostics = TRUE)
    )
    expect_identical(nrow(d$data), nrow(dat))
    expect_identical(d$data$resid, residuals(fit, "quantile"))
    expect_named(d$data, c(
      "index", "y", "fitted", "resid", "linpred",
      "hn_quantile", "hn_lower", "hn_median", "hn_upper"
    ))
  }
})

test_that("panel expressions are not accepted as extra arguments", {
  expect_error(
    quiet_plot(plot_fit, which = 1, panel.first = graphics::grid()),
    "unused argument: panel.first"
  )
})
