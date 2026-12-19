# Monte Carlo comparison of gkwreg and betareg.
#
# Writes vignettes/articles/gkwreg-vs-betareg-results.rds, the object read by
# the article vignettes/articles/gkwreg-vs-betareg.Rmd.
#
# Usage, from the package root, with gkwreg installed:
#     Rscript data-raw/vignette-simulations.R [output.rds]
# The number of worker processes is taken from GKWREG_SIM_CORES (default 4).
# Results do not depend on it: every replicate has its own seed.

library(gkwreg)
library(gkwdist)
library(betareg)

args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  file.path("vignettes", "articles", "gkwreg-vs-betareg-results.rds")
}

# Design ----------------------------------------------------------------------

# 5 scenarios x 2 training sizes x 200 replicates x 5 fast methods, plus the
# five-parameter family in the first 50 replicates of each cell (its fits take
# about a second each): 10500 fits. 200 replicates give Monte Carlo standard
# errors near 0.001 for paired differences of the test log-score.
design <- list(
  n_train = c(100L, 500L),
  n_test = 1000L,
  n_rep = 200L,
  n_rep_gkw = 50L,
  n_check = 20000L,
  seed = 20261L,
  x = "Uniform(-1, 1)"
)

# Parameters of the GKw distribution (gkwdist parameterization) as functions
# of the covariate. The Beta scenarios use Beta(shape1 = gamma,
# shape2 = delta + 1); S1 is Beta with mean mu and precision phi.
scenarios <- list(
  S1 = list(
    label = "Beta, mean-precision",
    dgp = paste(
      "Beta: logit(mu) = 0.3 + 0.8 x, log(phi) = 2.5 + 0.5 x;",
      "gamma = mu phi, delta = (1 - mu) phi - 1"
    ),
    correct = "betareg",
    par = function(x) {
      mu <- plogis(0.3 + 0.8 * x)
      phi <- exp(2.5 + 0.5 * x)
      list(alpha = 1, beta = 1, gamma = mu * phi,
           delta = (1 - mu) * phi - 1, lambda = 1)
    }
  ),
  S2 = list(
    label = "Beta, log-linear shapes",
    dgp = "Beta: log(gamma) = 0.8 + 0.6 x, log(delta) = 1.0 - 0.5 x",
    correct = c("beta", "mc"),
    par = function(x) {
      list(alpha = 1, beta = 1, gamma = exp(0.8 + 0.6 * x),
           delta = exp(1.0 - 0.5 * x), lambda = 1)
    }
  ),
  S3 = list(
    label = "Kumaraswamy",
    dgp = "Kw: log(alpha) = 0.7 + 0.5 x, log(beta) = 1.0 - 0.6 x",
    correct = c("kw", "ekw"),
    par = function(x) {
      list(alpha = exp(0.7 + 0.5 * x), beta = exp(1.0 - 0.6 * x),
           gamma = 1, delta = 0, lambda = 1)
    }
  ),
  S4 = list(
    label = "Exponentiated Kumaraswamy",
    dgp = "EKw: log(alpha) = 0.7 + 0.5 x, log(beta) = 1.0 - 0.6 x, lambda = 4",
    correct = "ekw",
    par = function(x) {
      list(alpha = exp(0.7 + 0.5 * x), beta = exp(1.0 - 0.6 * x),
           gamma = 1, delta = 0, lambda = 4)
    }
  ),
  S5 = list(
    label = "Generalized Kumaraswamy",
    dgp = paste(
      "GKw: log(alpha) = 0.5 + 0.5 x, log(beta) = 0.5 - 0.5 x,",
      "gamma = 2, delta = 1.5, lambda = 2"
    ),
    correct = "gkw",
    par = function(x) {
      list(alpha = exp(0.5 + 0.5 * x), beta = exp(0.5 - 0.5 * x),
           gamma = 2, delta = 1.5, lambda = 2)
    }
  )
)

# Methods: betareg with logit mean link and log precision link; gkwreg
# families with the default log link for every parameter. Both linear
# predictors with x; third and later parameters intercept-only.
methods <- list(
  betareg = list(label = "betareg", formula = y ~ x | x),
  beta = list(label = "gkwreg beta", formula = y ~ x | x),
  kw = list(label = "gkwreg kw", formula = y ~ x | x),
  ekw = list(label = "gkwreg ekw", formula = y ~ x | x | 1),
  mc = list(label = "gkwreg mc", formula = y ~ x | x | 1),
  gkw = list(label = "gkwreg gkw", formula = y ~ x | x | 1 | 1 | 1)
)

# Data generation -------------------------------------------------------------

# Responses from gkwdist::rgkw, which covers every scenario
r_scenario <- function(p, n) {
  rgkw(n, p$alpha, p$beta, p$gamma, p$delta, p$lambda)
}

# CDF and log-density of the data-generating process
p_scenario <- function(y, p) {
  pgkw(y, p$alpha, p$beta, p$gamma, p$delta, p$lambda)
}
logd_scenario <- function(y, p) {
  dgkw(y, p$alpha, p$beta, p$gamma, p$delta, p$lambda, log = TRUE)
}

# Mean of the data-generating process: E(Y) is the integral of 1 - F on (0, 1)
mean_scenario <- function(p, n) {
  p <- lapply(p, rep_len, length.out = n)
  vapply(seq_len(n), function(i) {
    stats::integrate(
      function(y) {
        1 - pgkw(y, p$alpha[i], p$beta[i], p$gamma[i], p$delta[i],
                 p$lambda[i])
      },
      lower = 0, upper = 1, rel.tol = 1e-10
    )$value
  }, numeric(1))
}

# Checks of the data-generating processes -------------------------------------

# Each scenario: probability integral transform uniform (KS), no ties, no
# rounding, responses strictly inside (0, 1)
dgp_checks <- do.call(rbind, lapply(names(scenarios), function(s) {
  set.seed(design$seed)
  x <- runif(design$n_check, -1, 1)
  p <- scenarios[[s]]$par(x)
  y <- r_scenario(p, length(x))
  data.frame(
    scenario = s,
    ks_p = stats::ks.test(p_scenario(y, p), "punif")$p.value,
    tied = mean(duplicated(y)),
    rounded = mean(y == signif(y, 6)),
    min = min(y),
    max = max(y)
  )
}))
stopifnot(
  dgp_checks$ks_p > 0.01,
  dgp_checks$tied < 0.01,
  dgp_checks$rounded < 0.01,
  dgp_checks$min > 0,
  dgp_checks$max < 1
)

# The numerical mean equals the closed form of the Beta scenarios
local({
  x <- seq(-1, 1, length.out = 21)
  for (s in c("S1", "S2")) {
    p <- scenarios[[s]]$par(x)
    closed <- p$gamma / (p$gamma + p$delta + 1)
    stopifnot(max(abs(mean_scenario(p, length(x)) - closed)) < 1e-8)
  }
})

# One fit ---------------------------------------------------------------------

# Evaluate an expression, collecting warnings and timing it; errors give NULL
quiet_fit <- function(expr) {
  n_warn <- 0L
  elapsed <- system.time(
    fit <- withCallingHandlers(
      tryCatch(expr, error = function(e) NULL),
      warning = function(w) {
        n_warn <<- n_warn + 1L
        invokeRestart("muffleWarning")
      }
    ),
    gcFirst = FALSE
  )[["elapsed"]]
  list(fit = fit, warned = n_warn > 0L, time = elapsed)
}

# Row of results of one method on one replicate
empty_row <- function() {
  data.frame(
    error = TRUE, converged = NA, boundary = NA, weak = NA, se_finite = NA,
    warned = NA, time = NA_real_, loglik = NA_real_, aic = NA_real_,
    rmse_y = NA_real_, rmse_mean = NA_real_, logscore = NA_real_,
    refit_gap = NA_real_
  )
}

# Test metrics from the predicted means and the predicted log-densities
test_metrics <- function(row, mean_hat, logd_hat, test, mean_true) {
  row$rmse_y <- sqrt(mean((test$y - mean_hat)^2))
  row$rmse_mean <- sqrt(mean((mean_true - mean_hat)^2))
  row$logscore <- mean(logd_hat)
  row
}

fit_gkwreg <- function(family, formula, train, test, mean_true) {
  row <- empty_row()
  res <- quiet_fit(gkwreg(formula, data = train, family = family))
  fit <- res$fit
  row$time <- res$time
  if (is.null(fit)) {
    return(row)
  }
  row$error <- FALSE
  row$warned <- res$warned
  row$converged <- isTRUE(fit$convergence)
  row$boundary <- isTRUE(fit$boundary)
  row$weak <- any(fit$weak %in% TRUE)
  row$se_finite <- !is.null(fit$se) && all(is.finite(fit$se))
  row$loglik <- as.numeric(logLik(fit))
  row$aic <- AIC(fit)
  # predict() on the training data reproduces the fitted values, including
  # the positions of means that could not be computed
  mean_train <- suppressWarnings(predict(fit, newdata = train))
  gap <- abs(mean_train - fitted(fit))
  row$refit_gap <- if (identical(is.na(mean_train), is.na(fitted(fit)))) {
    max(0, gap, na.rm = TRUE)
  } else {
    Inf
  }
  mean_hat <- suppressWarnings(predict(fit, newdata = test))
  dens <- predict(fit, newdata = test, type = "density", at = test$y,
                  elementwise = TRUE)
  test_metrics(row, mean_hat, log(dens), test, mean_true)
}

fit_betareg <- function(formula, train, test, mean_true) {
  row <- empty_row()
  res <- quiet_fit(
    betareg(formula, data = train, link = "logit", link.phi = "log")
  )
  fit <- res$fit
  row$time <- res$time
  if (is.null(fit)) {
    return(row)
  }
  row$error <- FALSE
  row$warned <- res$warned
  row$converged <- isTRUE(fit$converged)
  row$boundary <- FALSE
  row$weak <- FALSE
  row$se_finite <- all(is.finite(sqrt(diag(vcov(fit)))))
  row$loglik <- as.numeric(logLik(fit))
  row$aic <- AIC(fit)
  # Beta density with shapes mu * phi and (1 - mu) * phi
  mu <- predict(fit, newdata = test, type = "response")
  phi <- predict(fit, newdata = test, type = "precision")
  logd <- dbeta(test$y, mu * phi, (1 - mu) * phi, log = TRUE)
  test_metrics(row, mu, logd, test, mean_true)
}

# One replicate ---------------------------------------------------------------

# Seed of a replicate: distinct for every scenario, training size and
# replicate
replicate_seed <- function(s, n, rep) {
  design$seed + 1000000L * match(s, names(scenarios)) +
    1000L * match(n, design$n_train) + rep
}

# Same training and test sets for all methods
run_replicate <- function(s, n, rep) {
  sc <- scenarios[[s]]
  set.seed(replicate_seed(s, n, rep))
  x_train <- runif(n, -1, 1)
  train <- data.frame(x = x_train, y = r_scenario(sc$par(x_train), n))
  x_test <- runif(design$n_test, -1, 1)
  p_test <- sc$par(x_test)
  test <- data.frame(x = x_test, y = r_scenario(p_test, design$n_test))
  mean_true <- mean_scenario(p_test, design$n_test)
  oracle <- mean(logd_scenario(test$y, p_test))

  use <- setdiff(names(methods), if (rep > design$n_rep_gkw) "gkw")
  rows <- lapply(use, function(m) {
    row <- if (m == "betareg") {
      fit_betareg(methods[[m]]$formula, train, test, mean_true)
    } else {
      fit_gkwreg(m, methods[[m]]$formula, train, test, mean_true)
    }
    cbind(
      data.frame(scenario = s, n = n, rep = rep, method = m,
                 oracle = oracle),
      row
    )
  })
  do.call(rbind, rows)
}

# Run -------------------------------------------------------------------------

cores <- as.integer(Sys.getenv("GKWREG_SIM_CORES", "4"))
if (.Platform$OS.type == "windows") cores <- 1L

tasks <- expand.grid(
  rep = seq_len(design$n_rep), n = design$n_train, s = names(scenarios),
  stringsAsFactors = FALSE
)

# No two replicates share a seed
stopifnot(!anyDuplicated(replicate_seed(tasks$s, tasks$n, tasks$rep)))

# A replicate run twice gives identical results, timings aside
local({
  a <- run_replicate("S3", 100L, 1L)
  b <- run_replicate("S3", 100L, 1L)
  a$time <- b$time <- NULL
  stopifnot(identical(a, b))
})

started <- Sys.time()
pieces <- parallel::mclapply(
  seq_len(nrow(tasks)),
  function(i) run_replicate(tasks$s[i], tasks$n[i], tasks$rep[i]),
  mc.cores = cores
)
run_minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
stopifnot(all(vapply(pieces, is.data.frame, logical(1))))
results <- do.call(rbind, pieces)
rownames(results) <- NULL

# predict(newdata = training data) equals fitted() in every gkwreg fit
is_gkwreg <- results$method != "betareg" & !results$error
stopifnot(
  all(is.finite(results$refit_gap[is_gkwreg])),
  max(results$refit_gap[is_gkwreg]) < 1e-10
)

# Store -----------------------------------------------------------------------

design$scenarios <- lapply(scenarios, function(sc) {
  sc[c("label", "dgp", "correct")]
})
design$methods <- lapply(methods, function(m) {
  list(label = m$label, formula = deparse(m$formula))
})

sim <- list(
  results = results,
  design = design,
  dgp_checks = dgp_checks,
  max_refit_gap = max(results$refit_gap[is_gkwreg]),
  run_minutes = run_minutes,
  cores = cores,
  gkwreg_version = as.character(packageVersion("gkwreg")),
  gkwdist_version = as.character(packageVersion("gkwdist")),
  betareg_version = as.character(packageVersion("betareg")),
  r_version = R.version.string,
  date = as.character(Sys.Date())
)
saveRDS(sim, out_file, compress = "xz")
message(sprintf(
  "%d fits in %.1f minutes on %d cores; results in %s",
  nrow(results), run_minutes, cores, out_file
))
