# Independent reference values for fitted gkwreg models. Everything is rebuilt
# from coef(), the formula and the data; the density comes from gkwdist and the
# derivatives from numDeriv.

# Model frame and one design matrix per modeled parameter. Formula part i
# belongs to the i-th modeled parameter; missing parts are intercept-only.
oracle_design <- function(fit, data = eval(fit$call$data, environment(fit$formula))) {
  f <- Formula::as.Formula(fit$formula)
  mf <- stats::model.frame(f, data = data)
  n_parts <- length(f)[2]
  modeled <- setdiff(fit$param_names, names(fit$fixed_params))
  X <- lapply(seq_along(modeled), function(i) {
    if (i <= n_parts) {
      stats::model.matrix(f, data = mf, rhs = i)
    } else {
      matrix(1, nrow(mf), 1, dimnames = list(NULL, "(Intercept)"))
    }
  })
  names(X) <- modeled
  list(y = as.numeric(stats::model.response(mf)), X = X)
}

# Inverse link: exp() for the log link; the bounded links are a distribution
# function of eta times the upper bound `scale`.
oracle_linkinv <- function(eta, link, scale) {
  switch(link,
    log = exp(eta),
    logit = scale / (1 + exp(-eta)),
    probit = scale * stats::pnorm(eta),
    cauchy = scale * (0.5 + atan(eta) / pi),
    cloglog = -scale * expm1(-exp(eta)),
    stop("oracle does not support the '", link, "' link")
  )
}

# n x 5 matrix of per-observation parameters at the coefficient vector `par`.
oracle_params <- function(fit, par = coef(fit), design = oracle_design(fit)) {
  n <- length(design$y)
  # Family-fixed values: delta = 0, every other parameter = 1.
  out <- cbind(alpha = rep(1, n), beta = 1, gamma = 1, delta = 0, lambda = 1)
  # Coefficients are ordered by parameter and named "<parameter>:<term>".
  owner <- sub(":.*$", "", names(coef(fit)))
  for (p in names(design$X)) {
    eta <- drop(design$X[[p]] %*% par[owner == p])
    out[, p] <- oracle_linkinv(eta, fit$link[[p]], fit$link_scale[[p]])
  }
  out
}

# Log-likelihood as the sum of gkwdist log-densities.
oracle_loglik <- function(fit, par = coef(fit), design = oracle_design(fit)) {
  p <- oracle_params(fit, par, design)
  sum(gkwdist::dgkw(design$y,
    alpha = p[, "alpha"], beta = p[, "beta"], gamma = p[, "gamma"],
    delta = p[, "delta"], lambda = p[, "lambda"], log = TRUE
  ))
}

# Numerical gradient of the negative log-likelihood at `par` (zero at an
# optimum).
oracle_grad <- function(fit, par = unname(coef(fit))) {
  design <- oracle_design(fit)
  numDeriv::grad(function(b) -oracle_loglik(fit, b, design), par)
}

# Coefficient vector that does not depend on the optimizer: 0.1 for every
# coefficient. With |x| <= 1 the log-link parameters lie in [1, 1.23],
# moderate values in every family.
oracle_par <- function(fit) {
  rep(0.1, length(coef(fit)))
}

# Modeled parameters of each family, in formula-part order.
oracle_modeled <- list(
  kw = c("alpha", "beta"),
  beta = c("gamma", "delta"),
  ekw = c("alpha", "beta", "lambda"),
  mc = c("gamma", "delta", "lambda"),
  kkw = c("alpha", "beta", "delta", "lambda"),
  bkw = c("alpha", "beta", "gamma", "delta"),
  gkw = c("alpha", "beta", "gamma", "delta", "lambda")
)

# A gkwreg object for y ~ x | x whose objective and gradient are evaluated at
# chosen coefficients: one optimizer iteration from zero, no standard errors.
oracle_object <- function(family, data, link = NULL, link_scale = NULL) {
  start <- stats::setNames(list(c(0, 0)), oracle_modeled[[family]][1L])
  suppressWarnings(gkwreg(y ~ x | x,
    data = data, family = family, link = link, link_scale = link_scale,
    control = gkw_control(start = start, maxit = 1, hessian = FALSE)
  ))
}

# The fit with its coefficients replaced by `par`: stored per-observation
# quantities are dropped or recomputed, so that every method evaluates at `par`.
oracle_at <- function(fit, par, data) {
  fit$coefficients[] <- par
  fit$parameter_vectors <- NULL
  fit$fitted.values <- predict(fit, newdata = data)
  fit
}

# Covariance matrix as the inverse numerical Hessian of the negative
# log-likelihood at the estimate.
oracle_vcov <- function(fit) {
  design <- oracle_design(fit)
  h <- numDeriv::hessian(function(b) -oracle_loglik(fit, b, design), unname(coef(fit)))
  solve(h)
}

# Standard errors from the oracle covariance matrix.
oracle_se <- function(fit) {
  sqrt(diag(oracle_vcov(fit)))
}

# Simulate n responses from `family` with alpha/gamma and beta/delta (the first
# two modeled parameters) depending on x through log-linear predictors.
oracle_sim <- function(family, n = 400, seed = 2026) {
  set.seed(seed)
  x <- runif(n, -1, 1)
  a <- exp(0.6 + 0.3 * x)
  b <- exp(0.9 - 0.4 * x)
  y <- switch(family,
    kw = gkwdist::rkw(n, alpha = a, beta = b),
    beta = gkwdist::rbeta_(n, gamma = a, delta = b),
    ekw = gkwdist::rekw(n, alpha = a, beta = b, lambda = 1.5),
    mc = gkwdist::rmc(n, gamma = a, delta = b, lambda = 1.5),
    kkw = gkwdist::rkkw(n, alpha = a, beta = b, delta = 1, lambda = 3),
    bkw = gkwdist::rbkw(n, alpha = a, beta = b, gamma = 1.5, delta = 1.5),
    gkw = gkwdist::rgkw(n, alpha = a, beta = b, gamma = 1.5, delta = 3, lambda = 2)
  )
  data.frame(y = y, x = x)
}

# Row-wise integral over (0, 1) of g(y) times the gkwdist density at the
# oracle parameters, by adaptive quadrature.
oracle_expect <- function(fit, g, params = oracle_params(fit)) {
  vapply(seq_len(nrow(params)), function(i) {
    p <- params[i, ]
    stats::integrate(
      function(y) {
        g(y, i) * gkwdist::dgkw(y, p[["alpha"]], p[["beta"]], p[["gamma"]],
          p[["delta"]], p[["lambda"]]
        )
      },
      lower = 0, upper = 1, rel.tol = 1e-12, subdivisions = 500L
    )$value
  }, numeric(1))
}

# Mean of the response: integral of y f(y).
oracle_mean <- function(fit) {
  oracle_expect(fit, function(y, i) y)
}

# Variance of the response: integral of (y - mean)^2 f(y).
oracle_var <- function(fit) {
  mu <- oracle_mean(fit)
  oracle_expect(fit, function(y, i) (y - mu[i])^2)
}

# d, p or q function of the family itself (dkw, pbeta_, qmc, ...) at the
# columns of `params` that the family uses.
oracle_dist <- function(prefix, family, x, params, ...) {
  arg_names <- oracle_modeled[[family]]
  fun <- getExportedValue(
    "gkwdist", paste0(prefix, if (family == "beta") "beta_" else family)
  )
  args <- lapply(arg_names, function(a) params[, a])
  names(args) <- arg_names
  do.call(fun, c(list(x), args, list(...)))
}
