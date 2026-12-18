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

# Inverse link with the lower bound of 1e-10 used for every parameter.
oracle_linkinv <- function(eta, link, scale) {
  value <- switch(link,
    log = exp(eta),
    logit = scale / (1 + exp(-eta)),
    stop("oracle supports the log and logit links only, not '", link, "'")
  )
  pmax(value, 1e-10)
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

# Gradient of the negative log-likelihood at the estimate (zero at an optimum).
oracle_grad <- function(fit) {
  design <- oracle_design(fit)
  numDeriv::grad(function(b) -oracle_loglik(fit, b, design), unname(coef(fit)))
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
