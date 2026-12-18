# Fitted log-likelihood, gradient and standard errors against an independent
# reference (gkwdist density, numDeriv derivatives); see helper-oracle.R.

# Each family compiles its TMB template at first use (about 30 s each).
skip_on_cran()
skip_if_not_installed("numDeriv")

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

for (fam in c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")) {
  test_that(paste0("fit matches the oracle for family '", fam, "'"), {
    oracle_data <- oracle_sim(fam)
    fit <- suppressWarnings(
      gkwreg(y ~ x | x, data = oracle_data, family = fam)
    )
    expect_true(fit$convergence)

    # The reported log-likelihood is the sum of gkwdist log-densities, to a
    # relative error of 1e-10.
    ref_loglik <- oracle_loglik(fit)
    expect_lt(abs(fit$loglik - ref_loglik), 1e-10 * max(1, abs(ref_loglik)))

    # The stored per-observation parameters are the inverse links of coef(),
    # with the fixed parameters at their family values.
    stored <- do.call(cbind, fit$parameter_vectors)
    expect_identical(colnames(stored), paste0(colnames(oracle_params(fit)), "Vec"))
    expect_lt(max(abs(stored - oracle_params(fit))), 1e-10)

    # The template gradient equals the numerical gradient of the oracle; the
    # tolerance covers the numDeriv error (differences are of order 1e-7).
    num_grad <- oracle_grad(fit)
    ad_grad <- as.numeric(fit$tmb_object$gr(unname(coef(fit))))
    expect_lt(max(abs(ad_grad - num_grad)), 1e-5)

    # Score and standard errors are checked where the likelihood determines
    # every coefficient well; kkw, bkw and gkw have nearly flat directions.
    if (fam %in% c("kw", "beta", "ekw", "mc")) {
      se <- oracle_se(fit)

      # Standard errors agree with the inverse numerical Hessian.
      expect_lt(max(abs(fit$se / se - 1)), 1e-3)

      # The estimate is within 1% of a standard error of the stationary point:
      # the Newton step H^{-1} g is compared with the standard errors.
      newton_step <- oracle_vcov(fit) %*% num_grad
      expect_lt(max(abs(newton_step) / se), 1e-2)
    }
  })
}

# kkw (gamma = 1) and bkw (lambda = 1) are special cases of gkw: the gkw
# objective at their estimates equals their log-likelihood.
test_that("gkw objective reproduces the kkw and bkw log-likelihoods", {
  nested_data <- oracle_sim("gkw", n = 300)
  fits <- lapply(c(gkw = "gkw", kkw = "kkw", bkw = "bkw"), function(f) {
    suppressWarnings(gkwreg(y ~ x | x, data = nested_data, family = f))
  })
  nll <- fits$gkw$tmb_object$fn
  b <- unname(coef(fits$bkw))
  k <- unname(coef(fits$kkw))
  # Coefficient order in gkw: alpha (2), beta (2), gamma, delta, lambda.
  expect_lt(abs(-nll(c(b, 0)) - fits$bkw$loglik), 1e-8)
  expect_lt(abs(-nll(c(k[1:4], 0, k[5:6])) - fits$kkw$loglik), 1e-8)
})
