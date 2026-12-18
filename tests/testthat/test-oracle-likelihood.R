# Template objective, gradient and standard errors against an independent
# reference (gkwdist density, numDeriv derivatives); see helper-oracle.R.

# Each family compiles its TMB template at first use (about 30 s each).
skip_on_cran()
skip_if_not_installed("numDeriv")

for (fam in c("kw", "beta", "ekw", "mc", "kkw", "bkw", "gkw")) {
  test_that(paste0("likelihood matches the oracle for family '", fam, "'"), {
    oracle_data <- oracle_sim(fam)
    fit <- suppressWarnings(
      gkwreg(y ~ x | x, data = oracle_data, family = fam)
    )

    # At a fixed coefficient vector the template objective is minus the sum
    # of gkwdist log-densities, to a relative error of 1e-8.
    par <- oracle_par(fit)
    ref_loglik <- oracle_loglik(fit, par)
    expect_lt(
      abs(fit$tmb_object$fn(par) + ref_loglik), 1e-8 * max(1, abs(ref_loglik))
    )

    # There the template gradient equals the numerical gradient of the
    # oracle; the tolerance covers the numDeriv error.
    num_grad <- oracle_grad(fit, par)
    ad_grad <- as.numeric(fit$tmb_object$gr(par))
    expect_lt(max(abs(ad_grad - num_grad)), 1e-5)

    # The stored per-observation parameters are the inverse links of coef(),
    # with the fixed parameters at their family values.
    stored <- do.call(cbind, fit$parameter_vectors)
    ref_params <- oracle_params(fit)
    expect_identical(colnames(stored), paste0(colnames(ref_params), "Vec"))
    expect_lt(max(abs(stored - ref_params) / pmax(abs(ref_params), 1)), 1e-12)

    # Convergence, log-likelihood, score and standard errors at the estimate
    # are checked where the likelihood determines every coefficient well;
    # kkw, bkw and gkw have nearly flat directions.
    if (fam %in% c("kw", "beta", "ekw", "mc")) {
      expect_true(fit$convergence)

      ref_fit <- oracle_loglik(fit)
      expect_lt(abs(fit$loglik - ref_fit), 1e-8 * max(1, abs(ref_fit)))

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

# kkw (gamma = 1) and bkw (lambda = 1) are special cases of gkw: with the
# log-link coefficient of gamma or lambda at 0, the gkw objective equals
# theirs at the same remaining coefficients.
test_that("gkw objective reproduces the kkw and bkw objectives", {
  nested_data <- oracle_sim("gkw", n = 300)
  nll <- lapply(c(gkw = "gkw", kkw = "kkw", bkw = "bkw"), function(f) {
    suppressWarnings(gkwreg(y ~ x | x, data = nested_data, family = f))$tmb_object$fn
  })
  # Coefficient order in gkw: alpha (2), beta (2), gamma, delta, lambda.
  ab <- c(0.1, 0.1, 0.1, 0.1)
  bkw_value <- nll$bkw(c(ab, 0.2, -0.3))
  kkw_value <- nll$kkw(c(ab, -0.3, 0.2))
  expect_lt(abs(nll$gkw(c(ab, 0.2, -0.3, 0)) / bkw_value - 1), 1e-8)
  expect_lt(abs(nll$gkw(c(ab, 0, -0.3, 0.2)) / kkw_value - 1), 1e-8)
})
