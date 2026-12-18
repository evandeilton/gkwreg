utils::globalVariables(c(
  "packageVersion", "dev.interactive", "calculateMean", "index", "theoretical",
  "observed", "lower", "upper", "log", "log_scale", "calculateResponseResiduals",
  "::", ":::", ".gkwreg_env", "get_tmb_info", "x", "Theoretical", "Empirical",
  "value", "loglik", "cook_dist", "fitted", "abs_resid", "leverage", "y_obs",
  "linpred", "resid", "model_label", "metric", "y", "Type", "Deviation", "object",
  "p_empirical", "p_theoretical", "statistic", "type", "Residual", "Family",
  "Value", "Criterion", "Parameter", "dbeta_", "dbkw", "dekw", "dgkw", "dkkw",
  "dkw", "dmc", "pbeta_", "pbkw", "pekw", "pgkw", "pkkw", "pkw", "pmc", "qbeta_",
  "qbkw", "qekw", "qgkw", "qkkw", "qkw", "qmc", "rbeta_", "rbkw", "rekw", "rgkw",
  "rkkw", "rkw", "rmc", "modifyList", "quantile", "rnorm", "setNames"
))

## usethis namespace: start
#' @importFrom Rcpp sourceCpp evalCpp
#' @import graphics
#' @import gkwdist
## usethis namespace: end
NULL

#' @useDynLib gkwreg, .registration = TRUE
NULL

