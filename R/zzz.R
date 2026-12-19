utils::globalVariables(c(
  "log", "log_scale",
  "::", ":::", "x", "Theoretical", "Empirical",
  "value", "loglik", "model_label", "metric", "y", "Type", "Deviation", "object",
  "p_empirical", "p_theoretical", "statistic", "type", "Residual", "Family",
  "Value", "Criterion", "Parameter", "dbeta_", "dbkw", "dekw", "dgkw", "dkkw",
  "dkw", "dmc", "pbeta_", "pbkw", "pekw", "pgkw", "pkkw", "pkw", "pmc", "qbeta_",
  "qbkw", "qekw", "qgkw", "qkkw", "qkw", "qmc", "rbeta_", "rbkw", "rekw", "rgkw",
  "rkkw", "rkw", "rmc", "quantile"
))

## usethis namespace: start
#' @import graphics
#' @import gkwdist
#' @importFrom utils globalVariables
#' @useDynLib gkwreg, .registration = TRUE
## usethis namespace: end
NULL


# Unload the compiled model with the namespace
.onUnload <- function(libpath) {
  library.dynam.unload("gkwreg", libpath)
}
