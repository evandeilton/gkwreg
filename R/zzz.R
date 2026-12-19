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

#' gkwreg: generalized Kumaraswamy regression models for bounded data
#'
#' Maximum likelihood regression for responses in the open interval (0, 1)
#' with the generalized Kumaraswamy distribution and its sub-families
#' (beta-Kumaraswamy, Kumaraswamy-Kumaraswamy, exponentiated Kumaraswamy,
#' McDonald, Kumaraswamy and beta). Every modeled parameter has its own
#' linear predictor and link function.
#'
#' The fitting function is \code{\link{gkwreg}}, with settings in
#' \code{\link{gkw_control}}. Fitted models have methods for
#' \code{summary}, \code{predict}, \code{residuals}, \code{plot},
#' \code{anova} and the other standard generics listed in
#' \code{\link{gkwreg}}. The distribution functions are in package
#' \pkg{gkwdist}.
#'
#' @references
#' Lopes, J. E., & Bonat, W. H. (2026). gkwreg: An R Package for Generalized
#' Kumaraswamy Regression Models for Bounded Data. \emph{Journal of Open
#' Source Software}, \strong{11}(117), 8991. \doi{10.21105/joss.08991}
#'
#' @keywords internal
"_PACKAGE"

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
