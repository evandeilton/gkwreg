#' Design Matrices of the Rows Used in the Fit
#'
#' @param object An object of class \code{"gkwreg"}.
#' @return Named list with one design matrix per modeled parameter. They come
#'   from the TMB object, which has them whatever the arguments \code{x},
#'   \code{y} and \code{model}.
#' @noRd
.gkw_fit_designs <- function(object) {
  data <- object$tmb_object$env$data
  if (is.null(data$weighted)) {
    stop("the object does not have the data of the fit; ",
      "refit the model with this version of gkwreg",
      call. = FALSE
    )
  }
  params <- object$param_names
  stats::setNames(
    lapply(match(params, .gkw_all_params), function(k) data[[paste0("X", k)]]),
    params
  )
}


#' Scores of the Observations
#'
#' @param object An object of class \code{"gkwreg"}.
#' @return A matrix with one row per observation of the fit and one column per
#'   coefficient: the gradient of the log-density at the estimates, times the
#'   weight. Rows with zero weight are zero.
#' @noRd
.gkw_scores <- function(object) {
  X <- .gkw_fit_designs(object)
  by_predictor <- .gkw_closed_form(
    object$family, X, object$tmb_object$env$data$y, object$link,
    object$link_scale
  )(object$coefficients, 1L, scores = TRUE)$scores
  scores <- do.call(cbind, lapply(names(X), function(p) {
    by_predictor[, match(p, .gkw_all_params)] * X[[p]]
  }))

  # Weights as given; the fit has the rows with positive weight only
  w <- object$weights
  if (!is.null(w)) {
    positive <- w > 0
    fitted_rows <- scores * w[positive]
    scores <- matrix(0, length(w), ncol(scores))
    scores[positive, ] <- fitted_rows
  }

  labels <- names(object$y)
  if (is.null(labels)) labels <- rownames(object$model)
  if (length(labels) != nrow(scores)) labels <- NULL
  dimnames(scores) <- list(labels, names(object$coefficients))
  scores
}


#' @title Robust and clustered standard errors
#'
#' @description
#' Methods for the generics \code{\link[sandwich]{estfun}} and
#' \code{\link[sandwich]{bread}} of package \pkg{sandwich}. With them,
#' \code{\link[sandwich]{sandwich}} and \code{\link[sandwich]{vcovCL}} compute
#' robust and clustered covariance matrices of the coefficients.
#'
#' @param x An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @details
#' Let \eqn{s_i} be the gradient of \eqn{\log f(y_i)} with respect to the
#' coefficients at the estimates, \eqn{w_i} the weight of observation \eqn{i}
#' (1 without \code{weights}) and \eqn{V} the matrix \code{vcov(x)}. Then
#' \code{sandwich(x)} is
#' \deqn{V \left(\sum_i w_i^2 s_i s_i^\top\right) V.}{V (sum_i w_i^2 s_i s_i') V.}
#' It is a consistent estimate of the covariance of the estimates when the
#' observations are independent, also if the fitted distribution is not the
#' true one. The coefficients are then those of the distribution of the family
#' closest to the true one in Kullback-Leibler divergence.
#'
#' \subsection{Weights}{
#' The sandwich estimator treats each row as one independent unit, which is
#' right for sampling weights: multiplying all weights by a constant does not
#' change it. Stratification and finite population corrections are not taken
#' into account. For frequency weights, where a weight \eqn{m} stands for
#' \eqn{m} independent observations, use \code{vcov()}, or repeat the rows
#' and fit without weights. \code{\link[sandwich]{vcovOPG}} is not valid with
#' weights.
#'
#' Rows with zero weight have zero scores. They do not change
#' \code{sandwich(x)}, but \code{vcovCL()} counts them, and clusters made of
#' them only, in its small-sample factors.
#' }
#'
#' \subsection{Clusters}{
#' Give \code{cluster} as a vector or data frame with one value per row of the
#' data, after \code{subset}. Rows with missing values removed by the fit are
#' removed from it as well. A formula such as \code{~ id} is not reliable when
#' the data have missing values: \pkg{sandwich} may remove other rows than the
#' fit did.
#' }
#'
#' \subsection{Other functions of \pkg{sandwich}}{
#' \code{\link[sandwich]{vcovHC}} and the types \code{"HC2"} and \code{"HC3"}
#' of \code{vcovCL()} are defined for models with one linear predictor and
#' stop with an error. \code{\link[sandwich]{vcovBS}} and \code{vcovJK()}
#' resample the rows of \code{data} and replace \code{subset}: do not use them
#' for a fit with \code{subset}, with missing values or with zero weights,
#' where the result can be wrong without a warning.
#' }
#'
#' \subsection{Weakly identified models}{
#' When a parameter is at the boundary of the parameter space or weakly
#' identified (see \code{\link{gkwreg}}), the scores are close to zero in the
#' direction that the data do not determine, and the sandwich standard errors
#' can be far too small. \code{bread()} gives a warning. It judges weak
#' identification with the weights divided by their mean, so \code{x$weak} can
#' differ.
#' }
#'
#' @return
#' \describe{
#'   \item{\code{estfun}}{A matrix with one row per observation of the fit,
#'     \eqn{w_i s_i}, and one column per coefficient.}
#'   \item{\code{bread}}{The matrix \eqn{n V}, with \eqn{n} the number of rows
#'     of \code{estfun(x)}. It is \code{NA} when \code{vcov(x)} is, and an
#'     error for a fit with \code{hessian = FALSE}.}
#' }
#'
#' @references
#' White, H. (1982). Maximum likelihood estimation of misspecified models.
#' \emph{Econometrica}, \strong{50}(1), 1--25. \doi{10.2307/1912526}
#'
#' Zeileis, A. (2006). Object-oriented computation of sandwich estimators.
#' \emph{Journal of Statistical Software}, \strong{16}(9), 1--16.
#' \doi{10.18637/jss.v016.i09}
#'
#' Zeileis, A., Köll, S., & Graham, N. (2020). Various versatile variances: An
#' object-oriented implementation of clustered covariances in R. \emph{Journal
#' of Statistical Software}, \strong{95}(1), 1--36.
#' \doi{10.18637/jss.v095.i01}
#'
#' @seealso \code{\link{vcov.gkwreg}}, \code{\link{weights.gkwreg}},
#'   \code{\link[lmtest]{coeftest}}.
#'
#' @examplesIf requireNamespace("sandwich", quietly = TRUE)
#' # Repeated measurements of 31 patients
#' data(retinal)
#' fit <- gkwreg(Gas ~ LogT + LogT2 + Level, data = retinal, family = "kw")
#'
#' # Model-based, robust and clustered standard errors
#' by_patient <- sandwich::vcovCL(fit, cluster = retinal$ID)
#' cbind(
#'   model = sqrt(diag(vcov(fit))),
#'   robust = sqrt(diag(sandwich::sandwich(fit))),
#'   by_patient = sqrt(diag(by_patient))
#' )
#'
#' # z tests with the clustered covariance matrix
#' if (requireNamespace("lmtest", quietly = TRUE)) {
#'   lmtest::coeftest(fit, vcov. = by_patient, df = Inf)
#' }
#'
#' @name estfun.gkwreg
#' @aliases bread.gkwreg
NULL


#' @rdname estfun.gkwreg
#' @method estfun gkwreg
#' @exportS3Method sandwich::estfun
estfun.gkwreg <- function(x, ...) {
  .gkw_scores(x)
}


#' @rdname estfun.gkwreg
#' @method bread gkwreg
#' @exportS3Method sandwich::bread
bread.gkwreg <- function(x, ...) {
  if (is.null(x$vcov)) {
    stop("the covariance matrix is not available; ",
      "refit the model with hessian = TRUE",
      call. = FALSE
    )
  }
  # Weak identification as in gkwreg(), with the weights divided by their mean:
  # the sandwich estimator does not depend on their scale
  scale <- .gkw_weight_scale(x$weights)
  weak <- .gkw_predictor_se(.gkw_fit_designs(x), x$vcov * scale) >= .gkw_weak_se
  if (isTRUE(x$boundary) || any(weak, na.rm = TRUE)) {
    warning(
      "A parameter is at the boundary or weakly identified: sandwich ",
      "standard errors can be far too small.",
      call. = FALSE
    )
  }
  # sandwich() divides by the rows of estfun(), zero weights included, which
  # nobs() does not count
  length(x$fitted.values) * x$vcov
}
