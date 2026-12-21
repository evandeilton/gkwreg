#' @title Predictions from a generalized Kumaraswamy regression model
#'
#' @description
#' Computes means, variances, distribution parameters, linear predictors,
#' densities, probabilities and quantiles of the response from a fitted
#' \code{"gkwreg"} model, for the data of the fit or for new data.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param newdata Optional data frame with the variables of the model formula.
#'   If omitted, predictions are made for the data of the fit;
#'   \code{type = "link"} then requires a model fitted with
#'   \code{model = TRUE} (the default) or \code{x = TRUE}.
#' @param type Character string, the quantity to predict:
#'   \describe{
#'     \item{\code{"response"}}{Mean of the response (default).}
#'     \item{\code{"variance"}}{Variance of the response.}
#'     \item{\code{"link"}}{Linear predictors of the modeled parameters.}
#'     \item{\code{"parameter"}}{The five distribution parameters.}
#'     \item{\code{"alpha"}, \code{"beta"}, \code{"gamma"}, \code{"delta"},
#'       \code{"lambda"}}{One distribution parameter.}
#'     \item{\code{"density"} or \code{"pdf"}}{Density at \code{at}.}
#'     \item{\code{"probability"} or \code{"cdf"}}{Distribution function at
#'       \code{at}.}
#'     \item{\code{"quantile"}}{Quantiles for the probabilities in \code{at}.}
#'   }
#' @param na.action Function that handles missing values in \code{newdata}.
#'   With \code{\link[stats]{na.pass}} (default) rows with missing values give
#'   \code{NA}; with \code{\link[stats]{na.omit}} they are dropped; with
#'   \code{\link[stats]{na.exclude}} they are dropped for the computation and
#'   returned as \code{NA}.
#' @param at Numeric vector of evaluation points for \code{type = "density"}
#'   and \code{"probability"}, or of probabilities for
#'   \code{type = "quantile"}. Default \code{0.5}.
#' @param elementwise Logical. If \code{TRUE}, \code{at} must have one value
#'   per row and value \code{i} is used for row \code{i}. If \code{FALSE},
#'   every value of \code{at} is used for every row. The default \code{NULL}
#'   means \code{TRUE} when \code{length(at)} equals the number of rows and
#'   \code{FALSE} otherwise. Rows are counted in \code{newdata} as supplied;
#'   a value of \code{at} is dropped with its row when \code{na.action}
#'   removes the row.
#' @param ... Not used; any argument passed here is an error.
#'
#' @details
#' Each modeled parameter is the inverse link of its linear predictor,
#' \eqn{\theta_{ij} = g_j^{-1}(x_{ij}^\top b_j)}; parameters not modeled by
#' the family are fixed
#' (\eqn{\gamma = 1}, \eqn{\delta = 0}, \eqn{\lambda = 1} for \code{"kw"}, for
#' example). New data are processed with the terms, factor levels and
#' contrasts of the fit, so that terms such as \code{poly()} use the basis of
#' the fit. A factor level absent from the fit is an error. A row whose
#' parameters are outside the parameter space (a value that is not finite or
#' not positive, as after overflow of an inverse link) gives \code{NA} with a
#' warning for every type that depends on the distribution.
#'
#' The mean and the variance have closed forms for three families:
#' \eqn{E(Y^r) = \beta B(1 + r/\alpha, \beta)} for \code{"kw"},
#' \eqn{E(Y^r) = B(\gamma + r/\lambda, \delta + 1) / B(\gamma, \delta + 1)} for
#' \code{"mc"}, and the moments of the Beta(\eqn{\gamma}, \eqn{\delta + 1})
#' distribution for \code{"beta"}. For the other families they are integrals
#' over \eqn{W \sim Beta(\gamma, \delta + 1)},
#' \deqn{E(Y^r) = E\left[\left\{1 - (1 - W^{1/\lambda})^{1/\beta}
#'   \right\}^{r/\alpha}\right],}
#' computed on the logit of \eqn{W} by the trapezoidal rule or, where it does
#' not converge, by adaptive Gauss-Kronrod quadrature. The same integrals give
#' the variance for \code{"kw"} and \code{"mc"} when it is at most
#' \eqn{10^{-3}} times the squared mean, where the difference
#' \eqn{E(Y^2) - E(Y)^2} loses digits. An integral whose estimated relative
#' error is above \eqn{10^{-8}} gives \code{NA} with a warning.
#'
#' Densities, probabilities and quantiles are those of
#' \code{\link[gkwdist]{dgkw}}, \code{\link[gkwdist]{pgkw}} and
#' \code{\link[gkwdist]{qgkw}} at the predicted parameters.
#'
#' @return
#' \itemize{
#'   \item \code{"response"}, \code{"variance"} and the single-parameter
#'     types: a numeric vector with one value per row.
#'   \item \code{"parameter"}: a data frame with columns \code{alpha},
#'     \code{beta}, \code{gamma}, \code{delta} and \code{lambda}.
#'   \item \code{"link"}: a data frame with one column per modeled parameter.
#'   \item \code{"density"}, \code{"probability"} and \code{"quantile"}: a
#'     numeric vector if \code{elementwise} is \code{TRUE}, otherwise a matrix
#'     with one row per observation and one column per value of \code{at}.
#' }
#'
#' @examples
#' data(FoodExpenditure)
#' fit <- gkwreg(I(food / income) ~ income + persons | persons,
#'   data = FoodExpenditure, family = "kw"
#' )
#'
#' # Means and variances for the data of the fit
#' head(predict(fit))
#' head(predict(fit, type = "variance"))
#'
#' # New data: parameters, mean, quartiles and P(Y <= 0.3)
#' new <- data.frame(income = c(40, 70), persons = c(2, 5))
#' predict(fit, new, type = "parameter")
#' predict(fit, new)
#' predict(fit, new, type = "quantile", at = c(0.25, 0.5, 0.75))
#' predict(fit, new, type = "probability", at = 0.3)
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{fitted.gkwreg}},
#'   \code{\link{residuals.gkwreg}}
#'
#' @keywords models regression predict
#' @importFrom stats predict
#' @method predict gkwreg
#' @export
predict.gkwreg <- function(object, newdata = NULL,
                           type = c(
                             "response", "link", "parameter",
                             "alpha", "beta", "gamma", "delta", "lambda",
                             "variance", "density", "pdf",
                             "probability", "cdf", "quantile"
                           ),
                           na.action = stats::na.pass, at = 0.5,
                           elementwise = NULL, ...) {
  .check_unused_dots(...)
  type <- match.arg(type)
  if (type == "pdf") type <- "density"
  if (type == "cdf") type <- "probability"

  # The fitted means of the data of the fit are stored
  if (is.null(newdata) && type == "response") {
    return(object$fitted.values)
  }

  # Parameters and linear predictors of the rows kept by na.action
  pars <- .gkw_params(object, newdata, na.action, eta = type == "link")
  params <- pars$params
  n <- nrow(params)

  out <- switch(type,
    "response" = .gkw_moments(
      params, object$family,
      warn = "mean", log_params = pars$log_params
    )$mean,
    "variance" = .gkw_moments(
      params, object$family,
      warn = "variance", log_params = pars$log_params
    )$variance,
    "link" = pars$eta,
    "parameter" = params,
    "density" = ,
    "probability" = ,
    "quantile" = {
      if (!is.numeric(at)) {
        stop("'at' must be numeric", call. = FALSE)
      }
      # 'at' is matched to the rows as supplied, before na.action drops any
      n_supplied <- n + length(pars$na.action)
      if (is.null(elementwise)) {
        elementwise <- length(at) == n_supplied
      }
      .warn_outside(params, paste(type, "of the response"), pars$log_params)
      fun <- switch(type,
        "density" = gkwdist::dgkw,
        "probability" = gkwdist::pgkw,
        "quantile" = gkwdist::qgkw
      )
      if (elementwise) {
        if (length(at) != n_supplied) {
          stop("With 'elementwise = TRUE', 'at' must have one value per ",
            "row (", n_supplied, ")",
            call. = FALSE
          )
        }
        if (length(pars$na.action) > 0L) {
          at <- at[-pars$na.action]
        }
        .gkw_dist(fun, at, params, log_params = pars$log_params)
      } else {
        # Every value of 'at' for every row: one column per value
        rows <- rep(seq_len(n), times = length(at))
        matrix(
          .gkw_dist(fun, rep(at, each = n), params[rows, , drop = FALSE],
            log_params = pars$log_params[rows, , drop = FALSE]
          ),
          nrow = n, ncol = length(at), dimnames = list(NULL, as.character(at))
        )
      }
    },
    # Single-parameter types
    as.vector(params[, type])
  )

  # Rows removed by na.exclude are returned as NA
  out <- stats::napredict(pars$na.action, out)

  if (type %in% c("link", "parameter")) as.data.frame(out) else out
}
