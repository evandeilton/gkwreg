#' @title Fitted means of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the fitted means \eqn{E(Y_i)} of the response for the observations
#' used in the fit.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used; any argument passed here is an error.
#'
#' @details
#' The values are the means of the fitted distributions, computed at the
#' estimated coefficients when the model is fitted and stored in
#' \code{object$fitted.values}. They equal
#' \code{predict(object, type = "response")}; see
#' \code{\link{predict.gkwreg}} for the definition of the mean.
#'
#' @return A numeric vector with one value in (0, 1) per observation of the
#'   fit; \code{NA} where the mean cannot be computed.
#'
#' @examples
#' data(FoodExpenditure)
#' fit <- gkwreg(I(food / income) ~ income + persons | persons,
#'   data = FoodExpenditure, family = "kw"
#' )
#' head(fitted(fit))
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{predict.gkwreg}},
#'   \code{\link{residuals.gkwreg}}
#'
#' @keywords methods regression
#' @export
fitted.gkwreg <- function(object, ...) {
  .check_unused_dots(...)
  object$fitted.values
}


#' @title Residuals of a generalized Kumaraswamy regression model
#'
#' @description
#' Computes response, quantile, Cox-Snell or Pearson residuals of a fitted
#' \code{"gkwreg"} model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}, fitted with \code{y = TRUE} or \code{model = TRUE}
#'   (the defaults).
#' @param type Character string, the type of residual: \code{"response"}
#'   (default), \code{"quantile"}, \code{"cox-snell"} or \code{"pearson"}.
#' @param ... Not used; any argument passed here is an error.
#'
#' @details
#' With \eqn{y_i} the response, \eqn{F_i} the fitted distribution function of
#' observation \eqn{i}, and \eqn{\mu_i} and \eqn{v_i} its mean and variance
#' (see \code{\link{predict.gkwreg}}), the residuals are
#' \describe{
#'   \item{\code{"response"}}{\eqn{y_i - \mu_i}.}
#'   \item{\code{"quantile"}}{\eqn{\Phi^{-1}\{F_i(y_i)\}} (Dunn and Smyth,
#'     1996), standard normal under the model. Both tails are evaluated on the
#'     log scale, so that responses close to 0 or 1 give finite, distinct
#'     values.}
#'   \item{\code{"cox-snell"}}{\eqn{-\log\{1 - F_i(y_i)\}} (Cox and Snell,
#'     1968), standard exponential under the model.}
#'   \item{\code{"pearson"}}{\eqn{(y_i - \mu_i) / \sqrt{v_i}}.}
#' }
#' Residuals are not multiplied by the case weights of the fit, so quantile
#' residuals stay standard normal; observations with zero weight get
#' out-of-sample residuals.
#'
#' @return A numeric vector with one residual per observation of the fit;
#'   \code{NA}, with a warning, where the residual cannot be computed.
#'
#' @references
#' Cox, D. R., & Snell, E. J. (1968). A General Definition of Residuals.
#' \emph{Journal of the Royal Statistical Society, Series B (Methodological)},
#' \strong{30}(2), 248-275.
#'
#' Dunn, P. K., & Smyth, G. K. (1996). Randomized Quantile Residuals.
#' \emph{Journal of Computational and Graphical Statistics}, \strong{5}(3),
#' 236-244.
#'
#' @examples
#' data(FoodExpenditure)
#' fit <- gkwreg(I(food / income) ~ income + persons | persons,
#'   data = FoodExpenditure, family = "kw"
#' )
#'
#' head(residuals(fit))
#' r <- residuals(fit, type = "quantile")
#' qqnorm(r)
#' qqline(r)
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{fitted.gkwreg}},
#'   \code{\link{predict.gkwreg}}, \code{\link{plot.gkwreg}}
#'
#' @keywords residuals methods regression
#' @importFrom stats residuals fitted
#' @export
residuals.gkwreg <- function(object,
                             type = c("response", "quantile", "cox-snell", "pearson"),
                             ...) {
  .check_unused_dots(...)
  type <- match.arg(type)

  y <- .gkw_response(object)

  if (type == "response") {
    res <- as.vector(y - object$fitted.values)
    if (anyNA(res)) {
      warning("The residual could not be computed for ", sum(is.na(res)),
        " observation(s); NA returned",
        call. = FALSE
      )
    }
    return(res)
  }

  pars <- .gkw_params(object)
  params <- pars$params
  if (type != "pearson") {
    # Pearson residuals are reported by the moments they need
    .warn_outside(params, "residual", pars$log_params)
  }
  .gkw_residuals(y, params, object$family, type, log_params = pars$log_params)
}


#' Response of a Fitted Model
#'
#' @param object A \code{gkwreg} object.
#' @return The response as an unnamed numeric vector.
#' @noRd
.gkw_response <- function(object) {
  y <- object$y
  if (is.null(y) && !is.null(object$model)) {
    y <- stats::model.response(object$model)
  }
  if (is.null(y)) {
    stop("The fitted object holds no response; fit with 'y = TRUE' or ",
      "'model = TRUE'",
      call. = FALSE
    )
  }
  as.vector(y)
}


#' Residuals from Responses and Per-Observation Parameters
#'
#' @param y Numeric vector of responses in (0, 1).
#' @param params n x 5 matrix of alpha, beta, gamma, delta and lambda.
#' @param family Family name.
#' @param type One of \code{"response"}, \code{"quantile"},
#'   \code{"cox-snell"} and \code{"pearson"}.
#' @param moments Optional result of \code{.gkw_moments()} for \code{params};
#'   computed when \code{NULL} and needed.
#' @param log_params Optional logarithms of \code{params}, passed to
#'   \code{.gkw_moments()} and \code{.gkw_dist()}.
#' @return Numeric vector of residuals.
#' @noRd
.gkw_residuals <- function(y, params, family, type, moments = NULL,
                           log_params = NULL) {
  if (is.null(moments) && type %in% c("response", "pearson")) {
    moments <- .gkw_moments(params, family, log_params = log_params)
  }

  # An all-NA result of any type is numeric
  as.numeric(switch(type,
    "response" = y - moments$mean,
    # (y - E(Y)) / sqrt(Var(Y))
    "pearson" = (y - moments$mean) / sqrt(moments$variance),
    "quantile" = {
      # qnorm(F(y)), taken from the smaller of log F and log(1 - F) so that
      # neither tail loses precision
      log_lower <- .gkw_dist(gkwdist::pgkw, y, params,
        log.p = TRUE,
        log_params = log_params
      )
      log_upper <- .gkw_dist(gkwdist::pgkw, y, params,
        lower.tail = FALSE, log.p = TRUE, log_params = log_params
      )
      ifelse(log_lower <= log_upper,
        stats::qnorm(log_lower, log.p = TRUE),
        stats::qnorm(log_upper, lower.tail = FALSE, log.p = TRUE)
      )
    },
    # -log(1 - F(y)), from the upper tail on the log scale
    "cox-snell" = -.gkw_dist(gkwdist::pgkw, y, params,
      lower.tail = FALSE, log.p = TRUE, log_params = log_params
    )
  ))
}
