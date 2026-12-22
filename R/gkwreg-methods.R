#' @title Print a generalized Kumaraswamy regression model
#'
#' @description
#' Prints the call, the coefficients and the main fit statistics of a fitted
#' \code{"gkwreg"} model.
#'
#' @param x An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param digits Number of significant digits. Default
#'   \code{max(3, getOption("digits") - 3)}.
#' @param ... Not used.
#'
#' @details
#' The output shows the call, the quartiles of the response residuals (observed
#' minus fitted mean), the coefficients, the link functions, the number of
#' observations and residual degrees of freedom, the deviance (\eqn{-2} times
#' the log-likelihood), AIC, log-likelihood, BIC, Efron's pseudo R-squared and
#' the root mean squared error.
#'
#' The last lines give the number of optimizer iterations (\code{nlminb}) or of
#' objective function evaluations (\code{BFGS}). A fit that did not converge is
#' marked with \code{"Warning: Algorithm did not converge"} and the optimizer
#' message.
#'
#' @return The object \code{x}, invisibly.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{summary.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' print(fit, digits = 4)
#'
#' @method print gkwreg
#' @export
print.gkwreg <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  # Validate input
  if (!inherits(x, "gkwreg")) {
    stop("'x' must be of class 'gkwreg'", call. = FALSE)
  }

  # Header and Call
  cat("\nCall:  ")
  print(x$call)
  cat("\n")

  # Response residuals (observed minus fitted mean) of the rows in the fit
  if (!is.null(x$residuals) && length(x$residuals) > 0) {
    resids <- x$residuals
    if (!is.null(x$weights)) resids <- resids[x$weights > 0]
    if (length(resids) > 5) {
      # Five-number summary
      rq <- structure(quantile(resids, na.rm = TRUE), names = c("Min", "1Q", "Median", "3Q", "Max"))
      cat("Response Residuals: \n")
      print(rq, digits = digits)
    } else {
      # Print all if few residuals
      cat("Response Residuals:\n")
      print(resids, digits = digits)
    }
    cat("\n")
  }

  # Coefficients
  if (!is.null(x$coefficients)) {
    cat("Coefficients:\n")
    print(x$coefficients, digits = digits)
    cat("\n")
  }

  # Link Functions
  if (!is.null(x$link)) {
    links <- x$link
    link_text <- paste(names(links), "=", unlist(links), collapse = ", ")
    cat("Link functions:  ", link_text, "\n\n", sep = "")
  }

  # Degrees of Freedom
  nobs <- x$nobs
  npar <- x$npar
  df_residual <- x$df.residual

  if (!is.null(nobs) && !is.null(df_residual)) {
    cat(sprintf(
      "Number of observations: %d%s;  Residual degrees of freedom: %d\n",
      nobs, .gkw_zero_weight_note(sum(x$weights == 0)), df_residual
    ))
  }

  # Deviance and Information Criteria
  if (!is.null(x$deviance)) {
    # Null deviance (if available)
    if (!is.null(x$null.deviance)) {
      cat(sprintf("Null Deviance:\t    %s \n", format(x$null.deviance, digits = digits)))
    }

    # Residual deviance
    cat(sprintf("Residual Deviance: %s", format(x$deviance, digits = digits)))

    # AIC on same line
    if (!is.null(x$aic)) {
      cat(sprintf("\tAIC: %s", format(x$aic, digits = digits)))
    }
    cat("\n")
  }

  # Additional Fit Statistics (GKw specific)
  has_stats <- FALSE
  stat_line <- character(0)

  if (!is.null(x$loglik)) {
    stat_line <- c(stat_line, sprintf("Log-Lik: %s", format(x$loglik, digits = digits)))
    has_stats <- TRUE
  }

  if (!is.null(x$bic)) {
    stat_line <- c(stat_line, sprintf("BIC: %s", format(x$bic, digits = digits)))
    has_stats <- TRUE
  }

  if (has_stats) {
    cat(paste(stat_line, collapse = ",  "), "\n")
  }

  # Goodness of Fit Measures (GKw specific)
  has_gof <- FALSE
  gof_line <- character(0)

  if (!is.null(x$efron_r2)) {
    gof_line <- c(gof_line, sprintf("R-squared: %s", format(x$efron_r2, digits = digits)))
    has_gof <- TRUE
  }

  if (!is.null(x$rmse)) {
    gof_line <- c(gof_line, sprintf("RMSE: %s", format(x$rmse, digits = digits)))
    has_gof <- TRUE
  }

  if (has_gof) {
    cat(paste(gof_line, collapse = ",  "), "\n")
  }

  # Convergence Information
  cat("\n")

  # Convergence status
  converged <- is.null(x$convergence) || isTRUE(x$convergence)

  if (!converged) {
    cat("Warning: Algorithm did not converge\n")
  }

  # Iterations, or function evaluations when the optimizer counts only those
  if (!is.null(x$iterations) && !is.na(x$iterations)) {
    cat(sprintf("Number of optimizer iterations: %d\n", x$iterations))
  } else if (!is.null(x$evaluations)) {
    cat(sprintf("Number of function evaluations: %d\n", x$evaluations[1]))
  }

  # Convergence message if failed
  if (!converged && !is.null(x$message)) {
    cat(sprintf("Message: %s\n", x$message))
  }

  cat("\n")

  invisible(x)
}


#' @title Coefficients of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the estimated regression coefficients of a fitted \code{"gkwreg"}
#' model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return A named numeric vector with the coefficients of all modeled
#'   parameters, on the scale of the linear predictors. The names have the form
#'   \code{"parameter:term"}, such as \code{"alpha:(Intercept)"} and
#'   \code{"beta:temp"}.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{summary.gkwreg}},
#'   \code{\link{vcov.gkwreg}}, \code{\link{confint.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
#' coef(fit)
#'
#' @keywords methods regression
#'
#' @export
coef.gkwreg <- function(object, ...) {
  object$coefficients
}


#' @title Summary of a generalized Kumaraswamy regression model
#'
#' @description
#' Computes the coefficient table, Wald confidence intervals and fit statistics
#' of a fitted \code{"gkwreg"} model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param conf.level Confidence level of the intervals. Default \code{0.95}.
#' @param ... Not used.
#'
#' @details
#' The z values are the estimates divided by their standard errors and the
#' p-values are two-sided, from the standard normal distribution. The
#' confidence intervals are estimate \eqn{\pm} normal quantile times standard
#' error. For a model fitted with \code{hessian = FALSE} in
#' \code{\link{gkw_control}}, the coefficient table has the estimates only and
#' \code{conf.int} is \code{NULL}.
#'
#' @return An object of class \code{"summary.gkwreg"}: a list with components
#' \item{call}{The call of the fit.}
#' \item{family}{The family.}
#' \item{coefficients}{A data frame with the columns \code{Estimate},
#'   \code{Std. Error}, \code{z value} and \code{Pr(>|z|)}.}
#' \item{conf.int}{A matrix with the limits of the confidence intervals, with
#'   column names such as \code{"2.5 \%"} and \code{"97.5 \%"}, or
#'   \code{NULL}.}
#' \item{link}{Named list with the link of every modeled parameter.}
#' \item{fitted_parameters}{Named list with the mean over the observations of
#'   each distribution parameter.}
#' \item{residuals}{Named numeric vector with \code{Min}, \code{1Q},
#'   \code{Median}, \code{Mean}, \code{3Q} and \code{Max} of the response
#'   residuals.}
#' \item{nobs, npar, df.residual}{Number of observations, number of
#'   coefficients and their difference.}
#' \item{loglik, aic, bic}{Log-likelihood and information criteria.}
#' \item{rmse, efron_r2, mean_absolute_error}{Root mean squared error, Efron's
#'   pseudo R-squared and mean absolute error of the response residuals.}
#' \item{convergence}{\code{TRUE} if the fit converged; see
#'   \code{\link{gkwreg}}.}
#' \item{iterations}{Number of optimizer iterations; \code{NA} for
#'   \code{method = "BFGS"}.}
#' \item{conf.level}{The confidence level.}
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{print.summary.gkwreg}},
#'   \code{\link{confint.gkwreg}}
#'
#' @keywords models regression
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' s <- summary(fit)
#' s
#' s$coefficients
#'
#' @importFrom stats pnorm qchisq
#'
#' @export
summary.gkwreg <- function(object, conf.level = 0.95, ...) {
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
    !isTRUE(conf.level > 0 && conf.level < 1)) {
    stop("'conf.level' must be a single number between 0 and 1", call. = FALSE)
  }

  # Calculate z-values and p-values
  coef_est <- object$coefficients
  se <- object$se

  if (is.null(se)) {
    coef_table <- data.frame(
      Estimate = coef_est,
      row.names = names(coef_est)
    )
  } else {
    z_values <- coef_est / se
    p_values <- 2 * pnorm(-abs(z_values))

    coef_table <- data.frame(
      Estimate = coef_est,
      `Std. Error` = se,
      `z value` = z_values,
      `Pr(>|z|)` = p_values,
      row.names = names(coef_est), check.names = FALSE
    )
  }

  # Calculate confidence intervals
  alpha <- 1 - conf.level
  z_value <- stats::qnorm(1 - alpha / 2)

  if (!is.null(se)) {
    ci_lower <- coef_est - z_value * se
    ci_upper <- coef_est + z_value * se
    conf_int <- cbind(ci_lower, ci_upper)
    # Percent labels formatted as in stats::confint()
    colnames(conf_int) <- paste(
      format(100 * c(alpha / 2, 1 - alpha / 2),
        trim = TRUE, scientific = FALSE, digits = 3
      ),
      "%"
    )
    rownames(conf_int) <- names(coef_est)
  } else {
    conf_int <- NULL
  }

  # Summarize the residuals of the rows used in the fit
  if (!is.null(object$residuals)) {
    resids <- object$residuals
    if (!is.null(object$weights)) resids <- resids[object$weights > 0]
    res_quart <- stats::quantile(resids, na.rm = TRUE, names = FALSE)
    res_summary <- c(
      Min = res_quart[1],
      "1Q" = res_quart[2],
      Median = res_quart[3],
      # NA, as the quartiles, when no residual is available
      Mean = if (all(is.na(resids))) {
        NA_real_
      } else {
        mean(resids, na.rm = TRUE)
      },
      "3Q" = res_quart[4],
      Max = res_quart[5]
    )
  } else {
    res_summary <- NULL
  }

  # Create and return summary object
  result <- list(
    call = object$call,
    family = object$family,
    coefficients = coef_table,
    conf.int = conf_int,
    link = object$link,
    fitted_parameters = object$fitted_parameters,
    residuals = res_summary,
    nobs = object$nobs,
    zero_weights = sum(object$weights == 0),
    npar = object$npar,
    df.residual = object$df.residual,
    loglik = object$loglik,
    aic = object$aic,
    bic = object$bic,
    rmse = object$rmse,
    efron_r2 = object$efron_r2,
    mean_absolute_error = object$mean_absolute_error,
    convergence = object$convergence,
    iterations = object$iterations,
    conf.level = conf.level
  )

  class(result) <- "summary.gkwreg"
  return(result)
}


#' @title Print the summary of a generalized Kumaraswamy regression model
#'
#' @description
#' Prints the object returned by \code{\link{summary.gkwreg}}: family, call,
#' residual summary, coefficient table, confidence intervals, links, means of
#' the fitted parameters, fit statistics and convergence status.
#'
#' @param x An object of class \code{"summary.gkwreg"}.
#' @param digits Number of significant digits. Default
#'   \code{max(3, getOption("digits") - 3)}.
#' @param signif.stars Logical. If \code{TRUE}, p-values are marked with
#'   significance stars. Default \code{getOption("show.signif.stars")}.
#' @param ... Not used.
#'
#' @return The object \code{x}, invisibly.
#'
#' @seealso \code{\link{summary.gkwreg}}, \code{\link[stats]{printCoefmat}}
#'
#' @keywords internal
#'
#' @export
print.summary.gkwreg <- function(x, digits = max(3, getOption("digits") - 3),
                                 signif.stars = getOption("show.signif.stars"), ...) {
  cat("\nGeneralized Kumaraswamy Regression Model Summary\n\n")

  # Display family
  cat("Family:", x$family, "\n\n")

  # Display call
  cat("Call:\n")
  print(x$call)

  # Display residuals summary
  if (!is.null(x$residuals)) {
    cat("\nResiduals:\n")
    print(round(x$residuals, digits = digits))
  }

  # Display coefficient table with significance stars
  cat("\nCoefficients:\n")
  coefs <- x$coefficients
  stats::printCoefmat(coefs,
    digits = digits, signif.stars = signif.stars,
    has.Pvalue = ncol(coefs) >= 4
  )

  # Display confidence intervals
  if (!is.null(x$conf.int)) {
    cat("\nConfidence intervals (", x$conf.level * 100, "%):\n", sep = "")
    print(round(x$conf.int, digits = digits))
  }

  # Display link functions
  cat("\nLink functions:\n")
  for (param in names(x$link)) {
    cat(param, ": ", x$link[[param]], "\n", sep = "")
  }

  # Display fitted parameter means
  cat("\nFitted parameter means:\n")
  for (param in names(x$fitted_parameters)) {
    cat(param, ": ", format(x$fitted_parameters[[param]], digits = digits), "\n", sep = "")
  }

  # Display model fit statistics
  cat("\nModel fit statistics:\n")
  cat("Number of observations:",
    paste0(x$nobs, .gkw_zero_weight_note(x$zero_weights)), "\n"
  )
  cat("Number of parameters:", x$npar, "\n")
  cat("Residual degrees of freedom:", x$df.residual, "\n")
  cat("Log-likelihood:", format(x$loglik, digits = digits), "\n")
  cat("AIC:", format(x$aic, digits = digits), "\n")
  cat("BIC:", format(x$bic, digits = digits), "\n")

  if (!is.null(x$rmse)) {
    cat("RMSE:", format(x$rmse, digits = digits), "\n")
  }

  if (!is.null(x$efron_r2) && !is.na(x$efron_r2)) {
    cat("Efron's R2:", format(x$efron_r2, digits = digits), "\n")
  }

  if (!is.null(x$mean_absolute_error)) {
    cat("Mean Absolute Error:", format(x$mean_absolute_error, digits = digits), "\n")
  }

  # Display convergence information
  cat("\nConvergence status:", ifelse(as.numeric(x$convergence) == 1, "Successful", "Failed"), "\n")
  if (!is.null(x$iterations) && !is.na(x$iterations)) {
    cat("Iterations:", x$iterations, "\n")
  }

  cat("\n")
  invisible(x)
}


#' @title Covariance matrix of the coefficients of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the estimated covariance matrix of the regression coefficients of a
#' fitted \code{"gkwreg"} model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param complete Not used.
#' @param ... Not used.
#'
#' @details
#' The matrix is the inverse of the Hessian of the negative log-likelihood at
#' the estimates, computed by automatic differentiation when the model is
#' fitted.
#'
#' @return A symmetric matrix with rows and columns named as the coefficients.
#'   All entries are \code{NA} when the Hessian is not positive definite. For a
#'   model fitted with \code{hessian = FALSE} in \code{\link{gkw_control}} the
#'   value is \code{NULL}, with a warning.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{confint.gkwreg}},
#'   \code{\link{summary.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
#' vcov(fit)
#'
#' @importFrom stats vcov
#' @method vcov gkwreg
#' @export
vcov.gkwreg <- function(object, complete = TRUE, ...) {
  # Check if the object is of class gkwreg
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be a fitted model object of class 'gkwreg'")
  }

  # Check if the variance-covariance matrix is available
  if (is.null(object$vcov)) {
    warning(
      "Variance-covariance matrix not found in the model object. ",
      "The model may have been fitted with hessian = FALSE. ",
      "Consider refitting with hessian = TRUE for valid statistical inference."
    )
    return(NULL)
  }

  # Return the variance-covariance matrix
  object$vcov
}

#' @title Number of observations of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the number of observations used in the fit of a \code{"gkwreg"}
#' model: with case weights, those with positive weight.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return An integer.
#'
#' @seealso \code{\link{gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' nobs(fit)
#'
#' @importFrom stats nobs
#' @method nobs gkwreg
#' @export
nobs.gkwreg <- function(object, ...) {
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be of class 'gkwreg'", call. = FALSE)
  }

  n <- object$nobs
  if (is.null(n)) {
    n <- length(object$y)
  }

  return(as.integer(n))
}

#' @title Confidence intervals for the coefficients of a generalized Kumaraswamy regression model
#'
#' @description
#' Computes Wald confidence intervals for the regression coefficients of a
#' fitted \code{"gkwreg"} model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param parm Coefficients for which intervals are computed, as a vector of
#'   names or of positions. If missing, all coefficients.
#' @param level Confidence level, in (0, 1). Default \code{0.95}.
#' @param ... Not used.
#'
#' @details
#' The limits are
#' \eqn{\hat{\theta} \pm z_{1 - (1 - level)/2}\, SE(\hat{\theta})}, with the
#' standard errors of the fit. A model fitted with \code{hessian = FALSE} in
#' \code{\link{gkw_control}} has no standard errors and gives an error;
#' standard errors that are \code{NA} give \code{NA} limits with a warning.
#'
#' @return A matrix with one row per coefficient and the columns of the lower
#'   and upper limits, labeled with their percentages (\code{"2.5 \%"} and
#'   \code{"97.5 \%"} by default).
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{summary.gkwreg}},
#'   \code{\link{vcov.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
#' confint(fit)
#' confint(fit, parm = "alpha:temp", level = 0.9)
#'
#' @importFrom stats qnorm coef vcov
#' @method confint gkwreg
#' @export
confint.gkwreg <- function(object, parm, level = 0.95, ...) {
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be of class 'gkwreg'", call. = FALSE)
  }

  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("'level' must be a single number between 0 and 1", call. = FALSE)
  }

  # Get coefficients
  cf <- coef(object)

  if (is.null(cf)) {
    stop("coefficients not found in model object", call. = FALSE)
  }

  # Get standard errors
  se <- object$se

  if (is.null(se)) {
    vc <- vcov(object)
    if (!is.null(vc)) {
      se <- sqrt(diag(vc))
    } else {
      stop("standard errors not available; refit model with 'hessian = TRUE'",
        call. = FALSE
      )
    }
  }

  # Check for invalid SE
  if (any(is.na(se)) || any(!is.finite(se))) {
    warning("some standard errors are NA or infinite; intervals may be unreliable",
      call. = FALSE
    )
  }

  # Select parameters
  if (missing(parm)) {
    parm <- seq_along(cf)
  } else if (is.character(parm)) {
    parm_idx <- match(parm, names(cf))
    if (any(is.na(parm_idx))) {
      missing_parms <- parm[is.na(parm_idx)]
      stop("parameter(s) not found: ", paste(missing_parms, collapse = ", "),
        call. = FALSE
      )
    }
    parm <- parm_idx
  } else if (is.numeric(parm)) {
    if (any(parm < 1) || any(parm > length(cf))) {
      stop("'parm' indices out of range", call. = FALSE)
    }
    parm <- as.integer(parm)
  } else {
    stop("'parm' must be character or numeric", call. = FALSE)
  }

  # Compute intervals
  alpha <- 1 - level
  z_crit <- qnorm(1 - alpha / 2)

  ci_lower <- cf[parm] - z_crit * se[parm]
  ci_upper <- cf[parm] + z_crit * se[parm]

  # Create matrix
  ci <- cbind(ci_lower, ci_upper)

  # Set names
  pct <- format(100 * c(alpha / 2, 1 - alpha / 2), trim = TRUE)
  colnames(ci) <- paste(pct, "%")
  rownames(ci) <- names(cf)[parm]

  return(ci)
}
