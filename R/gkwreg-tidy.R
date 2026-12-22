#' Data Frame with the Class of a Tibble
#'
#' @param ... Columns of equal length.
#' @return The data frame, identical to the result of \code{tibble::tibble()},
#'   without the need of package \pkg{tibble}.
#' @noRd
.as_tbl <- function(...) {
  out <- data.frame(..., check.names = FALSE, stringsAsFactors = FALSE)
  attr(out, "row.names") <- .set_row_names(nrow(out))
  class(out) <- c("tbl_df", "tbl", "data.frame")
  out
}


#' @title Tidy data frames of a fitted model
#'
#' @description
#' Methods for the generics \code{\link[generics]{tidy}},
#' \code{\link[generics]{glance}} and \code{\link[generics]{augment}}, which
#' package \pkg{broom} also exports. \code{tidy()} gives one row per
#' coefficient, \code{glance()} one row per model and \code{augment()} one row
#' per observation. Packages such as \pkg{modelsummary} and \pkg{gtsummary} use
#' them to build tables.
#'
#' @param x An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param conf.int Logical; add confidence intervals? Default \code{FALSE}.
#' @param conf.level Confidence level, between 0 and 1.
#' @param vcov Covariance matrix of the coefficients, or a function that
#'   computes it from \code{x}, such as \code{sandwich::sandwich}. The default,
#'   \code{NULL}, is \code{vcov(x)}.
#' @param data Data frame with the variables of the model, the response
#'   included, to which the columns are added. The default is the model frame of
#'   the fit.
#' @param newdata Data frame with new covariate values. Its fitted values are
#'   added, without residuals.
#' @param type.predict Type of the fitted values, as in
#'   \code{\link{predict.gkwreg}}: \code{"response"} (the mean),
#'   \code{"variance"} or the name of a parameter.
#' @param type.residuals Type of the residuals, as in
#'   \code{\link{residuals.gkwreg}}.
#' @param ... For \code{tidy()} and \code{glance()}, ignored, except that
#'   \code{exponentiate = TRUE} is an error. For \code{augment()}, any further
#'   argument is an error.
#'
#' @details
#' \code{tidy()} keeps the full names of the coefficients, such as
#' \code{"alpha:temp"}, because the same covariate can be in the linear
#' predictor of several parameters. The tests and intervals are the Wald ones of
#' \code{\link{summary.gkwreg}} and \code{\link{confint.gkwreg}}.
#'
#' \code{augment()} computes the fitted values and residuals of \code{data} from
#' its own rows, so they are right in any row order and for rows that the fit
#' left out, by \code{subset} for example. The results are missing in a row with
#' a missing covariate, and the residual also when the response is missing.
#'
#' \pkg{modelsummary} shows the colon of a name as a multiplication sign, as in
#' an interaction, unless \code{coef_rename} or \code{coef_map} is given.
#'
#' \code{tbl_regression()} of \pkg{gtsummary} groups the coefficients by
#' parameter; an argument \code{vcov} is passed to \code{tidy()}. It needs the
#' model frame of the fit. Do not combine these tables with \code{tbl_merge()},
#' which mixes the rows of the parameters that share a covariate. Other
#' functions of \pkg{broom.helpers} do not recognize the full names of the
#' coefficients.
#'
#' @return
#' A data frame with the class of a tibble.
#' \describe{
#'   \item{\code{tidy}}{Columns \code{component} (the parameter),
#'     \code{term}, \code{estimate}, \code{std.error}, \code{statistic} and
#'     \code{p.value}, and with \code{conf.int = TRUE} also \code{conf.low} and
#'     \code{conf.high}. All but the first three are \code{NA} when the fit has
#'     no covariance matrix.}
#'   \item{\code{glance}}{Columns \code{logLik}, \code{AIC}, \code{BIC},
#'     \code{df.residual}, \code{nobs} (observations with positive weight) and
#'     \code{converged}.}
#'   \item{\code{augment}}{The data with the columns \code{.fitted} and, without
#'     \code{newdata}, \code{.resid}. The names of the rows, if any, are in the
#'     column \code{.rownames}.}
#' }
#'
#' @seealso \code{\link{summary.gkwreg}}, \code{\link{predict.gkwreg}},
#'   \code{\link{residuals.gkwreg}}, \code{\link{estfun.gkwreg}} for robust
#'   covariance matrices.
#'
#' @examplesIf requireNamespace("generics", quietly = TRUE)
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
#'
#' generics::tidy(fit, conf.int = TRUE)
#' generics::glance(fit)
#' head(generics::augment(fit, data = GasolineYield))
#'
#' # Clustered standard errors
#' if (requireNamespace("sandwich", quietly = TRUE)) {
#'   by_batch <- sandwich::vcovCL(fit, cluster = GasolineYield$batch)
#'   generics::tidy(fit, vcov = by_batch)
#' }
#'
#' @name tidy.gkwreg
#' @aliases glance.gkwreg augment.gkwreg
NULL


#' @rdname tidy.gkwreg
#' @method tidy gkwreg
#' @exportS3Method generics::tidy
tidy.gkwreg <- function(x, conf.int = FALSE, conf.level = 0.95, vcov = NULL,
                        ...) {
  if (isTRUE(list(...)$exponentiate)) {
    stop("'exponentiate' is not available: the coefficients have several ",
      "link functions",
      call. = FALSE
    )
  }
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
    !isTRUE(conf.level > 0 && conf.level < 1)) {
    stop("'conf.level' must be a single number between 0 and 1", call. = FALSE)
  }
  estimate <- x$coefficients
  terms <- names(estimate)

  # Standard errors of the fit or of the covariance matrix given
  if (is.null(vcov)) {
    se <- if (is.null(x$se)) rep(NA_real_, length(estimate)) else x$se
  } else {
    if (is.function(vcov)) vcov <- vcov(x)
    if (!is.matrix(vcov) || !is.numeric(vcov) ||
      any(dim(vcov) != length(estimate))) {
      stop("'vcov' must be a covariance matrix of the coefficients or a ",
        "function that computes it",
        call. = FALSE
      )
    }
    # A named matrix is matched by name; names in one dimension serve both
    labels <- dimnames(vcov)
    labels <- if (is.null(labels[[1L]])) labels[[2L]] else labels[[1L]]
    if (!is.null(labels)) {
      if (!setequal(labels, terms) ||
        (!is.null(colnames(vcov)) && !identical(colnames(vcov), labels))) {
        stop("the names of 'vcov' are not those of the coefficients",
          call. = FALSE
        )
      }
      vcov <- vcov[match(terms, labels), match(terms, labels), drop = FALSE]
    }
    se <- sqrt(diag(vcov))
  }

  statistic <- estimate / se
  out <- .as_tbl(
    component = sub(":.*$", "", terms), term = terms,
    estimate = unname(estimate), std.error = unname(se),
    statistic = unname(statistic),
    p.value = unname(2 * stats::pnorm(-abs(statistic)))
  )
  if (isTRUE(conf.int)) {
    z <- stats::qnorm(1 - (1 - conf.level) / 2)
    out$conf.low <- out$estimate - z * out$std.error
    out$conf.high <- out$estimate + z * out$std.error
  }
  out
}


#' @rdname tidy.gkwreg
#' @method glance gkwreg
#' @exportS3Method generics::glance
glance.gkwreg <- function(x, ...) {
  .as_tbl(
    logLik = as.numeric(x$loglik), AIC = as.numeric(x$aic),
    BIC = as.numeric(x$bic), df.residual = as.integer(x$df.residual),
    nobs = as.integer(x$nobs), converged = as.logical(x$convergence)
  )
}


#' @rdname tidy.gkwreg
#' @method augment gkwreg
#' @exportS3Method generics::augment
augment.gkwreg <- function(x, data = NULL, newdata = NULL,
                           type.predict = c(
                             "response", "variance", "alpha", "beta", "gamma",
                             "delta", "lambda"
                           ),
                           type.residuals = c(
                             "response", "quantile", "cox-snell", "pearson"
                           ), ...) {
  .check_unused_dots(...)
  type.predict <- match.arg(type.predict)
  type.residuals <- match.arg(type.residuals)
  if (!is.null(data) && !is.null(newdata)) {
    stop("give 'data' or 'newdata', not both", call. = FALSE)
  }

  if (is.null(data) && is.null(newdata)) {
    if (is.null(x$model)) {
      stop("the fit has no model frame; give the data in 'data'",
        call. = FALSE
      )
    }
    out <- x$model
    attr(out, "terms") <- NULL
    fitted <- stats::predict(x, type = type.predict)
    resid <- stats::residuals(x, type = type.residuals)
  } else {
    out <- if (is.null(newdata)) data else newdata
    if (!is.data.frame(out)) {
      stop("'", if (is.null(newdata)) "data" else "newdata",
        "' must be a data frame",
        call. = FALSE
      )
    }
    fitted <- stats::predict(x, newdata = out, type = type.predict)
    resid <- if (is.null(newdata)) .gkw_resid_of(x, out, type.residuals)
  }

  row_labels <- if (.row_names_info(out) > 0L) rownames(out)
  out <- as.data.frame(out)
  attr(out, "row.names") <- .set_row_names(length(fitted))
  # A column of an earlier call is not a result of this one
  out$.resid <- NULL
  if (!is.null(row_labels)) {
    out <- cbind(
      data.frame(.rownames = row_labels, stringsAsFactors = FALSE),
      out[setdiff(names(out), ".rownames")]
    )
  }
  out$.fitted <- unname(as.vector(fitted))
  if (!is.null(resid)) out$.resid <- unname(as.vector(resid))
  class(out) <- c("tbl_df", "tbl", "data.frame")
  out
}


#' Residuals of the Rows of a Data Frame
#'
#' @param object An object of class \code{"gkwreg"}.
#' @param data Data frame with the response and the covariates.
#' @param type Type of residual.
#' @return Numeric vector with one value per row of \code{data}; \code{NA} for
#'   a missing value and for a response outside (0, 1), which has no density,
#'   except in response residuals.
#' @noRd
.gkw_resid_of <- function(object, data, type) {
  f <- stats::formula(object)
  # Constants of the response can be outside 'data', its variables cannot
  used <- all.vars(f[[2L]])
  outside <- setdiff(used, names(data))
  constant <- vapply(outside, function(v) {
    length(get0(v, envir = environment(f))) == 1L
  }, NA)
  if (length(outside) == length(used) || !all(constant)) {
    stop("'data' does not have the response (",
      paste(outside[!constant | length(outside) == length(used)],
        collapse = ", "
      ), "); use 'newdata' for data without it",
      call. = FALSE
    )
  }
  y <- tryCatch(
    as.vector(eval(f[[2L]], data, environment(f))),
    error = function(e) {
      stop("the response could not be computed from 'data' (",
        conditionMessage(e), "); use 'newdata' for data without it",
        call. = FALSE
      )
    }
  )
  if (!is.numeric(y) || length(y) != nrow(data)) {
    stop("the response in 'data' must have one number per row; use 'newdata' ",
      "for data without it",
      call. = FALSE
    )
  }
  if (type == "response") {
    return(y - stats::predict(object, newdata = data))
  }
  y[!is.na(y) & (y <= 0 | y >= 1)] <- NA_real_
  pars <- .gkw_params(object, data)
  .gkw_residuals(y, pars$params, object$family, type,
    log_params = pars$log_params
  )
}


# gtsummary builds its tables with broom.helpers, which looks up the terms of a
# model by their names in one design matrix. For a table grouped by parameter,
# the names go without the parameter, and the methods below describe the terms
# of all formula parts.

#' @exportS3Method gtsummary::tbl_regression
tbl_regression.gkwreg <- function(x, ..., exponentiate = FALSE,
                                  tidy_fun = tidy.gkwreg) {
  # The other arguments can be selections of variables, not to be evaluated here
  if (isTRUE(exponentiate)) {
    stop("'exponentiate' is not available: the coefficients have several ",
      "link functions",
      call. = FALSE
    )
  }
  bare_tidy <- function(x, ...) {
    out <- tidy_fun(x, ...)
    full <- out$term %in% names(x$coefficients)
    out$term[full] <- .gkw_bare_names(out$term[full])
    out
  }
  # Called directly: NextMethod() can pass 'tidy_fun' twice
  default <- utils::getS3method("tbl_regression", "default",
    envir = asNamespace("gtsummary")
  )
  default(x, ..., tidy_fun = bare_tidy)
}


#' Coefficient Names Without the Parameter
#'
#' @param names Names such as \code{"alpha:x"}.
#' @return The names from the first colon on, such as \code{"x"}.
#' @noRd
.gkw_bare_names <- function(names) sub("^[^:]*:", "", names)


#' Terms of All Formula Parts
#'
#' @param model An object of class \code{"gkwreg"}.
#' @return Data frame with one row per coefficient: \code{part}, \code{term},
#'   \code{variable} (the term label, \code{NA} for an intercept) and
#'   \code{order} (0 for an intercept, 2 or more for an interaction).
#' @noRd
.gkw_term_table <- function(model) {
  parts <- lapply(model$param_names, function(p) {
    X <- stats::model.matrix(model, part = p)
    assign <- attr(X, "assign")
    label <- c(NA, attr(model$terms[[p]], "term.labels"))
    order <- c(0L, attr(model$terms[[p]], "order"))
    data.frame(
      part = p, term = colnames(X), variable = label[assign + 1L],
      order = order[assign + 1L], stringsAsFactors = FALSE
    )
  })
  do.call(rbind, parts)
}


#' @exportS3Method broom.helpers::model_identify_variables
model_identify_variables.gkwreg <- function(model) {
  out <- .gkw_term_table(model)
  out <- out[!duplicated(out$term), ]
  out$variable <- gsub("`", "", out$variable, fixed = TRUE)
  frame <- stats::model.frame(model)
  columns <- lapply(out$variable, function(v) if (!is.na(v)) frame[[v]])

  is_group <- vapply(columns, function(z) {
    is.factor(z) || is.character(z) || is.logical(z)
  }, NA)
  n_levels <- rep(NA_integer_, nrow(out))
  n_levels[is_group] <- vapply(columns[is_group], function(z) {
    if (is.logical(z)) 2L else nlevels(as.factor(z))
  }, 1L)
  type <- rep("continuous", nrow(out))
  type[is_group] <- "categorical"
  type[is_group & n_levels <= 2L] <- "dichotomous"
  type[out$order > 1L] <- "interaction"
  type[out$order == 0L] <- "intercept"

  .as_tbl(
    term = out$term, variable = out$variable,
    var_class = vapply(columns, function(z) {
      if (is.null(z)) NA_character_ else class(z)[1L]
    }, ""),
    var_type = type, var_nlevels = n_levels
  )
}


#' @exportS3Method broom.helpers::model_get_contrasts
model_get_contrasts.gkwreg <- function(model) {
  contrasts <- do.call(c, unname(Filter(Negate(is.null), model$contrasts)))
  if (is.null(contrasts)) {
    return(NULL)
  }
  # A factor coded in another way in each part has no common reference level
  terms <- .gkw_term_table(model)
  same <- vapply(names(contrasts), function(v) {
    coded <- terms[terms$variable %in% c(v, paste0("`", v, "`")), ]
    length(unique(split(coded$term, coded$part))) <= 1L
  }, NA)
  contrasts <- contrasts[same]
  if (length(contrasts) == 0L) {
    return(NULL)
  }
  contrasts[!duplicated(names(contrasts))]
}


#' @exportS3Method broom.helpers::model_get_n
model_get_n.gkwreg <- function(model) {
  # One row per term: a repeated one would repeat the rows of the table
  out <- NextMethod()
  if (is.null(out)) {
    return(NULL)
  }
  total <- attr(out, "N_obs")
  out <- out[!duplicated(out$term), ]
  attr(out, "N_obs") <- total
  out
}
