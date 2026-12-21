#' @title Analysis of deviance for generalized Kumaraswamy regression models
#'
#' @description
#' Returns the deviance of one fitted \code{"gkwreg"} model or compares two or
#' more nested models by likelihood ratio tests.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Further \code{"gkwreg"} objects, fitted to the same response.
#' @param test Character string: \code{"Chisq"} (default) adds the p-values of
#'   the likelihood ratio tests, \code{"none"} omits them.
#'
#' @details
#' The deviance of a model is \eqn{-2} times its maximized log-likelihood.
#' The heading of the table gives the formula and the family of each model.
#'
#' With several models, the rows are ordered by the number of coefficients and
#' each model is compared with the one before it. The statistic is
#' \deqn{LR = 2(\ell_1 - \ell_0),}
#' with \eqn{\ell_0} and \eqn{\ell_1} the log-likelihoods of the smaller and of
#' the larger model, referred to the chi-squared distribution with degrees of
#' freedom equal to the difference in the number of coefficients.
#'
#' All models must have the same number of observations, the same case
#' weights (no weights being weights of 1) and, where the fits store them,
#' exactly equal response values; otherwise the call is an error.
#'
#' Two models are taken as nested when
#' \itemize{
#'   \item the modeled parameters of the family of the smaller model are among
#'     those of the larger model. Every family fixes the parameters it does not
#'     model at \eqn{\alpha = 1}, \eqn{\beta = 1}, \eqn{\gamma = 1},
#'     \eqn{\delta = 0} and \eqn{\lambda = 1}, which gives the relations
#'     kw in ekw in kkw in gkw, kw in bkw in gkw, beta in mc in gkw and
#'     beta in bkw;
#'   \item each parameter modeled by both has the same link and link scale, and
#'     the columns of its design matrix in the smaller model lie in the column
#'     space of its design matrix in the larger model (without stored model
#'     frames or design matrices, the term labels and intercepts are compared);
#'   \item a bounded link of a parameter modeled only by the larger model has a
#'     scale above the value the smaller family fixes.
#' }
#' A comparison gives a warning and \code{NA} results in three cases: models
#' with the same number of coefficients (\code{Deviance} and p-value \code{NA});
#' models that are not nested by the rules above (p-value \code{NA}); and a
#' log-likelihood that decreases by more than \eqn{10^{-6}} from the smaller to
#' the larger model, which means that the models are not nested or that a fit
#' did not reach its maximum (\code{Deviance} and p-value \code{NA}). A decrease
#' of at most \eqn{10^{-6}} gives a statistic of 0. With case weights, these
#' limits are multiplied by the mean of the positive weights.
#'
#' A family that fixes \eqn{\delta = 0} (kw, ekw) lies on the boundary of the
#' parameter space of a family that models \eqn{\delta}; the chi-squared
#' reference distribution is then conservative.
#'
#' @return An object of class \code{c("anova.gkwreg", "anova", "data.frame")}
#'   with one row per model and the columns
#'   \describe{
#'     \item{\code{Resid. Df}}{Number of observations minus number of
#'       coefficients.}
#'     \item{\code{Resid. Dev}}{Deviance.}
#'     \item{\code{Df}}{Difference in the number of coefficients from the
#'       previous row (several models only).}
#'     \item{\code{Deviance}}{Likelihood ratio statistic against the previous
#'       row (several models only).}
#'     \item{\code{Pr(>Chi)}}{P-value (several models and
#'       \code{test = "Chisq"} only).}
#'   }
#'
#' @references
#' Wilks, S. S. (1938). The large-sample distribution of the likelihood ratio
#' for testing composite hypotheses. \emph{The Annals of Mathematical Statistics},
#' \strong{9}(1), 60--62. \doi{10.1214/aoms/1177732360}
#'
#' @seealso \code{\link{lrtest}}, \code{\link{AIC.gkwreg}},
#'   \code{\link{logLik.gkwreg}}, \code{\link{gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit1 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
#' fit2 <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' fit3 <- gkwreg(yield ~ temp, data = GasolineYield, family = "ekw")
#'
#' anova(fit2)
#' anova(fit1, fit2)
#'
#' # Nested families: kw against ekw
#' anova(fit1, fit3)
#'
#' @importFrom stats pchisq anova
#' @method anova gkwreg
#' @export
anova.gkwreg <- function(object, ..., test = c("Chisq", "none")) {
  # Match test argument
  test <- match.arg(test)

  # Check object class
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be of class 'gkwreg'", call. = FALSE)
  }

  # Get additional objects
  dots <- list(...)

  # Single model case
  if (length(dots) == 0L) {
    return(.anova_single_gkwreg(object))
  }

  # Multiple models case
  # Get model names
  object_names <- as.character(match.call(expand.dots = FALSE)$...)
  if (length(object_names) == 0L || all(object_names == "")) {
    object_names <- paste0("Model", seq_along(dots))
  }

  first_name <- as.character(substitute(object))
  if (length(first_name) > 1L) {
    first_name <- deparse(substitute(object))
  }

  # Combine all models
  models <- c(list(object), dots)
  model_names <- c(first_name, object_names)

  # Check that all objects are gkwreg models
  is_gkwreg <- vapply(models, inherits, logical(1L), "gkwreg")
  if (!all(is_gkwreg)) {
    stop("all models must be of class 'gkwreg'", call. = FALSE)
  }

  # Perform comparison
  result <- .anova_multiple_gkwreg(models, model_names, test)

  return(result)
}


#' @keywords internal
#' @noRd
.anova_single_gkwreg <- function(object) {
  # Extract information
  ll <- logLik(object)
  df_model <- attr(ll, "df")
  nobs <- attr(ll, "nobs")
  df_resid <- nobs - df_model
  deviance <- -2 * as.numeric(ll)

  # Create data frame
  result <- data.frame(
    "Resid. Df" = df_resid,
    "Resid. Dev" = deviance,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Add model information as attributes
  attr(result, "heading") <- c(
    "Analysis of Deviance Table\n",
    paste("Model:", deparse(object$call))
  )

  # Set class - note the specific class first
  class(result) <- c("anova.gkwreg", "anova", "data.frame")

  return(result)
}


# A log-likelihood may fall by this much as parameters are added before the
# comparison is reported as not nested or not maximized
.gkw_lrt_tol <- 1e-6


#' Response Stored in a Fitted Model
#'
#' @param object A \code{gkwreg} object.
#' @return The response as an unnamed numeric vector, or \code{NULL} when the
#'   fit stores neither the response nor the model frame.
#' @noRd
.gkw_stored_response <- function(object) {
  y <- object$y
  if (is.null(y) && !is.null(object$model)) {
    y <- stats::model.response(object$model)
  }
  if (is.null(y)) NULL else as.vector(y)
}


#' Check that Models Are Fitted to the Same Response
#'
#' Stops when the numbers of observations differ, when the stored responses
#' are not exactly equal or when the case weights differ (no weights being
#' weights of 1); a likelihood ratio needs the same weighted data.
#'
#' @param models List of \code{gkwreg} objects.
#' @return \code{NULL}, invisibly.
#' @noRd
.gkw_check_same_response <- function(models) {
  n <- vapply(models, function(m) as.numeric(nobs(m)), numeric(1L))
  if (length(unique(n)) > 1L) {
    stop("models are not all fitted to the same number of observations (",
      paste(n, collapse = ", "), ")",
      call. = FALSE
    )
  }

  # Responses are compared exactly, for the models that store them
  responses <- Filter(Negate(is.null), lapply(models, .gkw_stored_response))
  for (y in responses[-1L]) {
    if (!isTRUE(all(y == responses[[1L]]))) {
      stop("models are not all fitted to the same response values",
        call. = FALSE
      )
    }
  }

  weights <- lapply(models, function(m) {
    w <- m$weights
    if (is.null(w)) rep(1, length(m$fitted.values)) else w
  })
  for (w in weights[-1L]) {
    if (length(w) != length(weights[[1L]]) || !all(w == weights[[1L]])) {
      stop("models are not all fitted with the same weights", call. = FALSE)
    }
  }
  invisible(NULL)
}


#' Is the Linear Predictor of One Model Contained in That of Another
#'
#' @param small,large \code{gkwreg} objects fitted to the same observations.
#' @param param Name of a parameter modeled by both.
#' @return \code{TRUE} if the columns of the design matrix of \code{small}
#'   lie in the column space of that of \code{large}. Without stored model
#'   frames or design matrices the term labels and intercepts are compared.
#' @noRd
.gkw_part_contained <- function(small, large, param) {
  X <- tryCatch(
    list(model.matrix(small, param), model.matrix(large, param)),
    error = function(e) NULL
  )
  if (!is.null(X) && nrow(X[[1L]]) == nrow(X[[2L]])) {
    # Appending the smaller design must not raise the rank of the larger one
    return(qr(cbind(X[[2L]], X[[1L]]))$rank == qr(X[[2L]])$rank)
  }

  # Term labels with the variables of an interaction in a fixed order
  term_labels <- function(tt) {
    vapply(strsplit(attr(tt, "term.labels"), ":", fixed = TRUE), function(v) {
      paste(sort(v), collapse = ":")
    }, character(1L))
  }
  ts <- small$terms[[param]]
  tl <- large$terms[[param]]
  all(term_labels(ts) %in% term_labels(tl)) &&
    attr(ts, "intercept") <= attr(tl, "intercept")
}


#' Reason Why One Model Is Not Nested in Another
#'
#' Every family fixes the parameters it does not model at the same values
#' (alpha = 1, beta = 1, gamma = 1, delta = 0, lambda = 1), so a family is
#' nested in another when its modeled parameters are a subset of the other's.
#'
#' @param small,large \code{gkwreg} objects, \code{small} with fewer
#'   coefficients.
#' @return \code{NULL} if \code{small} is nested in \code{large}, otherwise a
#'   character string with the reason.
#' @noRd
.gkw_not_nested <- function(small, large) {
  shared <- small$param_names
  if (!all(shared %in% large$param_names)) {
    return(paste0(
      "family '", small$family, "' is not nested in family '",
      large$family, "'"
    ))
  }

  for (p in shared) {
    if (!identical(small$link[[p]], large$link[[p]]) ||
      !identical(small$link_scale[[p]], large$link_scale[[p]])) {
      return(paste0("the link of ", p, " differs"))
    }
    if (!.gkw_part_contained(small, large, p)) {
      return(paste0(
        "the linear predictor of ", p,
        " in the smaller model is not contained in that of the larger model"
      ))
    }
  }

  # A bounded link reaches the value the smaller family fixes only below
  # its scale
  for (p in setdiff(large$param_names, shared)) {
    scale <- large$link_scale[[p]]
    if (!is.na(scale) && scale <= small$fixed_params[[p]]) {
      return(paste0(
        "the link scale of ", p, " excludes the value fixed by family '",
        small$family, "'"
      ))
    }
  }

  NULL
}


#' Likelihood Ratio Comparison of Two Models
#'
#' @param small,large \code{gkwreg} objects fitted to the same response,
#'   ordered by number of coefficients.
#' @param names Character vector with the two model names, for the warnings.
#' @return A list with \code{df} (difference in the number of coefficients),
#'   \code{statistic} and \code{p.value}. The statistic is \code{NA} for
#'   models with the same number of coefficients and for a log-likelihood
#'   that falls by more than \code{.gkw_lrt_tol}; a smaller fall gives 0. The
#'   p-value is \code{NA} whenever the statistic is, and for models that are
#'   not nested.
#' @noRd
.gkw_lrt <- function(small, large, names) {
  df <- large$npar - small$npar
  ll_diff <- as.numeric(logLik(large)) - as.numeric(logLik(small))
  pair <- paste0("'", names[1L], "' and '", names[2L], "'")

  if (df == 0) {
    warning("the models have the same number of coefficients; no test is ",
      "computed",
      call. = FALSE
    )
    return(list(df = df, statistic = NA_real_, p.value = NA_real_))
  }

  reason <- .gkw_not_nested(small, large)
  if (!is.null(reason)) {
    warning("models ", pair, " are not nested (", reason,
      "); no p-value is computed",
      call. = FALSE
    )
    return(list(df = df, statistic = 2 * ll_diff, p.value = NA_real_))
  }

  # The tolerance is per unit of the mean weight
  if (ll_diff / .gkw_weight_scale(large$weights) < -.gkw_lrt_tol) {
    warning("the log-likelihood of ", pair, " decreases as parameters are ",
      "added: the models are not nested or a fit did not reach its maximum; ",
      "no test is computed",
      call. = FALSE
    )
    return(list(df = df, statistic = NA_real_, p.value = NA_real_))
  }

  # A fall within the tolerance is numerical noise: the statistic is zero
  statistic <- max(2 * ll_diff, 0)
  list(
    df = df, statistic = statistic,
    p.value = pchisq(statistic, df = df, lower.tail = FALSE)
  )
}


#' @keywords internal
#' @noRd
.anova_multiple_gkwreg <- function(models, model_names, test) {
  .gkw_check_same_response(models)

  # Models from the fewest to the most coefficients
  npar <- vapply(models, function(m) as.numeric(m$npar), numeric(1L))
  ord <- order(npar)
  models <- models[ord]
  model_names <- model_names[ord]
  n_models <- length(models)

  deviances <- vapply(models, function(m) -2 * as.numeric(logLik(m)), numeric(1L))
  df_resid <- vapply(models, function(m) as.numeric(nobs(m)), numeric(1L)) - npar[ord]

  # Each model against the one before it
  df_diff <- dev_diff <- pvals <- rep(NA_real_, n_models)
  for (i in seq_len(n_models)[-1L]) {
    lrt <- .gkw_lrt(models[[i - 1L]], models[[i]], model_names[c(i - 1L, i)])
    df_diff[i] <- lrt$df
    dev_diff[i] <- lrt$statistic
    pvals[i] <- lrt$p.value
  }

  result <- data.frame(
    "Resid. Df" = df_resid,
    "Resid. Dev" = deviances,
    "Df" = df_diff,
    "Deviance" = dev_diff,
    check.names = FALSE,
    row.names = make.unique(model_names),
    stringsAsFactors = FALSE
  )
  if (test == "Chisq") {
    result[["Pr(>Chi)"]] <- pvals
  }

  # Heading with the formula and the family of each model
  heading <- c("Analysis of Deviance Table\n")
  for (i in seq_len(n_models)) {
    heading <- c(heading, paste0(
      "Model ", i, ": ",
      paste(deparse(formula(models[[i]])), collapse = " "),
      ", family = \"", models[[i]]$family, "\""
    ))
  }
  attr(result, "heading") <- heading

  class(result) <- c("anova.gkwreg", "anova", "data.frame")
  result
}

#' @title Print an analysis of deviance table
#'
#' @description
#' Prints the table returned by \code{\link{anova.gkwreg}}.
#'
#' @param x An object of class \code{"anova.gkwreg"}.
#' @param digits Number of decimal places of the deviances. Default
#'   \code{max(getOption("digits") - 2, 3)}.
#' @param signif.stars Logical. If \code{TRUE}, p-values are marked with
#'   significance stars. Default \code{getOption("show.signif.stars", TRUE)}.
#' @param dig.tst Number of significant digits of the p-values. Default
#'   \code{digits}.
#' @param ... Not used.
#'
#' @return The object \code{x}, invisibly.
#'
#' @seealso \code{\link{anova.gkwreg}}
#'
#' @importFrom stats symnum
#' @method print anova.gkwreg
#' @export
print.anova.gkwreg <- function(x, digits = max(getOption("digits") - 2L, 3L),
                               signif.stars = getOption("show.signif.stars", TRUE),
                               dig.tst = digits,
                               ...) {
  # Print heading
  if (!is.null(attr(x, "heading"))) {
    cat(paste(attr(x, "heading"), collapse = "\n"), "\n\n", sep = "")
  }

  # Check if there are p-values
  has_pval <- "Pr(>Chi)" %in% names(x)

  # Create a matrix for printing (preserves formatting better)
  x_mat <- as.matrix(x)

  # Format each column
  for (i in seq_len(ncol(x))) {
    col_vals <- x[[i]]
    if (is.numeric(col_vals)) {
      # Format numeric columns
      formatted <- character(length(col_vals))
      for (j in seq_along(col_vals)) {
        if (is.na(col_vals[j])) {
          formatted[j] <- ""
        } else if (names(x)[i] == "Pr(>Chi)") {
          # Special formatting for p-values
          formatted[j] <- format.pval(col_vals[j], digits = dig.tst, eps = 1e-4)
        } else {
          # Regular numeric formatting
          formatted[j] <- format(round(col_vals[j], digits = digits),
            nsmall = ifelse(names(x)[i] %in% c("Df"), 0, digits)
          )
        }
      }
      x_mat[, i] <- formatted
    }
  }

  # Convert to data frame for printing
  x_print <- as.data.frame(x_mat, stringsAsFactors = FALSE)
  names(x_print) <- names(x)
  rownames(x_print) <- rownames(x)

  # Add significance stars if requested
  if (has_pval && signif.stars) {
    pval_col <- x[["Pr(>Chi)"]]
    stars <- symnum(pval_col,
      corr = FALSE,
      na = FALSE,
      cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
      symbols = c("***", "**", "*", ".", " ")
    )
    x_print[[ncol(x_print) + 1]] <- format(stars)
    names(x_print)[ncol(x_print)] <- ""
  }

  # Print the table
  print(x_print, quote = FALSE, right = TRUE, row.names = TRUE)

  # Print legend if stars are shown
  if (has_pval && signif.stars) {
    cat("---\n")
    cat("Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  }

  invisible(x)
}


#' @title Likelihood ratio test for two nested generalized Kumaraswamy regression models
#'
#' @description
#' Compares two nested \code{"gkwreg"} models, fitted to the same response, by a
#' likelihood ratio test.
#'
#' @param object,object2 Objects of class \code{"gkwreg"}, in any order; the
#'   model with fewer coefficients is the restricted one.
#'
#' @details
#' The statistic is \eqn{LR = 2(\ell_1 - \ell_0)}, with \eqn{\ell_0} and
#' \eqn{\ell_1} the log-likelihoods of the restricted and of the full model,
#' referred to the chi-squared distribution with degrees of freedom equal to the
#' difference in the number of coefficients. The requirements on the two models,
#' and the cases that give a warning and \code{NA} results, are those of
#' \code{\link{anova.gkwreg}}.
#'
#' @return An object of class \code{"htest"} with components \code{statistic}
#'   (the likelihood ratio statistic), \code{parameter} (the degrees of
#'   freedom), \code{p.value}, \code{method} and \code{data.name} (the names of
#'   the restricted and of the full model).
#'
#' @seealso \code{\link{anova.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit1 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
#' fit2 <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' lrtest(fit1, fit2)
#'
#' @importFrom stats pchisq
#' @export
lrtest <- function(object, object2) {
  if (!inherits(object, "gkwreg") || !inherits(object2, "gkwreg")) {
    stop("both 'object' and 'object2' must be of class 'gkwreg'", call. = FALSE)
  }

  models <- list(object, object2)
  model_names <- c(
    paste(deparse(substitute(object)), collapse = " "),
    paste(deparse(substitute(object2)), collapse = " ")
  )
  .gkw_check_same_response(models)

  # The model with fewer coefficients is the restricted one
  ord <- order(c(object$npar, object2$npar))
  lrt <- .gkw_lrt(models[[ord[1L]]], models[[ord[2L]]], model_names[ord])

  result <- list(
    statistic = c(LRT = lrt$statistic),
    parameter = c(df = lrt$df),
    p.value = lrt$p.value,
    method = "Likelihood Ratio Test for Nested GKw Models",
    data.name = paste(model_names[ord], collapse = " vs ")
  )
  class(result) <- "htest"
  result
}
