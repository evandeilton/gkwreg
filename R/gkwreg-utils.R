#' Get Parameter Information for a GKw Family Distribution
#'
#' @param family The GKw family distribution name.
#' @return A list with \code{names}, the modeled parameters in formula-part
#'   order, and \code{fixed}, the values of the parameters the family fixes.
#' @noRd
.get_family_param_info <- function(family) {
  family_params <- list(
    gkw = list(
      names = c("alpha", "beta", "gamma", "delta", "lambda"),
      fixed = list()
    ),
    bkw = list(
      names = c("alpha", "beta", "gamma", "delta"),
      fixed = list(lambda = 1)
    ),
    kkw = list(
      names = c("alpha", "beta", "delta", "lambda"),
      fixed = list(gamma = 1)
    ),
    ekw = list(
      names = c("alpha", "beta", "lambda"),
      fixed = list(gamma = 1, delta = 0)
    ),
    mc = list(
      names = c("gamma", "delta", "lambda"),
      fixed = list(alpha = 1, beta = 1)
    ),
    kw = list(
      names = c("alpha", "beta"),
      fixed = list(gamma = 1, delta = 0, lambda = 1)
    ),
    beta = list(
      names = c("gamma", "delta"),
      fixed = list(alpha = 1, beta = 1, lambda = 1)
    )
  )

  family_params[[family]]
}


# Supported links and their codes in src/gkwreg.cpp. The log link maps onto
# (0, Inf); the bounded links map onto (0, link_scale).
.gkw_links <- c(log = 1L, logit = 2L, probit = 3L, cauchy = 4L, cloglog = 5L)
.gkw_bounded_links <- c("logit", "probit", "cauchy", "cloglog")


#' Process Link Functions for GKw Regression
#'
#' @param link \code{NULL}, one link name for all modeled parameters, or a
#'   named list or character vector of link names.
#' @param param_names Names of the modeled parameters of the family.
#' @return A named list with the link of every modeled parameter.
#' @noRd
.process_link <- function(link, param_names) {
  # Every parameter is positive and unbounded, so the default link is log
  link_list <- as.list(rep("log", length(param_names)))
  names(link_list) <- param_names

  if (is.null(link)) {
    return(link_list)
  }

  if (!(is.character(link) || is.list(link)) || length(link) == 0L ||
    !all(vapply(link, function(l) is.character(l) && length(l) == 1L, NA))) {
    stop("'link' must be a link name or a named list of link names",
      call. = FALSE
    )
  }

  unsupported <- setdiff(unlist(link), names(.gkw_links))
  if (length(unsupported) > 0L) {
    stop("Unsupported link function(s): ",
      paste(unsupported, collapse = ", "), ". Supported links: ",
      paste(names(.gkw_links), collapse = ", "),
      call. = FALSE
    )
  }

  # One unnamed link applies to every modeled parameter
  if (length(link) == 1L && is.null(names(link))) {
    link_list[] <- link[[1L]]
    return(link_list)
  }

  # Named links apply to the parameters they name; the others keep log
  link_names <- names(link)
  if (is.null(link_names) || !all(link_names %in% param_names) ||
    anyDuplicated(link_names)) {
    stop("'link' must name modeled parameters of the family (",
      paste(param_names, collapse = ", "), "), each once",
      call. = FALSE
    )
  }
  link_list[link_names] <- as.list(link)

  link_list
}


#' Process Link Scales for GKw Regression
#'
#' @param link_scale \code{NULL}, one positive number for all bounded-link
#'   parameters, or a named list or numeric vector of positive numbers.
#' @param link_list Named list with the link of every modeled parameter.
#' @return A named list with the scale of every modeled parameter: the upper
#'   bound of the parameter under a bounded link, \code{NA} under the log link.
#' @noRd
.process_link_scale <- function(link_scale, link_list) {
  param_names <- names(link_list)
  bounded <- param_names[unlist(link_list) %in% .gkw_bounded_links]

  # Bounded links map onto (0, 10) unless a scale is given
  scale_list <- as.list(rep(NA_real_, length(param_names)))
  names(scale_list) <- param_names
  scale_list[bounded] <- 10

  if (is.null(link_scale)) {
    return(scale_list)
  }

  if (!(is.numeric(link_scale) || is.list(link_scale)) ||
    length(link_scale) == 0L ||
    !all(vapply(link_scale, function(s) {
      is.numeric(s) && length(s) == 1L && is.finite(s) && s > 0
    }, NA))) {
    stop("'link_scale' must be a positive finite number or a named list of ",
      "positive finite numbers",
      call. = FALSE
    )
  }

  # One unnamed scale applies to every parameter with a bounded link
  if (length(link_scale) == 1L && is.null(names(link_scale))) {
    if (length(bounded) == 0L) {
      stop("'link_scale' is the upper bound of a parameter with a bounded ",
        "link (", paste(.gkw_bounded_links, collapse = ", "),
        "); no parameter has one",
        call. = FALSE
      )
    }
    scale_list[bounded] <- as.numeric(link_scale[[1L]])
    return(scale_list)
  }

  scale_names <- names(link_scale)
  if (is.null(scale_names) || !all(scale_names %in% param_names) ||
    anyDuplicated(scale_names)) {
    stop("'link_scale' must name modeled parameters of the family (",
      paste(param_names, collapse = ", "), "), each once",
      call. = FALSE
    )
  }

  # The log link is unbounded and has no scale
  unbounded <- setdiff(scale_names, bounded)
  if (length(unbounded) > 0L) {
    stop("'link_scale' is the upper bound of a parameter with a bounded ",
      "link (", paste(.gkw_bounded_links, collapse = ", "), "); ",
      paste(unbounded, collapse = ", "), " use",
      if (length(unbounded) == 1L) "s", " the log link",
      call. = FALSE
    )
  }
  scale_list[scale_names] <- lapply(link_scale, as.numeric)

  scale_list
}


#' Format Coefficient Names from the Design Matrices
#'
#' @param param_names Names of the modeled parameters.
#' @param model_data Model data list including the design matrices.
#' @return Vector of coefficient names of the form \code{parameter:term}.
#' @noRd
.format_coefficient_names <- function(param_names, model_data) {
  unlist(lapply(param_names, function(param) {
    paste0(param, ":", colnames(model_data$matrices[[param]]))
  }))
}


#' Terms of One Formula Part
#'
#' @param formula A \code{Formula} object with one response.
#' @param part Index of the right-hand side part; \code{NA} for an
#'   intercept-only part.
#' @param data The \code{data} argument of the fit, used to expand \code{.}.
#' @param full_terms Terms of the model frame.
#' @return A terms object without response.
#' @noRd
.part_terms <- function(formula, part, data, full_terms) {
  if (is.na(part)) {
    return(stats::terms(~1))
  }

  part_terms <- stats::delete.response(
    stats::terms(formula, data = data, rhs = part)
  )

  # Reuse the prediction calls of the model frame (poly(), scale(), ...)
  as_text <- function(v) paste(deparse(v, width.cutoff = 500L), collapse = " ")
  idx <- match(
    vapply(attr(part_terms, "variables"), as_text, ""),
    vapply(attr(full_terms, "variables"), as_text, "")
  )
  attr(part_terms, "predvars") <- attr(full_terms, "predvars")[idx]

  part_terms
}


#' Check the Design Matrix of One Parameter
#'
#' @param X Design matrix.
#' @param param Name of the parameter the matrix belongs to.
#' @param positive Logical; \code{TRUE} if \code{X} holds the rows with
#'   positive weight only, which the error message then names.
#' @return \code{NULL}, invisibly; an error if the matrix cannot be used.
#' @noRd
.check_design <- function(X, param, positive = FALSE) {
  if (ncol(X) == 0L) {
    stop("The formula part for '", param, "' has no terms; use '1' for an ",
      "intercept-only part",
      call. = FALSE
    )
  }

  if (any(!is.finite(X))) {
    stop("The design matrix for '", param, "' has missing or infinite values",
      call. = FALSE
    )
  }

  # Columns that are linear combinations of others leave coefficients undefined
  qr_x <- qr(X, tol = 1e-7)
  if (qr_x$rank < ncol(X)) {
    aliased <- colnames(X)[qr_x$pivot[-seq_len(qr_x$rank)]]
    stop("The design matrix for '", param, "' is rank deficient ",
      if (positive) "on the observations with positive weight ",
      "(rank ", qr_x$rank, ", ", ncol(X), " columns). Remove constant or ",
      "collinear terms: ", paste(aliased, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(NULL)
}


#' Design Matrices from the Model Frame
#'
#' @param mf Model frame built from the full formula.
#' @param formula The \code{Formula} object the frame was built from.
#' @param data The \code{data} argument of the fit, used to expand \code{.}.
#' @param param_names Names of the modeled parameters, in formula-part order.
#' @param contrasts Optional list of contrasts for factors.
#' @return A list with, per parameter, the design \code{matrices},
#'   \code{terms}, factor \code{levels} and \code{contrasts}; \code{terms} also
#'   holds the terms of the frame as \code{full}.
#' @noRd
.extract_model_data <- function(mf, formula, data, param_names, contrasts) {
  full_terms <- attr(mf, "terms")
  n_parts <- length(formula)[2L]

  model_data <- list(
    matrices = list(),
    terms = list(full = full_terms),
    levels = list(),
    contrasts = list()
  )

  for (i in seq_along(param_names)) {
    param <- param_names[i]

    # Formula part i belongs to the i-th parameter; missing parts are
    # intercept-only
    part_terms <- .part_terms(
      formula, if (i <= n_parts) i else NA, data, full_terms
    )

    # Contrasts apply to the factors that appear in this part
    part_vars <- rownames(attr(part_terms, "factors"))
    X <- stats::model.matrix(part_terms, mf,
      contrasts.arg = contrasts[names(contrasts) %in% part_vars]
    )
    .check_design(X, param)

    model_data$matrices[[param]] <- X
    model_data$terms[[param]] <- part_terms
    model_data$levels[[param]] <- stats::.getXlevels(part_terms, mf)
    model_data$contrasts[param] <- list(attr(X, "contrasts"))
  }

  model_data
}


#' Validate the Response of a GKw Regression
#'
#' @param y Response taken from the model frame.
#' @return The response as a numeric vector.
#' @noRd
.validate_response <- function(y) {
  if (is.null(y) || !is.numeric(y) || !is.null(dim(y))) {
    stop("The response must be a numeric vector", call. = FALSE)
  }

  if (anyNA(y)) {
    stop("The response contains missing values", call. = FALSE)
  }

  # The density is defined on the open unit interval only
  outside <- y <= 0 | y >= 1
  if (any(outside)) {
    stop("The response must be in the open interval (0, 1); ", sum(outside),
      " of ", length(y), " values are outside it (range ",
      format(min(y)), " to ", format(max(y)), ")",
      call. = FALSE
    )
  }

  stats::setNames(as.numeric(y), names(y))
}


#' Validate the Case Weights of a GKw Regression
#'
#' @param w Weights taken from the model frame, \code{NULL} without weights.
#' @return The weights as a double vector, or \code{NULL}.
#' @noRd
.validate_weights <- function(w) {
  if (is.null(w)) {
    return(NULL)
  }
  if (!is.numeric(w) || !is.null(dim(w))) {
    stop("'weights' must be a numeric vector", call. = FALSE)
  }
  w <- as.double(w)
  if (any(!is.finite(w)) || any(w < 0)) {
    stop("'weights' must be finite and non-negative", call. = FALSE)
  }
  if (!any(w > 0)) {
    stop("At least one weight must be positive", call. = FALSE)
  }
  if (!is.finite(sum(w))) {
    stop("'weights' are too large: their sum is not finite", call. = FALSE)
  }
  w
}


#' Inverse Link of a Distribution Parameter
#'
#' The exponential of \code{log_inv_link()} in \code{src/gkwreg.cpp}, which
#' works with the logarithm of the parameter.
#'
#' @param eta Numeric vector of linear predictors.
#' @param link Name of the link function.
#' @param scale Upper bound of the parameter under a bounded link; not used by
#'   the log link.
#' @return Numeric vector of parameter values: in (0, Inf) for the log link
#'   and in (0, \code{scale}) for the bounded links.
#' @noRd
.inv_link <- function(eta, link, scale = NA_real_) {
  switch(link,
    "log" = exp(eta),
    "logit" = scale * stats::plogis(eta),
    "probit" = scale * stats::pnorm(eta),
    "cauchy" = scale * stats::pcauchy(eta),
    # 1 - exp(-exp(eta)) without cancellation for small exp(eta)
    "cloglog" = -scale * expm1(-exp(eta)),
    stop("Unsupported link function: ", link, call. = FALSE)
  )
}


#' Link of a Distribution Parameter
#'
#' @param value Numeric vector of parameter values.
#' @param link Name of the link function.
#' @param scale Upper bound of the parameter under a bounded link.
#' @return Numeric vector of linear predictors; \code{NaN} or infinite for a
#'   value outside the image of the inverse link.
#' @noRd
.link_fun <- function(value, link, scale = NA_real_) {
  suppressWarnings(switch(link,
    "log" = log(value),
    "logit" = stats::qlogis(value / scale),
    "probit" = stats::qnorm(value / scale),
    "cauchy" = stats::qcauchy(value / scale),
    "cloglog" = log(-log1p(-value / scale)),
    stop("Unsupported link function: ", link, call. = FALSE)
  ))
}


#' Logarithm of an Inverse Link
#'
#' @param eta Linear predictor.
#' @param link,scale Link and link scale.
#' @return \code{log(.inv_link(eta, link, scale))}, without overflow to
#'   \code{Inf} or underflow to 0 of the parameter itself.
#' @noRd
.log_inv_link <- function(eta, link, scale = NA_real_) {
  switch(link,
    "log" = eta,
    "logit" = log(scale) + stats::plogis(eta, log.p = TRUE),
    "probit" = log(scale) + stats::pnorm(eta, log.p = TRUE),
    "cauchy" = log(scale) + stats::pcauchy(eta, log.p = TRUE),
    # log(1 - exp(-u)) with u = exp(eta); it is eta where u is below 1e-17
    "cloglog" = log(scale) + ifelse(eta < -40, eta, log(-expm1(-exp(eta)))),
    stop("Unsupported link function: ", link, call. = FALSE)
  )
}


#' Rows Evaluated from the Logarithms of the Parameters
#'
#' @param params n x 5 matrix of alpha, beta, gamma, delta and lambda.
#' @param log_params Their logarithms, or \code{NULL}.
#' @return Logical vector: rows outside the range of a double whose
#'   logarithms are all finite (\code{-Inf} allowed for delta = 0). Only
#'   alpha, beta and lambda may overflow or underflow: gamma and delta are
#'   used in natural scale, so gamma must be finite and positive and delta
#'   finite.
#' @noRd
.gkw_on_log <- function(params, log_params) {
  if (is.null(log_params)) {
    return(rep(FALSE, nrow(params)))
  }
  finite <- is.finite(log_params)
  finite[, 4L] <- finite[, 4L] | log_params[, 4L] == -Inf
  shapes <- is.finite(params[, 3L]) & params[, 3L] > 0 &
    is.finite(params[, 4L])
  !.gkw_valid_rows(params) & rowSums(is.na(params)) == 0 &
    rowSums(!finite) == 0 & shapes %in% TRUE
}


#' Per-Observation Parameters from Design Matrices
#'
#' @param X Named list with one design matrix per modeled parameter.
#' @param coefficients Coefficient vector named \code{parameter:term}.
#' @param family Family name.
#' @param link,link_scale Named lists with the link and link scale of every
#'   modeled parameter.
#' @return A list with \code{params}, the n x 5 matrix of alpha, beta, gamma,
#'   delta and lambda; \code{log_params}, their logarithms, finite where a
#'   parameter overflows or underflows; and \code{eta}, the matrix of linear
#'   predictors with one column per modeled parameter.
#' @noRd
.gkw_param_matrix <- function(X, coefficients, family, link, link_scale) {
  info <- .get_family_param_info(family)
  all_params <- c("alpha", "beta", "gamma", "delta", "lambda")
  n <- nrow(X[[info$names[1L]]])

  params <- matrix(NA_real_, n, 5L, dimnames = list(NULL, all_params))
  eta <- matrix(NA_real_, n, length(info$names), dimnames = list(NULL, info$names))

  # Parameters fixed by the family take the value of the family table
  for (p in names(info$fixed)) {
    params[, p] <- info$fixed[[p]]
  }
  # delta = 0 gives -Inf, which the moments routine accepts
  log_params <- log(params)

  # Coefficients belong to the parameter named before the first colon
  owner <- sub(":.*$", "", names(coefficients))
  for (p in info$names) {
    eta[, p] <- drop(X[[p]] %*% coefficients[owner == p])
    params[, p] <- .inv_link(eta[, p], link[[p]], link_scale[[p]])
    log_params[, p] <- .log_inv_link(eta[, p], link[[p]], link_scale[[p]])
  }

  list(params = params, log_params = log_params, eta = eta)
}


#' Design Matrices of a Fitted Model
#'
#' @param object A \code{gkwreg} object.
#' @param newdata Optional data frame; \code{NULL} for the data of the fit.
#' @param na.action Function applied to the model frame of \code{newdata}.
#' @return A list with \code{X}, one design matrix per modeled parameter, and
#'   \code{na.action}, the rows removed from \code{newdata}, if any; always
#'   \code{NULL} for the data of the fit.
#' @noRd
.gkw_design <- function(object, newdata = NULL, na.action = stats::na.pass) {
  param_names <- object$param_names
  in_sample <- is.null(newdata)

  if (in_sample) {
    if (!is.null(object$x)) {
      return(list(X = object$x, na.action = NULL))
    }
    if (is.null(object$model)) {
      stop("The linear predictors of the fit need its model frame or design ",
        "matrices; fit with 'model = TRUE' or 'x = TRUE'",
        call. = FALSE
      )
    }
    mf <- object$model
  } else {
    # One model frame for every formula part, with the factor levels and the
    # prediction calls (poly(), scale(), ...) of the fit
    full_terms <- stats::delete.response(object$terms$full)
    xlev <- do.call(c, unname(object$levels))
    xlev <- xlev[!duplicated(names(xlev))]
    # The contrasts of the fit are applied below, so a contrasts attribute
    # of a factor in `newdata` is not used
    for (v in intersect(names(xlev), names(newdata))) {
      if (is.factor(newdata[[v]])) attr(newdata[[v]], "contrasts") <- NULL
    }
    mf <- stats::model.frame(full_terms, newdata,
      na.action = na.action, xlev = xlev
    )
    if (!is.null(classes <- attr(full_terms, "dataClasses"))) {
      stats::.checkMFClasses(classes, mf)
    }
  }

  X <- lapply(param_names, function(p) {
    stats::model.matrix(object$terms[[p]], mf, contrasts.arg = object$contrasts[[p]])
  })
  names(X) <- param_names

  # Rows dropped when the model was fitted are not rows of the fit
  list(X = X, na.action = if (in_sample) NULL else attr(mf, "na.action"))
}


#' Per-Observation Parameters of a Fitted Model
#'
#' @param object A \code{gkwreg} object.
#' @param newdata Optional data frame; \code{NULL} for the data of the fit.
#' @param na.action Function applied to the model frame of \code{newdata}.
#' @param eta Logical; are the linear predictors needed?
#' @return A list with \code{params}, the n x 5 parameter matrix,
#'   \code{log_params}, their logarithms as in \code{.gkw_param_matrix()},
#'   \code{eta}, the linear predictors (\code{NULL} unless computed), and
#'   \code{na.action}, the rows removed from \code{newdata}, if any.
#' @noRd
.gkw_params <- function(object, newdata = NULL, na.action = stats::na.pass,
                        eta = FALSE) {
  # The fit stores its per-observation parameters, computed by
  # .gkw_param_matrix() at the estimates
  if (is.null(newdata) && !eta && !is.null(object$parameter_vectors)) {
    params <- do.call(cbind, object$parameter_vectors)
    colnames(params) <- sub("Vec$", "", colnames(params))
    # Parameters that overflow or underflow need the linear predictors
    if (all(.gkw_valid_rows(params) | rowSums(is.na(params)) > 0) ||
      (is.null(object$x) && is.null(object$model))) {
      return(list(
        params = params, log_params = log(params), eta = NULL,
        na.action = NULL
      ))
    }
  }

  design <- .gkw_design(object, newdata, na.action)
  out <- .gkw_param_matrix(
    design$X, object$coefficients, object$family, object$link, object$link_scale
  )
  out$na.action <- design$na.action
  out
}


#' Mean and Variance by Adaptive Quadrature
#'
#' @param params Matrix of parameter rows (alpha, beta, gamma, delta, lambda)
#'   inside the parameter space.
#' @return Two-column matrix with E(Y) and Var(Y), computed in
#'   \code{src/moments.cpp}; \code{NA} for a moment whose estimated relative
#'   error is above 1e-8.
#' @noRd
.gkw_moments_quadrature <- function(params) {
  # delta = 0 gives -Inf, which the routine accepts
  log_params <- log(params)
  storage.mode(log_params) <- "double"
  .Call(C_gkw_moments, log_params)
}


#' Rows of a parameter matrix inside the parameter space
#'
#' @param params Matrix with columns alpha, beta, gamma, delta, lambda.
#' @return Logical vector: all values finite, delta non-negative and the
#'   other parameters positive. Parameters that overflow or underflow in
#'   double precision fail this test.
#' @noRd
.gkw_valid_rows <- function(params) {
  rowSums(!is.finite(params)) == 0 &
    rowSums(params[, -4L, drop = FALSE] <= 0) == 0 &
    params[, 4L] >= 0
}

#' Mean and Variance of the Response
#'
#' @param params n x 5 matrix of alpha, beta, gamma, delta and lambda.
#' @param family Family name.
#' @param warn Moments whose failure is reported with a warning.
#' @param log_params Optional logarithms of \code{params}, as given by
#'   \code{.gkw_param_matrix()}. Rows where a parameter overflows or
#'   underflows are then integrated from them.
#' @return A list with the vectors \code{mean} and \code{variance}; \code{NA}
#'   for rows outside the parameter space and for moments that cannot be
#'   computed.
#' @noRd
.gkw_moments <- function(params, family, warn = c("mean", "variance"),
                         log_params = NULL) {
  n <- nrow(params)
  mu <- variance <- rep(NA_real_, n)
  ok <- .gkw_valid_rows(params)
  # A parameter that overflows or underflows in double precision is still a
  # point of the parameter space if its logarithm is finite
  on_log <- .gkw_on_log(params, log_params)
  if (any(on_log)) {
    integrated <- .Call(C_gkw_moments, log_params[on_log, , drop = FALSE])
    mu[on_log] <- integrated[, 1L]
    variance[on_log] <- integrated[, 2L]
  }
  # Rows with estimates outside the parameter space are reported below;
  # rows with missing values are not
  outside <- sum(!ok & !on_log & rowSums(is.na(params)) == 0)
  failed <- function(v) outside + sum(is.na(v[on_log]))
  if (!any(ok)) {
    .warn_moments(warn, c(mean = failed(mu), variance = failed(variance)))
    return(list(mean = mu, variance = variance))
  }
  p <- params[ok, , drop = FALSE]

  # Var(Y) = E(Y^2) - E(Y)^2. At or below 1e-3 of the squared mean the
  # difference loses digits and the variance is integrated
  from_raw <- function(m1, m2) {
    v <- m2 - m1^2
    r <- which(v <= 1e-3 * m1^2)
    if (length(r)) v[r] <- .gkw_moments_quadrature(p[r, , drop = FALSE])[, 2L]
    cbind(m1, v)
  }

  moments <- switch(family,
    "beta" = {
      # Y ~ Beta(a, b) with a = gamma, b = delta + 1:
      # E(Y) = a / (a + b), Var(Y) = a b / ((a + b)^2 (a + b + 1))
      a <- p[, 3L]
      b <- p[, 4L] + 1
      cbind(a / (a + b), a * b / ((a + b)^2 * (a + b + 1)))
    },
    "kw" = {
      # E(Y^r) = beta B(1 + r / alpha, beta)
      from_raw(
        exp(log(p[, 2L]) + lbeta(1 + 1 / p[, 1L], p[, 2L])),
        exp(log(p[, 2L]) + lbeta(1 + 2 / p[, 1L], p[, 2L]))
      )
    },
    "mc" = {
      # Y^lambda ~ Beta(gamma, delta + 1), so
      # E(Y^r) = B(gamma + r / lambda, delta + 1) / B(gamma, delta + 1)
      base <- lbeta(p[, 3L], p[, 4L] + 1)
      from_raw(
        exp(lbeta(p[, 3L] + 1 / p[, 5L], p[, 4L] + 1) - base),
        exp(lbeta(p[, 3L] + 2 / p[, 5L], p[, 4L] + 1) - base)
      )
    },
    {
      # Equal parameter rows are integrated once
      key <- do.call(paste, c(as.data.frame(p), sep = "\r"))
      first <- !duplicated(key)
      unique_moments <- .gkw_moments_quadrature(p[first, , drop = FALSE])
      unique_moments[match(key, key[first]), , drop = FALSE]
    }
  )
  mu[ok] <- moments[, 1L]
  variance[ok] <- moments[, 2L]

  .warn_moments(warn, c(
    mean = failed(mu) + sum(is.na(mu[ok])),
    variance = failed(variance) + sum(is.na(variance[ok]))
  ))

  list(mean = mu, variance = variance)
}

# One warning per moment that could not be computed for some observations
.warn_moments <- function(warn, failed) {
  for (what in warn) {
    if (failed[[what]] > 0L) {
      warning("The ", what, " of the response could not be computed for ",
        failed[[what]], " observation(s); NA returned",
        call. = FALSE
      )
    }
  }
}


#' Warn About Rows Outside the Parameter Space
#'
#' @param params Matrix of alpha, beta, gamma, delta and lambda.
#' @param what The quantity that is \code{NA} for those rows, as the subject
#'   of the warning.
#' @param log_params Optional logarithms of \code{params}; rows evaluated
#'   from them are not reported.
#' @return \code{NULL}, invisibly. Rows with a missing parameter are not
#'   reported.
#' @noRd
.warn_outside <- function(params, what, log_params = NULL) {
  outside <- sum(!.gkw_valid_rows(params) & rowSums(is.na(params)) == 0 &
    !.gkw_on_log(params, log_params))
  if (outside > 0L) {
    warning("The ", what, " could not be computed for ",
      outside, " observation(s); NA returned",
      call. = FALSE
    )
  }
  invisible(NULL)
}


#' Distribution Functions at Per-Observation Parameters
#'
#' @param fun One of \code{gkwdist::dgkw}, \code{pgkw} or \code{qgkw}.
#' @param x Evaluation points, one per row of \code{params}.
#' @param params Matrix of alpha, beta, gamma, delta and lambda.
#' @param ... Further arguments of \code{fun}.
#' @param log_params Optional logarithms of \code{params}, as given by
#'   \code{.gkw_param_matrix()}. Rows where a parameter overflows or
#'   underflows are then evaluated by \code{.gkw_dist_log()}.
#' @return Numeric vector; \code{NA} where \code{x} is missing or the row
#'   is outside the parameter space.
#' @noRd
.gkw_dist <- function(fun, x, params, ..., log_params = NULL) {
  out <- rep(NA_real_, nrow(params))
  ok <- .gkw_valid_rows(params) & !is.na(x)
  if (any(ok)) {
    # The family is the gkw distribution with its fixed parameter values
    out[ok] <- fun(x[ok], params[ok, 1L], params[ok, 2L], params[ok, 3L],
      params[ok, 4L], params[ok, 5L], ...
    )
  }
  on_log <- .gkw_on_log(params, log_params) & !is.na(x)
  if (any(on_log)) {
    kind <- if (identical(fun, gkwdist::dgkw)) {
      "d"
    } else if (identical(fun, gkwdist::pgkw)) {
      "p"
    } else {
      "q"
    }
    out[on_log] <- .gkw_dist_log(
      kind, x[on_log], log_params[on_log, , drop = FALSE], ...
    )
  }
  out
}


#' Logarithm of phi(exp(lx)), where phi(x) = -log(1 - exp(-x))
#'
#' @param lx Logarithm of the argument; any value in [-Inf, Inf].
#' @return \code{log(phi(exp(lx)))}, accurate where \code{exp(lx)}
#'   overflows or underflows. phi is its own inverse.
#' @noRd
.log_phi_log <- function(lx) {
  out <- lx
  x <- exp(lx)
  # phi(x) = -log(x) + x/2 + O(x^2) for small x, e^-x (1 + O(e^-x)) for
  # large x
  small <- !is.na(lx) & lx < -30
  large <- !is.na(lx) & !small & x > 700
  mid <- !is.na(lx) & !small & !large
  out[small] <- log(-lx[small])
  out[large] <- -x[large]
  xm <- x[mid]
  out[mid] <- log(ifelse(xm <= log(2), -log(-expm1(-xm)), -log1p(-exp(-xm))))
  out
}


#' Logarithm of phi(s phi(exp(lx))), where phi(x) = -log(1 - exp(-x))
#'
#' @param lx Logarithm of the argument.
#' @param ls Logarithm of the factor s, finite.
#' @return \code{log(phi(s * phi(exp(lx))))}. The value is
#'   x - log(s) for large x, which is x in double precision once x overflows.
#' @noRd
.log_phi_scaled <- function(lx, ls) {
  ifelse(!is.na(lx) & lx > 700, lx, .log_phi_log(ls + .log_phi_log(lx)))
}


#' Logarithm of 1 - exp(a)
#'
#' @param a Numeric vector, at most 0.
#' @return \code{log(1 - exp(a))} without cancellation.
#' @noRd
.log1mexp <- function(a) {
  ifelse(a > -log(2), log(-expm1(a)), log1p(-exp(a)))
}


#' Logarithm of Gamma(1 + a)
#'
#' @param a Numeric vector, at least 0.
#' @return \code{lgamma(1 + a)}; for a below 1e-6, where 1 + a rounds off the
#'   digits of a, its expansion at a = 0 to second order.
#' @noRd
.lgamma1p <- function(a) {
  ifelse(a < 1e-6, a * digamma(1) + a^2 / 2 * trigamma(1), lgamma(1 + a))
}


#' Log Tails of a Gamma Variable from the Log of the Argument
#'
#' @param lz Logarithm of the argument.
#' @param shape Shape of the gamma distribution (unit rate).
#' @return List with \code{lower} and \code{upper}, log P(G <= z) and
#'   log P(G > z); below z = 1e-304 the leading term z^shape /
#'   Gamma(shape + 1) is used, since z underflows.
#' @noRd
.log_gamma_tails <- function(lz, shape) {
  z <- exp(lz)
  lower <- stats::pgamma(z, shape, log.p = TRUE)
  upper <- stats::pgamma(z, shape, lower.tail = FALSE, log.p = TRUE)
  deep <- !is.na(lz) & lz < -700
  lower[deep] <- shape[deep] * lz[deep] - .lgamma1p(shape[deep])
  upper[deep] <- .log1mexp(lower[deep])
  list(lower = lower, upper = upper)
}


#' Logarithm of a B(a, b)
#'
#' @param a,b Shapes of the beta distribution.
#' @param lbeta_ab \code{lbeta(a, b)}.
#' @return \code{log(a) + lbeta(a, b)}; for a below 1e-6, where the two terms
#'   cancel, its expansion at a = 0 to second order.
#' @noRd
.log_a_beta <- function(a, b, lbeta_ab) {
  out <- log(a) + lbeta_ab
  i <- which(a < 1e-6)
  out[i] <- a[i] * (digamma(1) - digamma(b[i])) +
    a[i]^2 / 2 * (trigamma(1) - trigamma(b[i]))
  out
}


#' Log of the Continued Fraction of a Beta Tail
#'
#' @param a,b Shapes of the beta distribution, a at least 1.
#' @param x,y The point and its complement 1 - x, with x below the mean.
#' @return \code{log(r)} such that P(X <= x) = x^a y^b r / B(a, b), from the
#'   continued fraction of Didonato and Morris (1992). It converges in few
#'   steps far below the mean; \code{NA} where it did not converge.
#' @noRd
.log_beta_fraction <- function(a, b, x, y) {
  n <- length(x)
  out <- rep(NA_real_, n)
  lambda <- ifelse(x < y, a - (a + b) * x, (a + b) * y - b)
  cc <- 1 + lambda
  c1 <- 1 + 1 / a
  p <- rep(1, n)
  s <- a + 1
  an <- rep(0, n)
  bn <- rep(1, n)
  an1 <- rep(1, n)
  bn1 <- cc / c1
  r <- c1 / cc
  act <- seq_len(n)
  for (k in 1:2000) {
    if (!length(act)) break
    ai <- a[act]
    tk <- k / ai
    w <- k * (b[act] - k) * x[act]
    e <- ai / s[act]
    alpha <- p[act] * (p[act] + b[act] / ai) * e^2 * w * x[act]
    e <- (tk + 1) / (c1[act] + 2 * tk)
    beta <- k + w / s[act] + e * (cc[act] + k * (y[act] + 1))
    p[act] <- tk + 1
    s[act] <- s[act] + 2
    u <- alpha * an[act] + beta * an1[act]
    v <- alpha * bn[act] + beta * bn1[act]
    r_new <- u / v
    done <- is.na(r_new) | abs(r_new - r[act]) <= 1e-15 * abs(r_new)
    # Rescaled so that the last denominator is 1
    an[act] <- an1[act] / v
    bn[act] <- bn1[act] / v
    an1[act] <- r_new
    bn1[act] <- 1
    r[act] <- r_new
    out[act[done]] <- r_new[done]
    act <- act[!done]
  }
  log(out)
}


#' Log of a Beta Tail Far below the Mean
#'
#' @param a,b Shapes of the beta distribution of X.
#' @param lx,ly Logarithms of the point x and of 1 - x.
#' @param lbeta_ab \code{lbeta(a, b)}.
#' @return log P(X <= exp(lx)), also where exp(lx) underflows.
#' @noRd
.log_beta_far_tail <- function(a, b, lx, ly, lbeta_ab) {
  x <- exp(lx)
  y <- exp(ly)
  # x^a / (a B(a, b)) where the remaining factors are 1 in double precision
  out <- a * lx - .log_a_beta(a, b, lbeta_ab)
  i <- which(x > 1e-300 & y > 1e-300 & a >= 1)
  if (length(i)) {
    # dbeta() at the smaller of x and y keeps the digits of both
    log_density <- ifelse(x[i] <= y[i],
      stats::dbeta(x[i], a[i], b[i], log = TRUE),
      stats::dbeta(y[i], b[i], a[i], log = TRUE)
    )
    out[i] <- log_density + lx[i] + ly[i] +
      .log_beta_fraction(a[i], b[i], x[i], y[i])
  }
  out
}


#' Chernoff Exponent of a Beta Tail
#'
#' With m = a / (a + b), the mean, returns a log(u / m) +
#' b log((1 - u) / (1 - m)), which bounds the log tail on the side of the
#' mean where u lies.
#'
#' @param w,lu,lv W = -log u, log u and log(1 - u).
#' @param a,b Shapes of the beta distribution.
#' @return Numeric vector, at most 0 up to rounding.
#' @noRd
.beta_exponent <- function(w, lu, lv, a, b) {
  out <- a * (lu + log1p(b / a)) + b * (lv + log1p(a / b))
  # Near the mean the two terms cancel to second order. With d = log(u / m)
  # and h = (1 - u) / (1 - m) - 1, the sum is -a (exp(d) - 1 - d) +
  # b (log(1 + h) - h), both by their series
  d <- log1p(b / a) - w
  h <- -(a / b) * expm1(d)
  i <- which(abs(d) < 0.01 & abs(h) < 0.01)
  if (length(i)) {
    d <- d[i]
    h <- h[i]
    ex <- 0
    lg <- 0
    for (k in 10:2) {
      ex <- (1 + ex) * d / k
      lg <- (-1)^(k - 1) / k + h * lg
    }
    # ex = (exp(d) - 1 - d) / d, lg = (log(1 + h) - h) / h^2
    out[i] <- -a[i] * d * ex + b[i] * h^2 * lg
  }
  out
}


#' Log Tails of a Beta Variable at exp(-W)
#'
#' For U with a beta distribution of shapes a and b, returns log P(U <= u)
#' and log P(U > u) at u = exp(-W), given log W:
#' \itemize{
#'   \item one shape at least 1e9 times the other (and 1): the gamma limits
#'     -(b + (a - 1)/2) log(1 - U) ~ Gamma(a) and
#'     (a + (b - 1)/2) W ~ Gamma(b);
#'   \item tails below exp(-300) and points that underflow:
#'     \code{.log_beta_far_tail()}, since \code{pbeta(log.p = TRUE)} may
#'     return wrong values there;
#'   \item both shapes above 1e18: the normal limit of the signed root of the
#'     deviance;
#'   \item otherwise \code{pbeta()} at the smaller of u and 1 - u.
#' }
#'
#' @param lw Logarithm of W; any value in [-Inf, Inf].
#' @param a,b Shapes of the beta distribution, finite and positive.
#' @param lbeta_ab \code{lbeta(a, b)}.
#' @return List with \code{lower} and \code{upper}, the log tails.
#' @noRd
.log_beta_tails <- function(lw, a, b, lbeta_ab) {
  n <- length(lw)
  lower <- upper <- rep(NA_real_, n)
  big_b <- b >= 1e9 * pmax(a, 1)
  big_a <- !big_b & a >= 1e9 * pmax(b, 1)
  i <- which(big_b)
  if (length(i)) {
    # -log(1 - u) = phi(W)
    tl <- .log_gamma_tails(
      log(b[i] + (a[i] - 1) / 2) + .log_phi_log(lw[i]), a[i]
    )
    lower[i] <- tl$lower
    upper[i] <- tl$upper
  }
  i <- which(big_a)
  if (length(i)) {
    tl <- .log_gamma_tails(log(a[i] + (b[i] - 1) / 2) + lw[i], b[i])
    upper[i] <- tl$lower
    lower[i] <- tl$upper
  }
  i <- which(!big_b & !big_a & !is.na(lw))
  if (!length(i)) {
    return(list(lower = lower, upper = upper))
  }

  a <- a[i]
  b <- b[i]
  lbeta_ab <- lbeta_ab[i]
  w <- exp(lw[i])
  # log u and log(1 - u); 1 - u = W to double precision for a small W
  lu <- -w
  lv <- ifelse(w < 1e-300, lw[i], log(-expm1(-w)))
  lv[w > log(2)] <- log1p(-exp(-w[w > log(2)]))
  below <- w > log1p(b / a)
  bound <- .beta_exponent(w, lu, lv, a, b)
  normal <- pmin(a, b) > 1e18
  far <- !normal &
    (bound < -300 | (below & w > 700) | (!below & lv < log(1e-300)))
  low <- up <- rep(NA_real_, length(i))
  j <- which(far & below)
  low[j] <- .log_beta_far_tail(a[j], b[j], lu[j], lv[j], lbeta_ab[j])
  up[j] <- .log1mexp(low[j])
  j <- which(far & !below)
  up[j] <- .log_beta_far_tail(b[j], a[j], lv[j], lu[j], lbeta_ab[j])
  low[j] <- .log1mexp(up[j])

  j <- which(normal)
  z <- ifelse(below[j], -1, 1) * sqrt(2 * pmax(-bound[j], 0))
  low[j] <- stats::pnorm(z, log.p = TRUE)
  up[j] <- stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)

  j <- which(!far & !normal & w >= log(2))
  u <- exp(lu[j])
  low[j] <- stats::pbeta(u, a[j], b[j], log.p = TRUE)
  up[j] <- stats::pbeta(u, a[j], b[j], lower.tail = FALSE, log.p = TRUE)
  j <- which(!far & !normal & w < log(2))
  v <- exp(lv[j])
  low[j] <- stats::pbeta(v, b[j], a[j], lower.tail = FALSE, log.p = TRUE)
  up[j] <- stats::pbeta(v, b[j], a[j], log.p = TRUE)

  lower[i] <- low
  upper[i] <- up
  list(lower = lower, upper = upper)
}


#' Logarithm of -log of a Beta Quantile
#'
#' Solves log P(U <= exp(-W)) = log p, or log P(U > exp(-W)) = log(1 - p)
#' when p > 1/2, for log W on the tails of \code{.log_beta_tails()}, by
#' regula falsi (Illinois variant) alternated with bisection, so that the
#' bracket at least halves every two steps.
#'
#' @param lp_lower,lp_upper Logarithms of p and 1 - p.
#' @param a,b Shapes of the beta distribution of U.
#' @param lbeta_ab \code{lbeta(a, b)}.
#' @return log W; -Inf where W is below exp(-800), Inf where above exp(800).
#' @noRd
.log_w_beta_quantile <- function(lp_lower, lp_upper, a, b, lbeta_ab) {
  n <- length(lp_lower)
  use_lower <- lp_lower <= lp_upper
  target <- ifelse(use_lower, lp_lower, lp_upper)
  # f increases with log W in both cases
  f <- function(t, i) {
    tl <- .log_beta_tails(t, a[i], b[i], lbeta_ab[i])
    ifelse(use_lower[i], target[i] - tl$lower, tl$upper - target[i])
  }
  lo <- rep(-800, n)
  hi <- rep(800, n)
  flo <- f(lo, seq_len(n))
  fhi <- f(hi, seq_len(n))
  out <- rep(NA_real_, n)
  out[flo >= 0] <- -Inf
  out[fhi <= 0] <- Inf
  act <- which(is.na(out) & !is.na(flo) & !is.na(fhi))
  side <- integer(n)
  for (k in 1:300) {
    if (!length(act)) break
    l <- lo[act]
    h <- hi[act]
    fl <- flo[act]
    fh <- fhi[act]
    # False position on odd steps where both ends are finite, else bisection
    c <- if (k %% 2L == 1L) {
      ifelse(is.finite(fl) & is.finite(fh), h - fh * (h - l) / (fh - fl),
        (l + h) / 2
      )
    } else {
      (l + h) / 2
    }
    c <- ifelse(c > l & c < h, c, (l + h) / 2)
    fc <- f(c, act)
    done <- is.na(fc) | fc == 0 |
      (h - l) <= 4 * .Machine$double.eps * pmax(1, abs(c))
    out[act[done]] <- ifelse(is.na(fc[done]), NA_real_, c[done])
    up <- !done & fc > 0
    dn <- !done & fc < 0
    # Illinois step: halve the value kept at the same end twice in a row
    hi[act[up]] <- c[up]
    fhi[act[up]] <- fc[up]
    flo[act[up]] <- ifelse(side[act[up]] == 1L, flo[act[up]] / 2, flo[act[up]])
    side[act[up]] <- 1L
    lo[act[dn]] <- c[dn]
    flo[act[dn]] <- fc[dn]
    fhi[act[dn]] <- ifelse(side[act[dn]] == -1L, fhi[act[dn]] / 2, fhi[act[dn]])
    side[act[dn]] <- -1L
    act <- act[!done]
  }
  # Rows still open after 300 steps take the middle of the bracket
  out[act] <- (lo[act] + hi[act]) / 2
  out
}


#' Density, Distribution and Quantile Functions from Log-Parameters
#'
#' With T = -log y, x = alpha T, phi(x) = -log(1 - exp(-x)), A = phi(x),
#' B = beta A, V = phi(B) and W = lambda V, exp(-W) follows a beta
#' distribution with shapes gamma and delta + 1. Every step is taken on the
#' log scale, so alpha, beta and lambda may be far outside the range of a
#' double; gamma and delta must be inside it.
#'
#' @param kind \code{"d"}, \code{"p"} or \code{"q"}.
#' @param x Evaluation points (quantiles or probabilities), one per row.
#' @param log_params n x 5 matrix of the logarithms of alpha, beta, gamma,
#'   delta and lambda.
#' @param log,lower.tail,log.p As in \code{gkwdist::dgkw()},
#'   \code{pgkw()} and \code{qgkw()}.
#' @return Numeric vector.
#' @noRd
.gkw_dist_log <- function(kind, x, log_params, log = FALSE,
                          lower.tail = TRUE, log.p = FALSE) {
  la <- log_params[, 1L]
  lb <- log_params[, 2L]
  ll <- log_params[, 5L]
  gamma <- exp(log_params[, 3L])
  delta <- exp(log_params[, 4L])
  lbeta_gd <- lbeta(gamma, delta + 1)

  if (kind == "q") {
    # Log probabilities of both tails, kept exact for p near 0 or 1
    bad <- !is.na(x) & (if (log.p) x > 0 else x < 0 | x > 1)
    x_ok <- replace(x, bad, NA)
    lp <- if (log.p) x_ok else log(x_ok)
    lq <- if (log.p) .log1mexp(x_ok) else log1p(-x_ok)
    if (!lower.tail) {
      tmp <- lp
      lp <- lq
      lq <- tmp
    }
    # exp(-W) is the beta quantile with shapes gamma and delta + 1
    lw <- rep(NA_real_, length(x))
    solve <- !is.na(x) & !bad & is.finite(lp) & is.finite(lq)
    if (any(solve)) {
      lw[solve] <- .log_w_beta_quantile(
        lp[solve], lq[solve], gamma[solve], delta[solve] + 1,
        lbeta_gd[solve]
      )
    }
    # V = W / lambda, B = phi(V), A = B / beta, x = phi(A), T = x / alpha
    lx <- .log_phi_scaled(lw - ll, -lb)
    y <- exp(-exp(lx - la))
    y[!is.na(x) & !bad & lp == -Inf] <- 0
    y[!is.na(x) & !bad & lq == -Inf] <- 1
    y[bad] <- NaN
    return(y)
  }

  # Outside (0, 1) the density is 0 and the distribution function 0 or 1
  inside <- !is.na(x) & x > 0 & x < 1
  t <- -log(ifelse(inside, x, 0.5))
  lx <- la + log(t)
  lA <- .log_phi_log(lx)
  lB <- lb + lA
  lW <- ll + .log_phi_scaled(lx, lb)
  w <- exp(lW)

  if (kind == "p") {
    # F = P(U <= u) with U beta with shapes gamma and delta + 1, u = exp(-W)
    tails <- .log_beta_tails(lW, gamma, delta + 1, lbeta_gd)
    log_lower <- tails$lower
    log_upper <- tails$upper
    out <- if (lower.tail) log_lower else log_upper
    out[!is.na(x) & x <= 0] <- if (lower.tail) -Inf else 0
    out[!is.na(x) & x >= 1] <- if (lower.tail) 0 else -Inf
    out[is.na(x)] <- NA_real_
    return(if (log.p) out else exp(out))
  }

  # log f = log(alpha beta lambda) - x + T + A - B + V - gamma W - delta Z
  #         - log B(gamma, delta + 1), with log(beta) - x + V regrouped as
  #         log(B / (1 - e^-B)) - log(A e^x) to avoid cancellation
  A <- exp(lA)
  B <- exp(lB)
  xx <- exp(lx)
  g <- ifelse(lB < -20, B / 2, ifelse(B > 700, lB, lB - log(-expm1(-B))))
  q <- exp(-xx)
  h <- ifelse(xx > 1, log(-log1p(-q) / q), lA + xx)
  h[xx > 700] <- 0
  z_term <- ifelse(delta == 0, 0, delta * exp(.log_phi_log(lW)))
  out <- la + ll + t + A - B - gamma * w - z_term - lbeta_gd + g - h
  out[!inside] <- -Inf
  out[is.na(x)] <- NA_real_
  if (log) out else exp(out)
}


#' Reject Arguments Passed Through Dots
#'
#' @param ... The dots of the calling method.
#' @return \code{NULL}, invisibly; an error if any argument was passed.
#' @noRd
.check_unused_dots <- function(...) {
  if (...length() > 0L) {
    arg_names <- names(match.call(expand.dots = FALSE)$...)
    stop("unused argument",
      if (...length() > 1L) "s",
      if (!is.null(arg_names) && any(nzchar(arg_names))) {
        paste0(": ", paste(arg_names[nzchar(arg_names)], collapse = ", "))
      },
      call. = FALSE
    )
  }
  invisible(NULL)
}


#' Note on the Rows with Zero Weight for the Printed Number of Observations
#'
#' @param k Number of observations with zero weight.
#' @return \code{" (k with zero weight)"} when \code{k > 0}, otherwise
#'   \code{""}.
#' @noRd
.gkw_zero_weight_note <- function(k) {
  if (isTRUE(k > 0)) sprintf(" (%d with zero weight)", as.integer(k)) else ""
}


#' Mean of the Positive Case Weights
#'
#' @param w Case weights, or \code{NULL}.
#' @return The mean of the positive weights, computed without overflow; 1 for
#'   \code{NULL}.
#' @noRd
.gkw_weight_scale <- function(w) {
  if (is.null(w)) {
    return(1)
  }
  w <- w[w > 0]
  top <- max(w)
  top * mean(w / top)
}
