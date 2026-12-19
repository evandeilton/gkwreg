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
#' @return \code{NULL}, invisibly; an error if the matrix cannot be used.
#' @noRd
.check_design <- function(X, param) {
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
    stop("The design matrix for '", param, "' is rank deficient (rank ",
      qr_x$rank, ", ", ncol(X), " columns). Remove constant or collinear ",
      "terms: ", paste(aliased, collapse = ", "),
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


#' Per-Observation Parameters from Design Matrices
#'
#' @param X Named list with one design matrix per modeled parameter.
#' @param coefficients Coefficient vector named \code{parameter:term}.
#' @param family Family name.
#' @param link,link_scale Named lists with the link and link scale of every
#'   modeled parameter.
#' @return A list with \code{params}, the n x 5 matrix of alpha, beta, gamma,
#'   delta and lambda, and \code{eta}, the matrix of linear predictors with one
#'   column per modeled parameter.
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

  # Coefficients belong to the parameter named before the first colon
  owner <- sub(":.*$", "", names(coefficients))
  for (p in info$names) {
    eta[, p] <- drop(X[[p]] %*% coefficients[owner == p])
    params[, p] <- .inv_link(eta[, p], link[[p]], link_scale[[p]])
  }

  list(params = params, eta = eta)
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
    return(list(params = params, eta = NULL, na.action = NULL))
  }

  design <- .gkw_design(object, newdata, na.action)
  out <- .gkw_param_matrix(
    design$X, object$coefficients, object$family, object$link, object$link_scale
  )
  out$na.action <- design$na.action
  out
}


#' Mean and Variance by Adaptive Quadrature, One Parameter Row
#'
#' @param p Numeric vector alpha, beta, gamma, delta, lambda.
#' @return \code{c(E(Y), Var(Y))}, with \code{NA} for a moment that is not
#'   determined to a relative error of 1e-8.
#' @noRd
.gkw_moments_integrate <- function(p) {
  # Accuracy warnings of the distribution function are covered by the error
  # check of the integral
  cdf <- function(y, lower.tail = TRUE) {
    suppressWarnings(
      gkwdist::pgkw(y, p[1L], p[2L], p[3L], p[4L], p[5L], lower.tail = lower.tail)
    )
  }
  # The tail probabilities used below are within the range of a double
  log_cdf <- function(y, lower.tail) log(cdf(y, lower.tail))

  # Split points at quantiles of both tails, with probabilities on a log
  # scale, so that every piece holds a comparable share of the mass. Each
  # quantile is bracketed on a fixed grid, y from 1e-275 to 1 - 1e-16, and
  # refined by 50 bisection steps on the distribution function, vectorized
  # over the quantiles: the cost has a fixed bound.
  y_grid <- stats::plogis(pi * sinh(seq(-6, 3.2, by = 0.05)))
  tail_probs <- log(10) * -c(300, 150, 75, 40, 20, 12, 8, 4, 2, 1)
  quantiles <- function(probs, lower.tail) {
    values <- log_cdf(y_grid, lower.tail)
    # log F increases and log S decreases in y: bracket the crossing
    index <- vapply(probs, function(prob) {
      above <- which(values >= prob)
      if (!length(above)) NA_integer_ else if (lower.tail) above[1L] else above[length(above)]
    }, integer(1))
    inner <- index + if (lower.tail) -1L else 1L
    ok <- !is.na(index) & inner >= 1L & inner <= length(y_grid)
    if (!any(ok)) {
      return(numeric(0))
    }
    reached <- y_grid[index[ok]]
    missed <- y_grid[inner[ok]]
    for (step in seq_len(50L)) {
      middle <- (reached + missed) / 2
      hit <- log_cdf(middle, lower.tail) >= probs[ok]
      hit <- hit & !is.na(hit)
      reached[hit] <- middle[hit]
      missed[!hit] <- middle[!hit]
    }
    reached
  }
  cuts <- c(
    quantiles(c(tail_probs, log(c(0.3, 0.5, 0.7))), TRUE),
    quantiles(tail_probs, FALSE)
  )
  cuts <- sort(unique(cuts[is.finite(cuts) & cuts > 0 & cuts < 1]))

  # Integral of f over (lower, upper), piece by piece; NA unless the summed
  # error estimates are within 1e-8 of a positive value
  piecewise <- function(f, lower, upper) {
    points <- c(lower, cuts[cuts > lower & cuts < upper], upper)
    value <- error <- 0
    for (i in seq_len(length(points) - 1L)) {
      piece <- tryCatch(
        stats::integrate(f, points[i], points[i + 1L],
          rel.tol = 1e-10, abs.tol = 0, subdivisions = 200L,
          stop.on.error = FALSE
        ),
        error = function(e) NULL
      )
      if (is.null(piece)) {
        return(NA_real_)
      }
      value <- value + piece$value
      error <- error + piece$abs.error
    }
    if (is.finite(value) && value > 0 && error <= 1e-8 * value) value else NA_real_
  }

  # E(Y) = int_0^1 S(y) dy, S = 1 - F
  mu <- piecewise(function(y) cdf(y, lower.tail = FALSE), 0, 1)
  if (is.na(mu)) {
    return(c(NA_real_, NA_real_))
  }

  # Var(Y) = int_0^mu 2 (mu - y) F(y) dy + int_mu^1 2 (y - mu) S(y) dy, by
  # parts on each side of mu; both terms are positive, so nothing cancels
  variance <- piecewise(function(y) 2 * (mu - y) * cdf(y), 0, mu) +
    piecewise(function(y) 2 * (y - mu) * cdf(y, lower.tail = FALSE), mu, 1)

  c(mu, variance)
}


#' First Two Moments by Tanh-Sinh Quadrature
#'
#' @param params Matrix of finite parameter rows (alpha, beta, gamma, delta,
#'   lambda).
#' @return Two-column matrix with E(Y) and Var(Y).
#' @noRd
.gkw_moments_quadrature <- function(params) {
  n <- nrow(params)
  out <- matrix(NA_real_, n, 2L)
  sums <- matrix(0, n, 2L)
  previous <- matrix(NA_real_, n, 2L)
  pending <- seq_len(n)

  # Relative agreement required between two successive step sizes
  tol <- 1e-8
  # The trapezoidal rule in t, with y = 1 / (1 + exp(-pi sinh(t))) and
  # dy = pi cosh(t) y (1 - y) dt on [-6, 6], is exact to rounding for
  # integrands with algebraic end-point behavior; y reaches down to 1e-275
  t_max <- 6
  step <- 0.125

  for (level in 1:4) {
    # Halving the step adds the nodes halfway between the existing ones
    t <- if (level == 1L) {
      seq(-t_max, t_max, by = step)
    } else {
      step <- step / 2
      seq(-t_max + step, t_max - step, by = 2 * step)
    }
    x <- pi * sinh(t)
    y <- stats::plogis(x)
    w <- pi * cosh(t) * y * stats::plogis(-x)

    # Blocks of rows bound the size of the node-by-row evaluation
    for (rows in split(pending, ceiling(seq_along(pending) / 2000L))) {
      i <- rep(rows, each = length(y))
      # Accuracy warnings of the distribution function are covered by the
      # agreement check between step sizes
      surv <- matrix(
        suppressWarnings(
          gkwdist::pgkw(y, params[i, 1L], params[i, 2L], params[i, 3L],
            params[i, 4L], params[i, 5L],
            lower.tail = FALSE
          )
        ),
        nrow = length(y)
      )
      # E(Y) = int_0^1 S(y) dy and E(Y^2) = int_0^1 2 y S(y) dy, S = 1 - F
      sums[rows, ] <- sums[rows, , drop = FALSE] +
        cbind(drop(w %*% surv), drop((2 * w * y) %*% surv))
    }
    # Var(Y) = E(Y^2) - E(Y)^2
    est <- step * sums[pending, , drop = FALSE]
    est[, 2L] <- est[, 2L] - est[, 1L]^2

    if (level > 1L) {
      # Two successive steps must agree on a positive mean and on a variance
      # above 1e-6 of the squared mean; below that E(Y^2) - E(Y)^2 has lost
      # its digits
      old <- previous[pending, , drop = FALSE]
      agree <- est[, 1L] > 0 & est[, 2L] > 1e-6 * est[, 1L]^2 &
        abs(est[, 1L] - old[, 1L]) <= tol * est[, 1L] &
        abs(est[, 2L] - old[, 2L]) <= tol * est[, 2L]
      agree <- agree & !is.na(agree)
      out[pending[agree], ] <- est[agree, , drop = FALSE]
      est <- est[!agree, , drop = FALSE]
      pending <- pending[!agree]
      if (length(pending) == 0L) break
    }
    previous[pending, ] <- est
  }

  # Rows the rule does not resolve are integrated adaptively
  for (r in pending) {
    out[r, ] <- .gkw_moments_integrate(params[r, ])
  }

  out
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
#' @return A list with the vectors \code{mean} and \code{variance}; \code{NA}
#'   for rows outside the parameter space and for moments that cannot be
#'   computed.
#' @noRd
.gkw_moments <- function(params, family, warn = c("mean", "variance")) {
  n <- nrow(params)
  mu <- variance <- rep(NA_real_, n)
  ok <- .gkw_valid_rows(params)
  # Rows with estimates outside the parameter space are reported below;
  # rows with missing values are not
  outside <- sum(!ok & rowSums(is.na(params)) == 0)
  if (!any(ok)) {
    .warn_moments(warn, c(mean = outside, variance = outside))
    return(list(mean = mu, variance = variance))
  }
  p <- params[ok, , drop = FALSE]

  # Var(Y) = E(Y^2) - E(Y)^2. At or below 1e-6 of the squared mean the
  # difference has lost its digits and the variance is integrated adaptively
  from_raw <- function(m1, m2) {
    v <- m2 - m1^2
    for (r in which(v <= 1e-6 * m1^2)) {
      v[r] <- .gkw_moments_integrate(p[r, ])[2L]
    }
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
    mean = outside + sum(is.na(mu[ok])),
    variance = outside + sum(is.na(variance[ok]))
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
#' @return \code{NULL}, invisibly. Rows with a missing parameter are not
#'   reported.
#' @noRd
.warn_outside <- function(params, what) {
  outside <- sum(!.gkw_valid_rows(params) & rowSums(is.na(params)) == 0)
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
#' @return Numeric vector; \code{NA} where \code{x} is missing or the row
#'   is outside the parameter space.
#' @noRd
.gkw_dist <- function(fun, x, params, ...) {
  out <- rep(NA_real_, nrow(params))
  ok <- .gkw_valid_rows(params) & !is.na(x)
  if (any(ok)) {
    # The family is the gkw distribution with its fixed parameter values
    out[ok] <- fun(x[ok], params[ok, 1L], params[ok, 2L], params[ok, 3L],
      params[ok, 4L], params[ok, 5L], ...
    )
  }
  out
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
