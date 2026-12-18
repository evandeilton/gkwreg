#' Get Parameter Information for a GKw Family Distribution
#'
#' @param family The GKw family distribution name.
#' @return A list with parameter information.
#' @noRd
.get_family_param_info <- function(family) {
  # Define parameter information and TMB parameter positions for each family
  family_params <- list(
    gkw = list(
      names = c("alpha", "beta", "gamma", "delta", "lambda"),
      n = 5,
      fixed = list(),
      positions = list(alpha = 1, beta = 2, gamma = 3, delta = 4, lambda = 5)
    ),
    bkw = list(
      names = c("alpha", "beta", "gamma", "delta"),
      n = 4,
      fixed = list(lambda = 1),
      positions = list(alpha = 1, beta = 2, gamma = 3, delta = 4)
    ),
    kkw = list(
      names = c("alpha", "beta", "delta", "lambda"),
      n = 4,
      fixed = list(gamma = 1),
      positions = list(alpha = 1, beta = 2, delta = 3, lambda = 4)
    ),
    ekw = list(
      names = c("alpha", "beta", "lambda"),
      n = 3,
      fixed = list(gamma = 1, delta = 0),
      positions = list(alpha = 1, beta = 2, lambda = 3)
    ),
    mc = list(
      names = c("gamma", "delta", "lambda"),
      n = 3,
      fixed = list(alpha = 1, beta = 1),
      positions = list(gamma = 1, delta = 2, lambda = 3)
    ),
    kw = list(
      names = c("alpha", "beta"),
      n = 2,
      fixed = list(gamma = 1, delta = 0, lambda = 1),
      positions = list(alpha = 1, beta = 2)
    ),
    beta = list(
      names = c("gamma", "delta"),
      n = 2,
      fixed = list(alpha = 1, beta = 1, lambda = 1),
      positions = list(gamma = 1, delta = 2)
    )
  )

  # Return parameter information for the specified family
  return(family_params[[family]])
}


#' Process Link Functions for GKw Regression
#'
#' @param link A character string or list of character strings specifying link functions.
#' @param param_names Names of the parameters for the specified family.
#' @param fixed_params List of fixed parameters.
#' @return A list of link functions.
#' @noRd
.process_link <- function(link, param_names, fixed_params) {
  # Default link functions for each parameter
  default_links <- list(
    alpha = "log",
    beta = "log",
    gamma = "log",
    delta = "logit",
    lambda = "log"
  )

  # Supported link functions
  supported_links <- c(
    "log", "logit", "identity", "inverse", "sqrt", "probit", "cloglog",
    "cauchy", "inverse-square"
  )

  # If link is NULL, use default links
  if (is.null(link)) {
    # Get default links for non-fixed parameters
    non_fixed_params <- setdiff(param_names, names(fixed_params))
    link_list <- default_links[non_fixed_params]
    return(link_list)
  }

  # If link is a single character string, apply to all parameters
  if (is.character(link) && length(link) == 1) {
    if (!link %in% supported_links) {
      stop(paste("Unsupported link function:", link))
    }

    # Apply the same link function to all non-fixed parameters
    non_fixed_params <- setdiff(param_names, names(fixed_params))
    link_list <- replicate(length(non_fixed_params), link, simplify = FALSE)
    names(link_list) <- non_fixed_params
    return(link_list)
  }

  # If link is a list, validate and return
  if (is.list(link) || is.character(link) && length(link) > 1) {
    if (is.character(link)) {
      link <- as.list(link)
      names(link) <- setdiff(param_names, names(fixed_params))
    }

    # Check if names of list match parameter names
    link_names <- names(link)
    if (is.null(link_names) || !all(link_names %in% param_names)) {
      stop("Names of link list must match parameter names for the chosen family")
    }

    # Check if all links are supported
    unsupported <- !unlist(link) %in% supported_links
    if (any(unsupported)) {
      stop(paste(
        "Unsupported link function(s):",
        paste(unlist(link)[unsupported], collapse = ", ")
      ))
    }

    # Parameters the list does not name keep their default link; fixed
    # parameters have no link
    non_fixed_params <- setdiff(param_names, names(fixed_params))
    link_list <- default_links[non_fixed_params]
    given <- intersect(link_names, non_fixed_params)
    link_list[given] <- link[given]

    return(link_list)
  }

  stop("link must be either a character string or a list of character strings")
}


#' Process Link Scales for GKw Regression
#'
#' @param link_scale A numeric value or list specifying scales for link functions.
#' @param link_list List of link functions for each parameter.
#' @param param_names Names of the parameters for the specified family.
#' @param fixed_params List of fixed parameters.
#' @return A list of link scales.
#' @noRd
.process_link_scale <- function(link_scale, link_list, param_names, fixed_params) {
  # Default scale values based on link type
  probability_link_types <- c("logit", "probit", "cloglog", "cauchy")

  # Initialize default scales list
  default_scales <- list()

  # Set default scales based on parameter and link type
  for (param in names(link_list)) {
    if (link_list[[param]] %in% probability_link_types) {
      default_scales[[param]] <- 10.0 # Default for probability-type links
    } else {
      default_scales[[param]] <- 1.0 # Default for other links
    }
  }

  # If link_scale is NULL, use default scales
  if (is.null(link_scale)) {
    # Get default scales for non-fixed parameters with links
    non_fixed_params <- intersect(names(link_list), setdiff(param_names, names(fixed_params)))
    return(default_scales[non_fixed_params])
  }

  # If link_scale is a single numeric value, apply to all parameters
  if (is.numeric(link_scale) && length(link_scale) == 1) {
    # Validate scale value
    if (link_scale <= 0) {
      stop("link_scale must be positive")
    }

    # Apply the same scale to all non-fixed parameters with links
    non_fixed_params <- intersect(names(link_list), setdiff(param_names, names(fixed_params)))
    scale_list <- replicate(length(non_fixed_params), link_scale, simplify = FALSE)
    names(scale_list) <- non_fixed_params
    return(scale_list)
  }

  # If link_scale is a list, validate and return
  if (is.list(link_scale) || is.numeric(link_scale) && length(link_scale) > 1) {
    if (is.numeric(link_scale)) {
      link_scale <- as.list(link_scale)
      names(link_scale) <- intersect(names(link_list), setdiff(param_names, names(fixed_params)))
    }

    # Check if names of list match parameter names
    scale_names <- names(link_scale)
    if (is.null(scale_names) || !all(scale_names %in% param_names)) {
      stop("Names of link_scale list must match parameter names for the chosen family")
    }

    # Check if all scales are positive
    non_positive <- !unlist(lapply(link_scale, function(x) is.numeric(x) && x > 0))
    if (any(non_positive)) {
      stop("All link_scale values must be positive numbers")
    }

    # Remove scales for fixed parameters
    fixed_param_names <- names(fixed_params)
    link_scale <- link_scale[setdiff(scale_names, fixed_param_names)]

    # Parameters the list does not name keep their default scale
    scale_list <- default_scales
    given <- intersect(names(link_scale), names(link_list))
    scale_list[given] <- link_scale[given]

    return(scale_list)
  }

  stop("link_scale must be either a numeric value or a list of numeric values")
}


#' Convert Link Function Names to TMB Integers
#'
#' @param link_list List of link function names
#' @return List of link function integers for TMB
#' @noRd
.convert_links_to_int <- function(link_list) {
  link_map <- c(
    "log" = 1,
    "logit" = 2,
    "probit" = 3,
    "cauchy" = 4,
    "cloglog" = 5,
    "identity" = 6,
    "sqrt" = 7,
    "inverse" = 8,
    "inverse-square" = 9
  )

  result <- lapply(link_list, function(link) {
    if (link %in% names(link_map)) {
      return(link_map[link])
    } else {
      warning("Unsupported link function: ", link, ". Using log link instead.")
      return(1) # Default to log
    }
  })

  return(result)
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
#' Maps linear predictors to the parameter scale with the same expressions as
#' the likelihood template of the family, including the lower bound of 1e-10.
#'
#' @param eta Numeric vector of linear predictors.
#' @param link Name of the link function.
#' @param scale Link scale; multiplies the probability-type inverse links.
#' @param family Family name; selects the template variant of the link.
#' @return Numeric vector of parameter values.
#' @noRd
.inv_link <- function(eta, link, scale = 1, family = "kw") {
  # The beta template bounds the argument of exp() to [-30, 30] and takes the
  # inverse links of eta bounded below by 1e-6
  bounded <- family == "beta"
  ex <- if (bounded) function(z) exp(pmin(pmax(z, -30), 30)) else exp

  # Shift of eta in the inverse and inverse-square links of the other templates
  shift <- if (family == "gkw") 1e-10 else 1e-6

  value <- switch(link,
    "log" = ex(eta),
    "logit" = scale / (1 + ex(-eta)),
    "probit" = scale * stats::pnorm(eta),
    "cauchy" = scale * (0.5 + atan(eta) / pi),
    "cloglog" = scale * (1 - ex(-ex(eta))),
    "identity" = eta,
    "sqrt" = if (bounded) eta^2 else ifelse(eta > 0, eta^2, 0),
    "inverse" = if (bounded) 1 / pmax(eta, 1e-6) else 1 / (eta + shift),
    "inverse-square" = if (bounded) {
      1 / sqrt(pmax(eta, 1e-6))
    } else {
      # NaN for eta below -shift, as in the template
      suppressWarnings(1 / sqrt(eta + shift))
    },
    stop("Unsupported link function: ", link, call. = FALSE)
  )

  # Every parameter is bounded below by 1e-10
  pmax(value, 1e-10)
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
    params[, p] <- .inv_link(eta[, p], link[[p]], link_scale[[p]], family)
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
    mf <- stats::model.frame(full_terms, newdata,
      na.action = na.action, xlev = xlev[!duplicated(names(xlev))]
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
  cdf <- function(y, lower.tail = TRUE) {
    gkwdist::pgkw(y, p[1L], p[2L], p[3L], p[4L], p[5L], lower.tail = lower.tail)
  }
  quant <- function(log_prob, lower.tail) {
    suppressWarnings(gkwdist::qgkw(log_prob, p[1L], p[2L], p[3L], p[4L], p[5L],
      lower.tail = lower.tail, log.p = TRUE
    ))
  }

  # Split points at quantiles of both tails, with probabilities on a log
  # scale, so that every piece holds a comparable share of the mass
  tail_probs <- log(10) * -c(300, 150, 75, 40, 20, 12, 8, 4, 2, 1)
  cuts <- c(
    quant(tail_probs, TRUE), quant(log(c(0.3, 0.5, 0.7)), TRUE),
    quant(tail_probs, FALSE)
  )
  cuts <- sort(unique(cuts[is.finite(cuts)]))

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
      surv <- matrix(
        gkwdist::pgkw(y, params[i, 1L], params[i, 2L], params[i, 3L],
          params[i, 4L], params[i, 5L],
          lower.tail = FALSE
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


#' Mean and Variance of the Response
#'
#' @param params n x 5 matrix of alpha, beta, gamma, delta and lambda.
#' @param family Family name.
#' @param warn Moments whose failure is reported with a warning.
#' @return A list with the vectors \code{mean} and \code{variance}; \code{NA}
#'   for rows with a non-finite parameter and for moments that cannot be
#'   computed.
#' @noRd
.gkw_moments <- function(params, family, warn = c("mean", "variance")) {
  n <- nrow(params)
  mu <- variance <- rep(NA_real_, n)
  ok <- rowSums(!is.finite(params)) == 0
  if (!any(ok)) {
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

  for (what in warn) {
    failed <- sum(is.na(if (what == "mean") mu[ok] else variance[ok]))
    if (failed > 0L) {
      warning("The ", what, " of the response could not be computed for ",
        failed, " observation(s); NA returned",
        call. = FALSE
      )
    }
  }

  list(mean = mu, variance = variance)
}


#' Distribution Functions at Per-Observation Parameters
#'
#' @param fun One of \code{gkwdist::dgkw}, \code{pgkw} or \code{qgkw}.
#' @param x Evaluation points, one per row of \code{params}.
#' @param params Matrix of alpha, beta, gamma, delta and lambda.
#' @param ... Further arguments of \code{fun}.
#' @return Numeric vector; \code{NA} where \code{x} or a parameter is not
#'   finite.
#' @noRd
.gkw_dist <- function(fun, x, params, ...) {
  out <- rep(NA_real_, nrow(params))
  ok <- rowSums(!is.finite(params)) == 0 & !is.na(x)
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
