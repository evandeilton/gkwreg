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
