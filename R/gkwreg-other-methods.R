#' @title Update and refit a generalized Kumaraswamy regression model
#'
#' @description
#' Changes the formula, the data or other arguments of the call of a fitted
#' \code{"gkwreg"} model and, by default, fits the new model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param formula. Changes to the formula, with \code{.} standing for the
#'   corresponding part of the current formula. Parts are separated by
#'   \code{|}, as in \code{\link{gkwreg}}; parts omitted at the end are kept.
#' @param ... Arguments of \code{\link{gkwreg}} to add or to change, such as
#'   \code{family} or \code{link}.
#' @param data. Optional data frame that replaces the data of the fit.
#' @param evaluate Logical. If \code{TRUE} (default), the new model is fitted;
#'   if \code{FALSE}, the new call is returned.
#'
#' @details
#' Each formula part is updated on its own, as by
#' \code{\link[stats]{update.formula}}: \code{. ~ . + x} adds \code{x} to the
#' first part, \code{. ~ . | . + x} to the second, and \code{. ~ . - x | .}
#' removes \code{x} from the first. The formula parts belong to the modeled
#' parameters of the family in their order, so a change of \code{family} can
#' change the parameter a part refers to.
#'
#' @return A fitted object of class \code{"gkwreg"}, or the call if
#'   \code{evaluate = FALSE}.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link[stats]{update}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
#'
#' # Add a term to the first part (alpha) and to the second part (beta)
#' fit2 <- update(fit, . ~ . + batch)
#' fit3 <- update(fit2, . ~ . | . + temp)
#' formula(fit3)
#'
#' # Another family, and the call without fitting
#' update(fit2, family = "ekw", evaluate = FALSE)
#'
#' @importFrom stats getCall update.formula as.formula
#' @importFrom Formula as.Formula
#' @method update gkwreg
#' @export
update.gkwreg <- function(object, formula., ..., data. = NULL, evaluate = TRUE) {
  # Check that object is gkwreg
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be of class 'gkwreg'", call. = FALSE)
  }

  # Get the original call
  call <- getCall(object)

  if (is.null(call)) {
    stop("model object does not contain a valid call component", call. = FALSE)
  }

  # Update formula if provided
  if (!missing(formula.)) {
    # Get the old formula
    old_formula <- formula(object)

    # Check if update formula contains | (multi-part)
    update_str <- paste(deparse(formula.), collapse = " ")
    is_multipart_update <- grepl("\\|", update_str)

    # Check if old formula is multi-part
    old_str <- paste(deparse(old_formula), collapse = " ")
    is_multipart_old <- grepl("\\|", old_str) || inherits(old_formula, "Formula")

    if (is_multipart_update || is_multipart_old) {
      # Handle multi-part formula update
      new_formula <- .update_multipart_formula(old_formula, formula.)
    } else {
      # Simple formula - use standard update
      new_formula <- update.formula(old_formula, formula.)
    }

    call$formula <- new_formula
  }

  # Update data if provided
  if (!is.null(data.)) {
    call$data <- substitute(data.)
  }

  # Additional arguments enter the call unevaluated, so that expressions
  # such as subset = x1 > 0 are evaluated in the data when the model is refit
  extras <- match.call(expand.dots = FALSE)$...
  if (length(extras) > 0L) {
    existing <- !is.na(match(names(extras), names(call)))

    # Update existing arguments
    for (a in names(extras)[existing]) {
      call[[a]] <- extras[[a]]
    }

    # Add new arguments
    if (any(!existing)) {
      call <- c(as.list(call), extras[!existing])
      call <- as.call(call)
    }
  }

  # Return call or evaluate
  if (evaluate) {
    eval(call, parent.frame())
  } else {
    call
  }
}


#' Update a Multi-Part Formula
#'
#' @param old Formula of the fit.
#' @param new Update specification, with up to five right-hand side parts.
#' @return The updated formula: a \code{Formula} object when it has more than
#'   one part, otherwise a formula.
#' @noRd
.update_multipart_formula <- function(old, new) {
  # Maximum number of RHS parts (alpha, beta, gamma, delta, lambda)
  MAX_PARTS <- 5L

  # Parse old formula into parts
  old_parts <- .parse_formula_parts(old, max_parts = MAX_PARTS)

  # Parse new formula into parts
  new_parts <- .parse_formula_parts(new, max_parts = MAX_PARTS)

  # Update LHS
  if (new_parts$lhs == "." || new_parts$lhs == "") {
    updated_lhs <- old_parts$lhs
  } else {
    updated_lhs <- new_parts$lhs
  }

  # Update each RHS part
  updated_rhs <- character(MAX_PARTS)

  for (i in seq_len(MAX_PARTS)) {
    old_rhs_i <- old_parts$rhs[i]
    new_rhs_i <- new_parts$rhs[i]

    if (new_rhs_i == "." || new_rhs_i == "") {
      # Keep old
      updated_rhs[i] <- old_rhs_i
    } else {
      # Apply update
      if (old_rhs_i == "" || old_rhs_i == "1") {
        # No old formula, just use new (but still apply update rules)
        old_f <- as.formula(paste("~", "1"))
      } else {
        old_f <- as.formula(paste("~", old_rhs_i))
      }

      new_f <- as.formula(paste("~", new_rhs_i))
      updated_f <- update.formula(old_f, new_f)
      updated_rhs[i] <- deparse(updated_f[[2]])
    }
  }

  # Remove trailing empty/intercept-only parts to simplify
  # But keep at least first part
  last_meaningful <- 1L
  for (i in seq_len(MAX_PARTS)) {
    if (updated_rhs[i] != "" && updated_rhs[i] != "1") {
      last_meaningful <- i
    }
  }

  # Construct formula string
  if (last_meaningful == 1L && updated_rhs[1] != "" &&
    !any(updated_rhs[2:MAX_PARTS] != "" & updated_rhs[2:MAX_PARTS] != "1")) {
    # Simple single-part formula
    formula_str <- paste(updated_lhs, "~", updated_rhs[1])
    result <- as.formula(formula_str)
  } else {
    # Multi-part formula
    rhs_parts <- updated_rhs[1:max(last_meaningful, 2)] # At least 2 parts for Formula
    formula_str <- paste(updated_lhs, "~", paste(rhs_parts, collapse = " | "))
    result <- Formula::as.Formula(formula_str)
  }

  return(result)
}


#' Split a Formula into Its Parts
#'
#' @param f Formula.
#' @param max_parts Number of right-hand side parts to return.
#' @return A list with \code{lhs} (character) and \code{rhs} (character vector
#'   of length \code{max_parts}, empty for parts not given).
#' @noRd
.parse_formula_parts <- function(f, max_parts = 5L) {
  # Convert to character
  f_str <- paste(deparse(f), collapse = " ")

  # Remove extra whitespace
  f_str <- gsub("\\s+", " ", f_str)
  f_str <- trimws(f_str)

  # Split by ~
  parts <- strsplit(f_str, "~", fixed = TRUE)[[1]]

  if (length(parts) == 1) {
    # No LHS (one-sided formula)
    lhs <- ""
    rhs_full <- trimws(parts[1])
  } else if (length(parts) == 2) {
    lhs <- trimws(parts[1])
    rhs_full <- trimws(parts[2])
  } else {
    stop("invalid formula structure", call. = FALSE)
  }

  # Split RHS by |
  rhs_parts <- strsplit(rhs_full, "\\|")[[1]]
  rhs_parts <- trimws(rhs_parts)

  # Pad with empty strings if needed
  if (length(rhs_parts) < max_parts) {
    rhs_parts <- c(rhs_parts, rep("", max_parts - length(rhs_parts)))
  }

  # Trim to max_parts
  rhs_parts <- rhs_parts[1:max_parts]

  # Replace empty with "1" (intercept only) where appropriate
  # but keep track of truly empty (not specified)
  for (i in seq_along(rhs_parts)) {
    if (rhs_parts[i] == "") {
      rhs_parts[i] <- "" # Keep empty to distinguish from explicit "1"
    }
  }

  return(list(lhs = lhs, rhs = rhs_parts))
}


#' @title Formula of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the formula of a fitted \code{"gkwreg"} model.
#'
#' @param x An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return The formula of the fit. A formula with more than one right-hand side
#'   part is returned with class \code{"Formula"}.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{update.gkwreg}},
#'   \code{\link{terms.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch + temp | temp, data = GasolineYield, family = "kw")
#' formula(fit)
#'
#' @importFrom stats formula
#' @importFrom Formula as.Formula
#' @method formula gkwreg
#' @export
formula.gkwreg <- function(x, ...) {
  if (!inherits(x, "gkwreg")) {
    stop("'x' must be of class 'gkwreg'", call. = FALSE)
  }

  # Return stored formula
  if (!is.null(x$formula)) {
    f <- x$formula

    # Ensure proper class for multi-part formulas
    if (!inherits(f, "Formula")) {
      formula_str <- paste(deparse(f), collapse = " ")
      if (grepl("\\|", formula_str)) {
        f <- Formula::as.Formula(f)
      }
    }

    return(f)
  }

  # Try to extract from call
  call <- getCall(x)
  if (!is.null(call) && !is.null(call$formula)) {
    f <- eval(call$formula)

    if (!inherits(f, "Formula")) {
      formula_str <- paste(deparse(f), collapse = " ")
      if (grepl("\\|", formula_str)) {
        f <- Formula::as.Formula(f)
      }
    }

    return(f)
  }

  stop("formula not found in model object", call. = FALSE)
}


#' @title Terms of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the terms of the model frame of a fitted \code{"gkwreg"} model,
#' which cover the response and the variables of all formula parts.
#'
#' @param x An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return A terms object. The terms of the formula part of one parameter are
#'   stored in the fit as \code{x$terms[[parameter]]}.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{formula.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
#' terms(fit)
#'
#' @importFrom stats terms
#' @method terms gkwreg
#' @export
terms.gkwreg <- function(x, ...) {
  if (!inherits(x, "gkwreg")) {
    stop("'x' must be of class 'gkwreg'", call. = FALSE)
  }

  x$terms$full
}


#' @title Model frame of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the model frame of a fitted \code{"gkwreg"} model.
#'
#' @param formula An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return A data frame with the response and the variables of all formula
#'   parts, for the observations used in the fit. An error if the model was
#'   fitted with \code{model = FALSE}.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{model.matrix.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
#' head(model.frame(fit))
#'
#' @importFrom stats model.frame
#' @method model.frame gkwreg
#' @export
model.frame.gkwreg <- function(formula, ...) {
  if (!inherits(formula, "gkwreg")) {
    stop("'formula' must be of class 'gkwreg'", call. = FALSE)
  }

  if (!is.null(formula$model)) {
    return(formula$model)
  }

  stop("model frame not available; refit model with 'model = TRUE'", call. = FALSE)
}


#' @title Design matrix of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the design matrix of one modeled parameter of a fitted
#' \code{"gkwreg"} model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}, fitted with \code{model = TRUE} (the default) or
#'   \code{x = TRUE}.
#' @param part The modeled parameter: a name (e.g. \code{"beta"}) or an index
#'   into \code{object$param_names}. Default \code{1}, the first modeled
#'   parameter of the family.
#' @param ... Not used.
#'
#' @return The design matrix of the parameter, with one row per observation
#'   used in the fit.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{model.frame.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
#' head(model.matrix(fit))
#' head(model.matrix(fit, part = "beta"))
#'
#' @importFrom stats model.matrix model.frame
#' @method model.matrix gkwreg
#' @export
model.matrix.gkwreg <- function(object, part = 1L, ...) {
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be of class 'gkwreg'", call. = FALSE)
  }

  # Resolve a parameter name or index to a modeled parameter
  parts <- object$param_names
  idx <- if (is.character(part)) match(part, parts) else part
  if (length(idx) != 1L || !is.numeric(idx) || is.na(idx) ||
    !idx %in% seq_along(parts)) {
    stop("'part' must be one of ", paste0("\"", parts, "\"", collapse = ", "),
      " or an index from 1 to ", length(parts),
      call. = FALSE
    )
  }
  param <- parts[idx]

  # Stored matrix (x = TRUE) or rebuilt from the model frame
  if (!is.null(object$x)) {
    return(object$x[[param]])
  }

  model.matrix(object$terms[[param]], model.frame(object),
    contrasts.arg = object$contrasts[[param]]
  )
}


#' @title Call of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the call that fitted a \code{"gkwreg"} model.
#'
#' @param x An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return The matched call.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{update.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' getCall(fit)
#'
#' @importFrom stats getCall
#' @method getCall gkwreg
#' @export
getCall.gkwreg <- function(x, ...) {
  if (!inherits(x, "gkwreg")) {
    stop("'x' must be of class 'gkwreg'", call. = FALSE)
  }

  if (!is.null(x$call)) {
    return(x$call)
  }

  stop("call not found in model object", call. = FALSE)
}


#' @title Family of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the name of the distribution family of a fitted \code{"gkwreg"}
#' model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return A character string: \code{"gkw"}, \code{"bkw"}, \code{"kkw"},
#'   \code{"ekw"}, \code{"mc"}, \code{"kw"} or \code{"beta"}.
#'
#' @seealso \code{\link{gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' family(fit)
#'
#' @importFrom stats family
#' @method family gkwreg
#' @export
family.gkwreg <- function(object, ...) {
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be of class 'gkwreg'", call. = FALSE)
  }

  if (!is.null(object$family)) {
    return(object$family)
  }

  stop("family not found in model object", call. = FALSE)
}


#' @title Case weights of a generalized Kumaraswamy regression model
#'
#' @description
#' Returns the case weights of a fitted \code{"gkwreg"} model.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param ... Not used.
#'
#' @return The \code{weights} of the fit as a double vector, one value per
#'   observation, zeros included; \code{NULL} for a fit without weights.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{nobs.gkwreg}}
#'
#' @examples
#' data(GasolineYield)
#' w <- rep(1:2, length.out = nrow(GasolineYield))
#' fit <- gkwreg(yield ~ batch + temp,
#'   data = GasolineYield, family = "kw",
#'   weights = w
#' )
#' head(weights(fit))
#'
#' @importFrom stats weights
#' @method weights gkwreg
#' @export
weights.gkwreg <- function(object, ...) {
  if (!inherits(object, "gkwreg")) {
    stop("'object' must be of class 'gkwreg'", call. = FALSE)
  }
  object$weights
}
