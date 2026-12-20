#' Control parameters for generalized Kumaraswamy regression
#'
#' @description
#' Sets the optimizer, the starting values and the output options used by
#' \code{\link{gkwreg}}.
#'
#' @param method Character string naming the optimizer: \code{"nlminb"}
#'   (default, \code{\link[stats]{nlminb}}) or \code{"BFGS"}
#'   (\code{\link[stats]{optim}}). Both use the gradient computed by
#'   automatic differentiation.
#'
#' @param start Optional named list of starting values for the regression
#'   coefficients, one numeric vector per modeled parameter
#'   (\code{alpha}, \code{beta}, \code{gamma}, \code{delta}, \code{lambda}),
#'   each with one finite value per column of that parameter's design matrix.
#'   Parameters not named start at zero. A name that is not a modeled
#'   parameter of the family or a vector of the wrong length is an error in
#'   \code{gkwreg}. If \code{NULL} (default), the fit starts at zero and at
#'   further points (see the Details of \code{\link{gkwreg}}). With
#'   \code{start}, the given point is the only starting point.
#'
#' @param hessian Logical. If \code{TRUE} (default), standard errors and the
#'   variance-covariance matrix are computed with \code{\link[TMB]{sdreport}}
#'   from the Hessian obtained by automatic differentiation.
#'   If \code{FALSE}, they are not computed.
#'
#' @param maxit Positive integer. Maximum number of optimizer iterations.
#'   Default 500. Passed to \code{nlminb} as \code{iter.max} (with
#'   \code{eval.max = 4 * maxit}) and to \code{optim} as \code{maxit}. With a
#'   value below 150, the families \code{"kw"}, \code{"beta"}, \code{"ekw"} and
#'   \code{"mc"} are fitted without the search for a better maximum (see the
#'   Details of \code{\link{gkwreg}}).
#'
#' @param reltol Relative convergence tolerance on the objective function: a
#'   single number above \code{.Machine$double.eps} and at most 0.1. Default
#'   \code{1e-10}. Passed to \code{nlminb} as \code{rel.tol} and to
#'   \code{optim} as \code{reltol}.
#'
#' @param trace Non-negative integer. If positive and \code{silent = FALSE},
#'   the optimizer prints its progress. Default 0.
#'
#' @param silent Logical. If \code{TRUE} (default), no progress messages are
#'   printed and \code{trace} is ignored.
#'
#' @return An object of class \code{"gkw_control"}: a list with the validated
#'   components \code{method}, \code{start}, \code{hessian}, \code{maxit},
#'   \code{reltol}, \code{trace} and \code{silent}.
#'
#' @details
#' A fit that stops at \code{maxit} iterations is returned with a warning and
#' \code{convergence = FALSE}, unless the point is confirmed as a maximum (see
#' \code{convergence} in the Value of \code{\link{gkwreg}}).
#'
#' @examples
#' # Default settings
#' gkw_control()
#'
#' # BFGS with more iterations
#' gkw_control(method = "BFGS", maxit = 1000)
#'
#' # Point estimates only
#' gkw_control(hessian = FALSE)
#'
#' # Optimizer progress
#' gkw_control(silent = FALSE, trace = 1)
#'
#' # Starting values for a model with two alpha and one beta coefficient
#' gkw_control(start = list(alpha = c(0.5, 0.2), beta = 1))
#'
#' @seealso
#' \code{\link{gkwreg}}, \code{\link[stats]{nlminb}}, \code{\link[stats]{optim}}.
#'
#' @export
gkw_control <- function(method = c("nlminb", "BFGS"),
                        start = NULL,
                        hessian = TRUE,
                        maxit = 500,
                        reltol = 1e-10,
                        trace = 0,
                        silent = TRUE) {
  # Optimizer: only the two supported methods are accepted
  methods <- c("nlminb", "BFGS")
  if (missing(method)) {
    method <- methods[1L]
  } else if (!is.character(method) || length(method) != 1L ||
    !method %in% methods) {
    stop("'method' must be \"nlminb\" or \"BFGS\"", call. = FALSE)
  }

  if (!is.numeric(maxit) || length(maxit) != 1 || !is.finite(maxit) ||
    maxit <= 0 || maxit != round(maxit) || maxit > .Machine$integer.max) {
    stop("'maxit' must be a single positive integer", call. = FALSE)
  }

  # nlminb accepts a relative tolerance in this range only
  if (!is.numeric(reltol) || length(reltol) != 1 || !is.finite(reltol) ||
    reltol <= .Machine$double.eps || reltol > 0.1) {
    stop("'reltol' must be a single number above .Machine$double.eps and ",
      "at most 0.1",
      call. = FALSE
    )
  }

  if (!is.numeric(trace) || length(trace) != 1 || !is.finite(trace) ||
    trace < 0 || trace != round(trace)) {
    stop("'trace' must be a single non-negative integer", call. = FALSE)
  }

  if (!is.logical(hessian) || length(hessian) != 1 || is.na(hessian)) {
    stop("'hessian' must be a single logical value (TRUE or FALSE)",
      call. = FALSE
    )
  }

  if (!is.logical(silent) || length(silent) != 1 || is.na(silent)) {
    stop("'silent' must be a single logical value (TRUE or FALSE)",
      call. = FALSE
    )
  }

  if (!is.null(start)) {
    if (!is.list(start)) {
      stop("'start' must be NULL or a named list", call. = FALSE)
    }
    if (is.null(names(start)) || any(names(start) == "")) {
      stop("'start' must be a named list with parameter names", call. = FALSE)
    }
    if (anyDuplicated(names(start))) {
      stop("'start' must name each parameter once", call. = FALSE)
    }
  }

  control <- list(
    method = method,
    start = start,
    hessian = hessian,
    maxit = as.integer(maxit),
    reltol = reltol,
    trace = as.integer(trace),
    silent = silent
  )

  class(control) <- "gkw_control"
  return(control)
}


#' Optimizer Control List for a GKw Regression Fit
#'
#' @param control An object of class \code{"gkw_control"}.
#' @return The \code{control} list of \code{nlminb} or \code{optim}.
#' @noRd
.optimizer_control <- function(control) {
  # The optimizer prints its progress only when the fit is not silent
  trace <- if (control$silent) 0L else control$trace

  if (control$method == "nlminb") {
    # Function evaluations get room so that the iteration limit binds first
    list(
      iter.max = control$maxit,
      eval.max = min(4 * control$maxit, .Machine$integer.max),
      rel.tol = control$reltol,
      trace = trace
    )
  } else {
    list(
      maxit = control$maxit,
      reltol = control$reltol,
      trace = trace
    )
  }
}


#' @rdname gkw_control
#' @param x An object of class \code{"gkw_control"}.
#' @param ... Currently not used.
#' @export
print.gkw_control <- function(x, ...) {
  cat("Generalized Kumaraswamy Control Parameters\n")
  cat("===========================================\n\n")

  cat("Optimization:\n")
  cat("  Method:            ", x$method, "\n")
  cat("  Max iterations:    ", x$maxit, "\n")
  cat("  Relative tolerance:", format(x$reltol, scientific = TRUE), "\n")

  cat("\nOutput:\n")
  cat("  Compute Hessian:   ", x$hessian, "\n")
  cat("  Silent mode:       ", x$silent, "\n")
  if (!x$silent) {
    cat("  Trace level:       ", x$trace, "\n")
  }

  if (!is.null(x$start)) {
    cat("\nStarting values:\n")
    cat("  Custom values provided for:", paste(names(x$start), collapse = ", "), "\n")
  }

  invisible(x)
}
