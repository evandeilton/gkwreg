#' @title Simulate responses from a generalized Kumaraswamy regression model
#'
#' @description
#' Draws new responses from the fitted distribution of each observation.
#'
#' @param object An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}.
#' @param nsim Number of response vectors to simulate, a positive integer.
#' @param seed \code{NULL} (default), to continue the random number stream of
#'   the session, or an integer for \code{\link{set.seed}}. With an integer,
#'   the state of the random number generator is put back afterwards.
#' @param ... Not used; any further argument is an error.
#'
#' @details
#' Each value is the quantile of the fitted distribution of its observation at
#' a uniform random number. The same seed gives the same uniform numbers for
#' every family.
#'
#' There is one value per observation of the fit. Observations with zero
#' weight are included, and weights do not change the draws. Rows removed by
#' \code{subset} or \code{na.action} are not included. The estimates are taken
#' as the true parameters: their uncertainty is not part of the draws.
#'
#' When the fitted distribution puts mass closer to 0 or 1 than double
#' precision can represent, some values are exactly 0 or 1. They are returned
#' with a warning; \code{\link{gkwreg}} does not accept them as a response.
#'
#' To simulate at new covariate values, use
#' \code{predict(object, newdata, type = "quantile", at = runif(m),
#' elementwise = TRUE)}, with \code{m} the number of rows of \code{newdata}.
#'
#' @return A data frame with one row per observation of the fit and the columns
#'   \code{sim_1}, \code{sim_2}, ..., one per simulation. The row names are those
#'   of the data, if the fit stores the response, the model frame or the design
#'   matrices, and the row numbers otherwise. As in
#'   \code{\link[stats]{simulate}}, the attribute \code{"seed"} holds the
#'   \code{seed} and the kind of generator or, if \code{seed} is \code{NULL},
#'   the state of the generator before the draws.
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{predict.gkwreg}},
#'   \code{\link{update.gkwreg}}, \code{\link{plot.gkwreg}} for a half-normal
#'   plot with a simulated envelope.
#'
#' @examples
#' data(GasolineYield)
#' fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' sims <- simulate(fit, nsim = 100, seed = 1)
#' sims[1:3, 1:4]
#'
#' # Is the smallest observed yield compatible with the model?
#' mean(sapply(sims, min) <= min(GasolineYield$yield))
#'
#' # One replicate of a parametric bootstrap
#' boot_data <- transform(GasolineYield, yield = sims$sim_1)
#' coef(update(fit, data = boot_data))
#'
#' @importFrom stats simulate
#' @method simulate gkwreg
#' @export
simulate.gkwreg <- function(object, nsim = 1, seed = NULL, ...) {
  .check_unused_dots(...)
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
    nsim < 1 || nsim != round(nsim)) {
    stop("'nsim' must be a positive integer", call. = FALSE)
  }
  if (!is.null(seed) &&
    (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))) {
    stop("'seed' must be NULL or a single number", call. = FALSE)
  }
  pars <- .gkw_params(object)
  n <- nrow(pars$params)

  # Same handling of the generator as in simulate() for "lm" objects
  global <- globalenv()
  if (!exists(".Random.seed", envir = global, inherits = FALSE)) {
    stats::runif(1)
  }
  old_seed <- get(".Random.seed", envir = global)
  if (is.null(seed)) {
    rng_state <- old_seed
  } else {
    on.exit(assign(".Random.seed", old_seed, envir = global))
    set.seed(seed)
    rng_state <- structure(seed, kind = as.list(RNGkind()))
  }

  # Column j holds the uniforms, then the responses, of simulation j
  y <- matrix(stats::runif(n * nsim), n, nsim)
  for (j in seq_len(nsim)) {
    y[, j] <- .gkw_dist(gkwdist::qgkw, y[, j], pars$params,
      log_params = pars$log_params
    )
  }

  missing_rows <- sum(rowSums(is.na(y)) > 0)
  if (missing_rows > 0L) {
    warning("The simulated response could not be computed for ", missing_rows,
      " observation(s); NA returned",
      call. = FALSE
    )
  }
  at_limit <- sum(y == 0 | y == 1, na.rm = TRUE)
  if (at_limit > 0L) {
    warning(at_limit, " simulated value(s) are 0 or 1 in double precision; ",
      "gkwreg() does not accept them as a response",
      call. = FALSE
    )
  }

  colnames(y) <- paste0("sim_", seq_len(nsim))
  out <- as.data.frame(y)
  # Row names of the data, to match the draws with their rows
  labels <- names(object$y)
  if (is.null(labels)) labels <- rownames(object$model)
  if (is.null(labels)) labels <- rownames(object$x[[1L]])
  if (length(labels) == n) rownames(out) <- labels
  attr(out, "seed") <- rng_state
  out
}
