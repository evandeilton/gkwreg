#' @title Diagnostic plots for generalized Kumaraswamy regression models
#'
#' @description
#' Draws up to four diagnostic panels for a fitted \code{"gkwreg"} model:
#' residuals against the observation index and against the linear predictor,
#' a half-normal plot of the absolute residuals with a simulated envelope, and
#' the observed response against the fitted mean.
#'
#' @param x An object of class \code{"gkwreg"}, the result of
#'   \code{\link{gkwreg}}, fitted with \code{y = TRUE} or \code{model = TRUE}
#'   (the defaults).
#' @param which Integer vector with the panels to draw, a subset of
#'   \code{1:4} (default, all panels); see \sQuote{Details}.
#' @param type Character string, the type of residual, as in
#'   \code{\link{residuals.gkwreg}}: \code{"quantile"} (default),
#'   \code{"pearson"}, \code{"cox-snell"} or \code{"response"}.
#' @param caption Panel titles. \code{NULL} (default) uses
#'   \code{"Residuals vs index"}, \code{"Residuals vs linear predictor"},
#'   \code{"Half-normal plot"} and \code{"Observed vs fitted"}. Otherwise a
#'   character vector or list, either with four unnamed titles or with
#'   titles named by the panel numbers they replace, such as
#'   \code{c("3" = "Envelope")}.
#' @param main Character string placed before every panel title, separated by
#'   \code{" - "}. Default \code{""} (nothing).
#' @param sub.caption Character string drawn under every panel title (as the
#'   subtitle with \pkg{ggplot2}). Default \code{""} (nothing); \code{NULL}
#'   uses the model call.
#' @param nsim Number of simulated response vectors of the envelope. Default
#'   \code{100}.
#' @param level Pointwise coverage of the envelope, in (0, 1). Default
#'   \code{0.90}.
#' @param seed \code{NULL} (default) or a single number passed to
#'   \code{\link{set.seed}} before the envelope is simulated; \code{NULL}
#'   simulates from the current state of the random number generator. The
#'   state of the session is the same before and after the call, so repeated
#'   calls give the same envelope until other random numbers are drawn.
#' @param use_ggplot Logical. If \code{FALSE} (default) the panels are drawn
#'   with base graphics; if \code{TRUE} with \pkg{ggplot2}, which must be
#'   installed.
#' @param arrange_plots Logical, for \code{use_ggplot = TRUE} only. If
#'   \code{TRUE}, the panels are drawn on one page in a grid of two columns
#'   with \pkg{gridExtra}, which must be installed. If \code{FALSE} (default),
#'   each panel is printed on its own page.
#' @param theme_fn A \pkg{ggplot2} theme function, for
#'   \code{use_ggplot = TRUE} only. \code{NULL} (default) uses
#'   \code{ggplot2::theme_minimal}.
#' @param save_diagnostics Logical. If \code{TRUE}, the data of the panels
#'   are returned; see \sQuote{Value}. Default \code{FALSE}.
#' @param ask Logical, for base graphics only: ask before each new page? The
#'   default is \code{TRUE} when the panels do not fit in the layout of an
#'   interactive device, as in \code{\link[stats]{plot.lm}}.
#' @param ... Arguments of \code{\link[graphics]{plot.default}} and
#'   graphical parameters (\code{\link[graphics]{par}}) for every panel of the
#'   base graphics, such as \code{pch}, \code{col}, \code{cex} or
#'   \code{xlab}; the font \code{family} is not accepted. Any other argument
#'   is an error, and so is any argument here with \code{use_ggplot = TRUE}.
#'
#' @details
#' The residuals are \code{residuals(x, type = type)} and the fitted means are
#' \code{fitted(x)}. Observations without a finite residual are left out of
#' the panels, with a warning; the call is an error when no residual is
#' finite. Observations with zero weight are left out of every panel; the
#' others count once each, whatever their weight.
#'
#' \strong{Panel 1} shows the residuals against the observation index, with a
#' horizontal line at zero and a \code{\link[stats]{lowess}} curve. Trends
#' point to dependence on the order of the data.
#'
#' \strong{Panel 2} shows the residuals against the linear predictor of the
#' first modeled parameter of the family, with a line at zero and a lowess
#' curve. Curvature points to a misspecified predictor or link. This panel
#' needs the design of the fit (\code{model = TRUE} or \code{x = TRUE}).
#'
#' \strong{Panel 3} shows the ordered absolute residuals against the
#' half-normal quantiles
#' \eqn{\Phi^{-1}\{(i + n - 1/8) / (2n + 1/2)\}}, \eqn{i = 1, \ldots, n},
#' with a simulated envelope. \code{nsim} response vectors are drawn from the
#' fitted distributions, their residuals of the same type are computed at the
#' fitted parameters (the model is not refitted) and their absolute values are
#' ordered within each simulation. The envelope is, at each rank, the
#' \code{(1 - level) / 2} and \code{(1 + level) / 2} quantiles
#' (\code{\link[stats]{quantile}}, type 7) across simulations, and the
#' reference curve is the median. The envelope is pointwise: it covers the
#' simulated absolute residual of each rank with probability \code{level}.
#' The responses are simulated by inversion, \eqn{y^* = F_i^{-1}(u)} with
#' uniform \eqn{u}; quantile and Cox-Snell residuals of \eqn{y^*} are
#' \eqn{\Phi^{-1}(u)} and \eqn{-\log(1 - u)}.
#'
#' \strong{Panel 4} shows the observed response against the fitted mean, with
#' the identity line and a lowess curve.
#'
#' @return
#' Invisibly, \code{x} with base graphics and, with \code{use_ggplot = TRUE},
#' the list of \code{ggplot} objects of the requested panels, named
#' \code{"index"}, \code{"linpred"}, \code{"half_normal"} and
#' \code{"observed"}.
#'
#' With \code{save_diagnostics = TRUE} the panels are drawn and the value is
#' instead, invisibly, a list with
#' \describe{
#'   \item{\code{data}}{A data frame with one row per observation with
#'     positive weight and the columns \code{index} (row number in the fit),
#'     \code{y} (observed response), \code{fitted}
#'     (fitted mean) and \code{resid} (residual); \code{linpred} (linear
#'     predictor of the first modeled parameter) when the fit stores its
#'     model frame or design matrices; and, when panel 3 is requested,
#'     \code{hn_quantile} (half-normal quantile at the rank of the absolute
#'     residual), \code{hn_lower}, \code{hn_median} and \code{hn_upper}
#'     (envelope and median at that rank).}
#'   \item{\code{type}}{The residual type.}
#'   \item{\code{level}, \code{nsim}}{The settings of the envelope.}
#'   \item{\code{plots}}{The list of \code{ggplot} objects, with
#'     \code{use_ggplot = TRUE} only.}
#' }
#'
#' @references
#' Atkinson, A. C. (1985). \emph{Plots, Transformations and Regression}.
#' Oxford University Press.
#'
#' Dunn, P. K., & Smyth, G. K. (1996). Randomized Quantile Residuals.
#' \emph{Journal of Computational and Graphical Statistics}, \strong{5}(3),
#' 236-244.
#'
#' @examples
#' data(FoodExpenditure)
#' fit <- gkwreg(I(food / income) ~ income + persons | persons,
#'   data = FoodExpenditure, family = "kw"
#' )
#'
#' op <- par(mfrow = c(2, 2))
#' plot(fit, seed = 1)
#' par(op)
#'
#' # Half-normal plot of Pearson residuals with a 95% envelope
#' plot(fit, which = 3, type = "pearson", level = 0.95, seed = 1)
#'
#' # Data of the panels
#' diag <- plot(fit, seed = 1, save_diagnostics = TRUE)
#' head(diag$data)
#'
#' @seealso \code{\link{gkwreg}}, \code{\link{residuals.gkwreg}},
#'   \code{\link{fitted.gkwreg}}
#'
#' @keywords hplot methods regression
#' @export
plot.gkwreg <- function(x,
                        which = 1:4,
                        type = c("quantile", "pearson", "cox-snell", "response"),
                        caption = NULL,
                        main = "",
                        sub.caption = "",
                        nsim = 100,
                        level = 0.90,
                        seed = NULL,
                        use_ggplot = FALSE,
                        arrange_plots = FALSE,
                        theme_fn = NULL,
                        save_diagnostics = FALSE,
                        ask = prod(par("mfcol")) < length(which) &&
                          grDevices::dev.interactive(),
                        ...) {
  type <- match.arg(type)
  if (!is.numeric(which) || length(which) == 0L || !all(which %in% 1:4)) {
    stop("'which' must contain panel numbers between 1 and 4", call. = FALSE)
  }
  which <- unique(as.integer(which))
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
    nsim < 1 || nsim != round(nsim)) {
    stop("'nsim' must be a positive integer", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
    level <= 0 || level >= 1) {
    stop("'level' must be a number in (0, 1)", call. = FALSE)
  }
  if (!is.null(seed) &&
    (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))) {
    stop("'seed' must be NULL or a single number", call. = FALSE)
  }

  # The RNG state of the session is put back as it was found, or removed if
  # there was none
  global <- globalenv()
  old_seed <- global[[".Random.seed"]]
  on.exit(
    if (is.null(old_seed)) {
      suppressWarnings(rm(".Random.seed", envir = global))
    } else {
      assign(".Random.seed", old_seed, envir = global)
    }
  )

  # Arguments of one graphics system are errors in the other
  if (isTRUE(use_ggplot)) {
    .check_unused_dots(...)
    if (!missing(ask)) {
      stop("'ask' applies to base graphics only", call. = FALSE)
    }
    for (pkg in c("ggplot2", if (isTRUE(arrange_plots)) "gridExtra")) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        stop("Package '", pkg, "' is needed for this plot; install it or ",
          "use base graphics",
          call. = FALSE
        )
      }
    }
    if (is.null(theme_fn)) theme_fn <- ggplot2::theme_minimal
    if (!is.function(theme_fn)) {
      stop("'theme_fn' must be a ggplot2 theme function", call. = FALSE)
    }
  } else {
    if (!isFALSE(arrange_plots) || !is.null(theme_fn)) {
      stop("'arrange_plots' and 'theme_fn' apply to 'use_ggplot = TRUE' only",
        call. = FALSE
      )
    }
    # '...' holds arguments and graphical parameters of plot.default().
    # 'family' names a distribution in this package and is not accepted as a
    # font family. The names are read from the call, so no argument is
    # evaluated before a panel exists
    dots <- names(match.call(expand.dots = FALSE)$...)
    known <- c(
      setdiff(
        names(formals(graphics::plot.default)),
        c("x", "y", "panel.first", "panel.last", "...")
      ),
      "adj", "bg", "bty", "cex", "cex.axis", "cex.lab", "cex.main", "cex.sub",
      "col", "col.axis", "col.lab", "col.main", "col.sub", "fg", "font",
      "font.axis", "font.lab", "font.main", "font.sub", "lab", "las", "lend",
      "ljoin", "lmitre", "lty", "lwd", "mgp", "pch", "tck", "tcl", "xaxp",
      "xaxs", "xaxt", "xpd", "yaxp", "yaxs", "yaxt"
    )
    if (...length() > 0L && (is.null(dots) || !all(dots %in% known))) {
      stop("unused argument",
        if (!is.null(dots)) paste0(": ", paste(setdiff(dots, known), collapse = ", ")),
        call. = FALSE
      )
    }
  }

  # Panel titles: defaults, replaced in full or by panel number
  titles <- c(
    "Residuals vs index", "Residuals vs linear predictor",
    "Half-normal plot", "Observed vs fitted"
  )
  if (!is.null(caption)) {
    caption <- unlist(caption)
    by_number <- !is.null(names(caption))
    if (!is.character(caption) ||
      (by_number && !all(names(caption) %in% as.character(1:4))) ||
      (!by_number && length(caption) != 4L)) {
      stop("'caption' must hold four titles or titles named by panel ",
        "numbers between 1 and 4",
        call. = FALSE
      )
    }
    titles[if (by_number) as.integer(names(caption)) else 1:4] <- caption
  }
  if (nzchar(main)) titles <- paste(main, "-", titles)
  if (is.null(sub.caption)) {
    sub.caption <- paste(deparse(x$call), collapse = "\n")
  }

  diag <- .gkw_diagnostics(x, which, type, nsim, level, seed)
  panels <- lapply(which, .gkw_panel,
    data = diag$data, type = type, titles = titles, eta_name = x$param_names[1L]
  )
  names(panels) <- c("index", "linpred", "half_normal", "observed")[which]

  if (isTRUE(use_ggplot)) {
    plots <- lapply(panels, .gkw_panel_ggplot,
      sub.caption = sub.caption, theme_fn = theme_fn
    )
    if (isTRUE(arrange_plots) && length(plots) > 1L) {
      gridExtra::grid.arrange(grobs = plots, ncol = 2L)
    } else {
      for (p in plots) print(p)
    }
    value <- plots
    diag$plots <- plots
  } else {
    if (ask) {
      oask <- grDevices::devAskNewPage(TRUE)
      on.exit(grDevices::devAskNewPage(oask), add = TRUE)
    }
    for (panel in panels) {
      grDevices::dev.hold()
      .gkw_panel_base(panel, sub.caption, ...)
      grDevices::dev.flush()
    }
    value <- x
  }

  invisible(if (isTRUE(save_diagnostics)) diag else value)
}


#' Data of the Diagnostic Panels
#'
#' @param x A \code{gkwreg} object.
#' @param which Panel numbers.
#' @param type Residual type.
#' @param nsim,level,seed Settings of the half-normal envelope.
#' @return A list with \code{data}, a data frame with one row per
#'   observation, \code{type}, \code{level} and \code{nsim}.
#' @noRd
.gkw_diagnostics <- function(x, which, type, nsim, level, seed) {
  # Residuals that are not finite are reported once and left out; rows with
  # zero weight are not part of the fit and are left out silently
  resid <- suppressWarnings(residuals(x, type = type))
  used <- if (is.null(x$weights)) rep(TRUE, length(resid)) else x$weights > 0
  ok <- is.finite(resid) & used
  if (!any(ok)) {
    stop("No finite residuals to plot: the fitted parameters are outside ",
      "the parameter space",
      call. = FALSE
    )
  }
  if (!all(ok[used])) {
    warning(sum(!ok[used]), " observation(s) without a finite residual are ",
      "left out of the panels",
      call. = FALSE
    )
  }
  data <- data.frame(
    index = seq_along(resid),
    y = .gkw_response(x),
    fitted = fitted(x),
    resid = resid
  )

  # The linear predictor needs the design of the fit; without it the column
  # is left out unless its panel is requested
  if (2L %in% which || !is.null(x$x) || !is.null(x$model)) {
    data$linpred <- as.vector(.gkw_params(x, eta = TRUE)$eta[, 1L])
  }

  if (3L %in% which) {
    # Each observation with a finite residual takes the coordinates of the
    # rank of its |residual| among them; the others have none
    rank <- rep(NA_integer_, length(resid))
    rank[ok] <- order(order(abs(resid[ok])))
    pars <- .gkw_params(x)
    hn <- .gkw_half_normal(
      pars$params[ok, , drop = FALSE], x$family, type, nsim, level,
      seed, pars$log_params[ok, , drop = FALSE]
    )
    data <- cbind(data, hn[rank, , drop = FALSE])
    rownames(data) <- NULL
  }
  if (!all(used)) {
    data <- data[used, , drop = FALSE]
    rownames(data) <- NULL
  }

  list(data = data, type = type, level = level, nsim = nsim)
}


#' Half-Normal Quantiles and Simulated Envelope
#'
#' @param params n x 5 matrix of fitted parameters.
#' @param family Family name.
#' @param type Residual type.
#' @param nsim Number of simulated response vectors.
#' @param level Pointwise coverage of the envelope.
#' @param seed \code{NULL} or a seed for the simulation. The caller restores
#'   the RNG state.
#' @param log_params Logarithms of \code{params}, for rows outside the
#'   range of a double.
#' @return A data frame with one row per rank of the absolute residuals:
#'   \code{hn_quantile}, \code{hn_lower}, \code{hn_median} and
#'   \code{hn_upper}.
#' @noRd
.gkw_half_normal <- function(params, family, type, nsim, level, seed,
                             log_params = NULL) {
  n <- nrow(params)
  if (!is.null(seed)) set.seed(seed)

  # Column j holds the uniforms of simulation j
  u <- matrix(stats::runif(n * nsim), n, nsim)

  # Residuals of y* = F^{-1}(u) at the fitted parameters. F(y*) = u, so the
  # quantile and Cox-Snell residuals are functions of u alone
  sim <- switch(type,
    "quantile" = stats::qnorm(u),
    "cox-snell" = -log1p(-u),
    {
      # Column j of u is replaced by the residuals of simulation j
      moments <- .gkw_moments(params, family,
        warn = character(0),
        log_params = log_params
      )
      for (j in seq_len(nsim)) {
        y <- .gkw_dist(gkwdist::qgkw, u[, j], params, log_params = log_params)
        u[, j] <- .gkw_residuals(y, params, family, type, moments)
      }
      u
    }
  )
  sim <- abs(sim)

  # Order statistics of each simulation (columns), then the same rank sorted
  # across simulations (rows); NA last in both
  sim[] <- sim[order(col(sim), sim)]
  sim <- matrix(sim[order(row(sim), sim)], n, nsim, byrow = TRUE)

  i <- seq_len(n)
  data.frame(
    hn_quantile = stats::qnorm((i + n - 1 / 8) / (2 * n + 1 / 2)),
    hn_lower = .row_quantile(sim, (1 - level) / 2),
    hn_median = .row_quantile(sim, 0.5),
    hn_upper = .row_quantile(sim, (1 + level) / 2)
  )
}


#' Quantile of Each Row of a Matrix with Sorted Rows
#'
#' @param sorted Numeric matrix, each row in increasing order.
#' @param prob A single probability.
#' @return The type 7 quantile (the default of \code{stats::quantile}) of
#'   every row.
#' @noRd
.row_quantile <- function(sorted, prob) {
  # Position (m - 1) prob + 1 among m order statistics, as stats::quantile
  h <- (ncol(sorted) - 1) * prob + 1
  lo <- floor(h + 4 * .Machine$double.eps)
  frac <- h - lo
  if (abs(frac) < 4 * .Machine$double.eps) {
    # Exact order statistic; avoids 0 * Inf
    return(sorted[, lo])
  }
  (1 - frac) * sorted[, lo] + frac * sorted[, lo + 1L]
}


#' Contents of One Diagnostic Panel
#'
#' @param i Panel number.
#' @param data Data frame of \code{.gkw_diagnostics()}.
#' @param type Residual type.
#' @param titles The four panel titles.
#' @param eta_name Name of the parameter of the linear predictor.
#' @return A list with the points (\code{x}, \code{y}), the labels and the
#'   reference elements of the panel: \code{line} (\code{"zero"} or
#'   \code{"identity"}), \code{smooth} (lowess curve) and \code{envelope}.
#' @noRd
.gkw_panel <- function(i, data, type, titles, eta_name) {
  label <- paste(
    c(
      quantile = "Quantile", pearson = "Pearson",
      "cox-snell" = "Cox-Snell", response = "Response"
    )[[type]],
    "residuals"
  )
  panel <- switch(i,
    list(
      x = data$index, y = data$resid,
      xlab = "Observation index", ylab = label, line = "zero"
    ),
    list(
      x = data$linpred, y = data$resid,
      xlab = paste0("Linear predictor (", eta_name, ")"),
      ylab = label, line = "zero"
    ),
    {
      # Points and envelope in increasing order of the half-normal quantile
      ord <- order(data$hn_quantile)
      list(
        x = data$hn_quantile[ord], y = abs(data$resid)[ord],
        xlab = "Half-normal quantiles", ylab = paste("Absolute", tolower(label)),
        envelope = data[ord, c("hn_lower", "hn_median", "hn_upper")]
      )
    },
    list(
      x = data$fitted, y = data$y,
      xlab = "Fitted mean", ylab = "Observed response", line = "identity"
    )
  )
  panel$main <- titles[i]

  # Lowess curve through the finite points of the scatter panels
  ok <- is.finite(panel$x) & is.finite(panel$y)
  if (i != 3L && sum(ok) > 1L) {
    panel$smooth <- stats::lowess(panel$x[ok], panel$y[ok])
  }
  panel
}


#' Draw One Diagnostic Panel with Base Graphics
#'
#' @param panel Result of \code{.gkw_panel()}.
#' @param sub.caption Text drawn under the title.
#' @param ... Graphical parameters of \code{plot()}; they take precedence over
#'   the labels and limits of the panel.
#' @return \code{NULL}, invisibly.
#' @noRd
.gkw_panel_base <- function(panel, sub.caption, ...) {
  args <- list(...)
  defaults <- panel[c("x", "y", "xlab", "ylab", "main")]
  if (!is.null(env <- panel$envelope)) {
    # Room for the envelope
    defaults$ylim <- range(panel$y, env$hn_lower, env$hn_upper, finite = TRUE)
  }
  do.call("plot", c(defaults[setdiff(names(defaults), names(args))], args))

  if (identical(panel$line, "zero")) abline(h = 0, lty = 2, col = "gray")
  if (identical(panel$line, "identity")) abline(0, 1, lty = 2, col = "gray")
  if (!is.null(panel$smooth)) lines(panel$smooth, col = "red", lwd = 2)
  if (!is.null(env)) {
    lines(panel$x, env$hn_median, lty = 2, col = "gray")
    lines(panel$x, env$hn_lower, lty = 2, col = "blue")
    lines(panel$x, env$hn_upper, lty = 2, col = "blue")
  }
  if (nzchar(sub.caption)) {
    mtext(sub.caption, side = 3, line = 0.25, cex = 0.8, col = "gray40")
  }
  invisible(NULL)
}


#' Build One Diagnostic Panel with ggplot2
#'
#' @param panel Result of \code{.gkw_panel()}.
#' @param sub.caption Subtitle.
#' @param theme_fn A ggplot2 theme function.
#' @return A \code{ggplot} object.
#' @noRd
.gkw_panel_ggplot <- function(panel, sub.caption, theme_fn) {
  .data <- ggplot2::.data
  line <- function(y, color, ...) {
    ggplot2::geom_line(
      data = data.frame(x = y$x, y = y$y), color = color, na.rm = TRUE, ...
    )
  }

  p <- ggplot2::ggplot(
    data.frame(x = panel$x, y = panel$y),
    ggplot2::aes(x = .data$x, y = .data$y)
  ) +
    ggplot2::geom_point(na.rm = TRUE)

  if (identical(panel$line, "zero")) {
    p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray")
  }
  if (identical(panel$line, "identity")) {
    p <- p + ggplot2::geom_abline(
      intercept = 0, slope = 1, linetype = "dashed", color = "gray"
    )
  }
  if (!is.null(panel$smooth)) {
    p <- p + line(panel$smooth, "red")
  }
  if (!is.null(env <- panel$envelope)) {
    p <- p +
      line(list(x = panel$x, y = env$hn_median), "gray", linetype = "dashed") +
      line(list(x = panel$x, y = env$hn_lower), "blue", linetype = "dashed") +
      line(list(x = panel$x, y = env$hn_upper), "blue", linetype = "dashed")
  }

  p +
    ggplot2::labs(
      x = panel$xlab, y = panel$ylab, title = panel$main,
      subtitle = if (nzchar(sub.caption)) sub.caption
    ) +
    theme_fn()
}
