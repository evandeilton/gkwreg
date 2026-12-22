#' Fit generalized Kumaraswamy regression models
#'
#' @description
#' Fits a regression model for a response in the open interval (0, 1) with the
#' generalized Kumaraswamy (GKw) distribution or one of its six sub-families,
#' by maximum likelihood. Each modeled parameter of the distribution has its
#' own linear predictor and link function.
#'
#' @param formula An object of class \code{\link[Formula]{Formula}} (or one that
#'   can be coerced to that class) with one response and up to one right-hand
#'   side part per modeled parameter, separated by \code{|}:
#'   \code{y ~ part_1 | part_2 | ...}. Part \eqn{i} is the linear predictor of
#'   the \eqn{i}-th modeled parameter of \code{family}, in the order of the
#'   table in \sQuote{Details}. Omitted trailing parts are intercept-only. More
#'   parts than modeled parameters and \code{offset()} terms are errors. The
#'   response must lie in (0, 1) and may be an expression such as
#'   \code{I(a / b)}.
#' @param data An optional data frame with the variables of \code{formula}.
#'   Variables not found in \code{data} are taken from the environment of
#'   \code{formula}.
#' @param family Character string, the distribution family: \code{"gkw"}
#'   (default), \code{"bkw"}, \code{"kkw"}, \code{"ekw"}, \code{"mc"},
#'   \code{"kw"} or \code{"beta"}; see \sQuote{Details}.
#' @param link Link functions of the modeled parameters: \code{NULL} (default),
#'   one link name for every modeled parameter, or a named list for some of
#'   them, such as \code{list(beta = "logit")}; parameters not named keep the
#'   default. The links are \code{"log"} (default for every parameter),
#'   \code{"logit"}, \code{"probit"}, \code{"cauchy"} and \code{"cloglog"};
#'   see \sQuote{Details}.
#' @param link_scale Upper bound of a parameter with a bounded link
#'   (\code{"logit"}, \code{"probit"}, \code{"cauchy"}, \code{"cloglog"}):
#'   a single positive number for all such parameters or a named list such as
#'   \code{list(beta = 20)}. Default 10. Naming a parameter with the log link,
#'   or giving a single number when no parameter has a bounded link, is an
#'   error.
#' @param subset An optional expression, evaluated in \code{data}, that selects
#'   the observations used in the fit.
#' @param na.action A function that handles missing values in the variables of
#'   any formula part. Default \code{getOption("na.action")}.
#'   \code{\link[stats]{na.exclude}} drops the same rows as
#'   \code{\link[stats]{na.omit}}; fitted values and residuals are not padded
#'   with \code{NA}.
#' @param weights An optional vector of non-negative case weights, evaluated
#'   in \code{data} like the variables of \code{formula}. Observation
#'   \eqn{i} contributes \eqn{w_i \log f(y_i)} to the log-likelihood.
#'   Observations with zero weight are not used in the fit but have fitted
#'   values and residuals. Without \code{weights}, every observation has
#'   weight 1. See \sQuote{Details}.
#' @param contrasts Optional named list of contrasts for the factors of the
#'   model, as the \code{contrasts.arg} argument of
#'   \code{\link[stats]{model.matrix}}.
#' @param control An object from \code{\link{gkw_control}} with the optimizer,
#'   the starting values, the iteration limit and tolerance, the computation of
#'   standard errors and the verbosity.
#' @param model Logical. If \code{TRUE} (default), the model frame is returned
#'   as component \code{model}.
#' @param x Logical. If \code{TRUE}, the list of design matrices, one per
#'   modeled parameter, is returned as component \code{x}. Default \code{FALSE}.
#' @param y Logical. If \code{TRUE} (default), the response is returned as
#'   component \code{y}.
#'
#' @details
#' \subsection{Model}{
#' The GKw density on (0, 1), with positive parameters \eqn{\alpha},
#' \eqn{\beta}, \eqn{\gamma}, \eqn{\lambda} and \eqn{\delta \ge 0}, is
#' \deqn{f(y) = \frac{\lambda \alpha \beta}{B(\gamma, \delta + 1)}\,
#'   y^{\alpha - 1} (1 - y^\alpha)^{\beta - 1}
#'   \{1 - (1 - y^\alpha)^\beta\}^{\gamma \lambda - 1}
#'   [1 - \{1 - (1 - y^\alpha)^\beta\}^\lambda]^\delta,}
#' where \eqn{B} is the beta function. Each family models some of the
#' parameters, in the order given below, and fixes the others:
#' \tabular{lll}{
#'   \strong{Family} \tab \strong{Modeled parameters} \tab \strong{Fixed} \cr
#'   \code{"gkw"} \tab \eqn{\alpha, \beta, \gamma, \delta, \lambda} \tab none \cr
#'   \code{"bkw"} \tab \eqn{\alpha, \beta, \gamma, \delta} \tab
#'     \eqn{\lambda = 1} \cr
#'   \code{"kkw"} \tab \eqn{\alpha, \beta, \delta, \lambda} \tab
#'     \eqn{\gamma = 1} \cr
#'   \code{"ekw"} \tab \eqn{\alpha, \beta, \lambda} \tab
#'     \eqn{\gamma = 1, \delta = 0} \cr
#'   \code{"mc"} \tab \eqn{\gamma, \delta, \lambda} \tab
#'     \eqn{\alpha = 1, \beta = 1} \cr
#'   \code{"kw"} \tab \eqn{\alpha, \beta} \tab
#'     \eqn{\gamma = 1, \delta = 0, \lambda = 1} \cr
#'   \code{"beta"} \tab \eqn{\gamma, \delta} \tab
#'     \eqn{\alpha = 1, \beta = 1, \lambda = 1}
#' }
#' The families are generalized Kumaraswamy (gkw), beta-Kumaraswamy (bkw),
#' Kumaraswamy-Kumaraswamy (kkw), exponentiated Kumaraswamy (ekw), McDonald
#' (mc), Kumaraswamy (kw) and beta. The \code{"beta"} family is the beta
#' distribution with \code{shape1} \eqn{= \gamma} and \code{shape2}
#' \eqn{= \delta + 1}. The linear predictors act on the distribution
#' parameters; the mean and the variance of the response follow from them (see
#' \code{\link{predict.gkwreg}}).
#'
#' For observation \eqn{i} and modeled parameter \eqn{j},
#' \eqn{\theta_{ij} = g_j^{-1}(x_{ij}^\top b_j)}, where \eqn{x_{ij}} is the row
#' of the design matrix of formula part \eqn{j}. For example, with
#' \code{family = "kw"}, \code{y ~ x1 | x2} has \eqn{\alpha} depend on
#' \code{x1} and \eqn{\beta} on \code{x2}, and \code{y ~ x1} has \eqn{\beta}
#' constant. One model frame is built from all parts, so \code{subset} and
#' \code{na.action} select the same observations for every parameter. The
#' design matrix of every part must have full column rank.
#' }
#'
#' \subsection{Links}{
#' With linear predictor \eqn{\eta} and upper bound \eqn{s}
#' (\code{link_scale}), the parameter \eqn{\theta} is
#' \tabular{lll}{
#'   \strong{Link} \tab \strong{Parameter} \tab \strong{Range} \cr
#'   \code{"log"} \tab \eqn{\exp(\eta)} \tab \eqn{(0, \infty)} \cr
#'   \code{"logit"} \tab \eqn{s / (1 + \exp(-\eta))} \tab \eqn{(0, s)} \cr
#'   \code{"probit"} \tab \eqn{s \, \Phi(\eta)} \tab \eqn{(0, s)} \cr
#'   \code{"cauchy"} \tab \eqn{s \, (1/2 + \arctan(\eta) / \pi)} \tab
#'     \eqn{(0, s)} \cr
#'   \code{"cloglog"} \tab \eqn{s \, (1 - \exp(-\exp(\eta)))} \tab \eqn{(0, s)}
#' }
#' A bounded link restricts the model: an estimate close to \code{link_scale}
#' indicates that the bound is too small for the data.
#' }
#'
#' \subsection{Estimation}{
#' The negative log-likelihood is minimized with \code{\link[stats]{nlminb}}
#' (default) or with the BFGS method of \code{\link[stats]{optim}}, with the
#' gradient computed by automatic differentiation in \pkg{TMB}; see
#' \code{\link{gkw_control}}. The responses are used as given. Standard errors
#' come from the inverse of the Hessian of the negative log-likelihood at the
#' estimates.
#'
#' Without starting values in \code{control}, the coefficients of the families
#' \code{"kw"}, \code{"beta"}, \code{"ekw"} and \code{"mc"} start at zero.
#' With a bounded link, zero puts the parameter in the middle of its range, so
#' the fit also starts from the point with the bounded parameters at 1, where
#' the bound and the design allow it, and, for these four families, from the
#' estimates under the log link. The solution with the highest log-likelihood
#' is kept.
#'
#' The log-likelihood of \code{"kw"}, \code{"beta"}, \code{"ekw"} and
#' \code{"mc"} can also have several local maxima, so a search with
#' closed-form derivatives follows. It starts from zero, from the bounded
#' parameters at 1, from fits with the covariates of one parameter at a time
#' and, for \code{"ekw"} and \code{"mc"}, from the \code{"kw"} and
#' \code{"beta"} estimates. If it finds a maximum with a log-likelihood higher
#' by more than 0.01, the optimizer starts again from that point. Solutions
#' with weakly identified parameters (\code{weak}) are not used, and a solution
#' without standard errors does not replace one that has them.
#' There is no search when \code{maxit} in \code{control} is below 150.
#'
#' For \code{"gkw"}, \code{"kkw"} and \code{"bkw"} the log-likelihood can have
#' several local maxima and nearly flat directions, so the fit starts from
#' several points and keeps the solution with the highest log-likelihood:
#' zero and, with bounded links, the bounded parameters at 1; the same points
#' with \eqn{\delta} at 1 and at \eqn{e^2}; the estimates of
#' the nested families (\code{"kw"} and \code{"ekw"} for \code{"kkw"}, with
#' \eqn{\delta = 0.01} in place of their \eqn{\delta = 0}; \code{"kw"} and
#' \code{"beta"} for \code{"bkw"}; \code{"kkw"} and \code{"bkw"} for
#' \code{"gkw"}); and a nested estimate with \eqn{\delta} below 0.001, moved
#' to \eqn{\delta = 1}.
#'
#' Last, the fit is compared with the fits of its nested families. If one of
#' them has a higher log-likelihood, the optimizer starts again from its
#' estimates and the solution with the higher log-likelihood is kept, even
#' without standard errors. The log-likelihood of a fit is then not below that
#' of a nested family, up to numerical error, when both fits have the same
#' linear predictors for the shared parameters, links and control settings,
#' every formula part has an intercept, the links can represent the values that
#' the nested family fixes, and \code{control} has no \code{start} and a
#' \code{maxit} of at least 150. The optimizer can still fail next to a limit
#' of the parameter space, and a solution found this way need not be the global
#' maximum.
#' }
#'
#' \subsection{Weights}{
#' The weights are case (frequency) weights: the fit maximizes
#' \eqn{\sum_i w_i \log f(y_i)}, so an integer weight \eqn{m} gives the
#' estimates, log-likelihood and standard errors of the data with that
#' observation repeated \eqn{m} times. Non-integer weights are accepted and
#' read the same way. Multiplying all weights by a constant does not change
#' the estimates; it multiplies the log-likelihood by the constant and divides
#' \code{vcov} by it. Missing weights follow \code{na.action}; negative or
#' infinite weights are errors.
#'
#' Observations with zero weight are left out of the fit, and the design
#' matrices must have full column rank on the other observations. They keep
#' fitted values, predictions and residuals, which are then out-of-sample
#' values. \code{nobs()} counts the observations with positive weight, as in
#' \code{\link[stats]{glm}} and \code{betareg}; \code{df.residual} and
#' \code{BIC()} use that count, so they differ from those of the data with
#' repeated observations. Residuals are not multiplied by the weights.
#'
#' The standard errors are those of case weights. They are not valid for
#' sampling (survey) weights, which need a sandwich estimator; see
#' \code{\link{estfun.gkwreg}}.
#' }
#'
#' \subsection{Warnings}{
#' A fit is returned with a warning in each of these cases: the optimizer did
#' not converge (\code{convergence} is \code{FALSE}); the Hessian is not
#' positive definite (\code{se} and \code{vcov} are \code{NA}); a fitted
#' parameter is at the boundary of the parameter space (\code{boundary} is
#' \code{TRUE}); the standard error of a linear predictor is 20 or more
#' (\code{weak}). The last two indicate that the data do not determine all
#' parameters of the family and that a nested family may be adequate.
#' }
#'
#' @return
#' An object of class \code{"gkwreg"}: a list with components
#' \describe{
#'   \item{\code{call}}{The matched call.}
#'   \item{\code{family}}{The family.}
#'   \item{\code{formula}}{The \code{formula} argument.}
#'   \item{\code{coefficients}}{Named numeric vector of estimated coefficients,
#'     on the scale of the linear predictors, with names of the form
#'     \code{"parameter:term"}, such as \code{"alpha:(Intercept)"}.}
#'   \item{\code{fitted.values}}{Means of the fitted distributions, one per
#'     observation (see \code{\link{predict.gkwreg}}); \code{NA}, with a
#'     warning, where the mean cannot be computed.}
#'   \item{\code{residuals}}{Response residuals, observed minus fitted mean.}
#'   \item{\code{fitted_parameters}}{Named list with the mean over the
#'     observations of each of the five distribution parameters, weighted
#'     and over the observations with positive weight when \code{weights}
#'     is given.}
#'   \item{\code{parameter_vectors}}{Named list with the per-observation
#'     values of the five distribution parameters, \code{alphaVec},
#'     \code{betaVec}, \code{gammaVec}, \code{deltaVec} and \code{lambdaVec};
#'     fixed parameters hold their fixed value.}
#'   \item{\code{link}}{Named list with the link of every modeled parameter.}
#'   \item{\code{link_scale}}{Named list with the link scale of every modeled
#'     parameter; \code{NA} under the log link.}
#'   \item{\code{param_names}}{Names of the modeled parameters, in the order of
#'     the formula parts.}
#'   \item{\code{fixed_params}}{Named list with the values of the parameters
#'     the family fixes.}
#'   \item{\code{loglik}}{Maximized log-likelihood, weighted when
#'     \code{weights} is given.}
#'   \item{\code{aic}, \code{bic}}{Information criteria,
#'     \code{-2 * loglik + 2 * npar} and \code{-2 * loglik + log(nobs) * npar}.}
#'   \item{\code{deviance}}{\code{-2 * loglik}.}
#'   \item{\code{df.residual}}{\code{nobs - npar}.}
#'   \item{\code{nobs}}{Number of observations used in the fit: those with
#'     positive weight.}
#'   \item{\code{npar}}{Number of estimated coefficients.}
#'   \item{\code{vcov}}{Covariance matrix of the coefficients; all \code{NA}
#'     when the Hessian is not positive definite; \code{NULL} with
#'     \code{hessian = FALSE} in \code{control}.}
#'   \item{\code{se}}{Standard errors of the coefficients; \code{NA} and
#'     \code{NULL} as for \code{vcov}.}
#'   \item{\code{convergence}}{\code{TRUE} if the optimizer reported
#'     convergence and the log-likelihood is finite. For \code{"kw"},
#'     \code{"beta"}, \code{"ekw"} and \code{"mc"} fits with the search of
#'     \sQuote{Details}, also if the derivatives of the log-likelihood
#'     confirm a maximum.}
#'   \item{\code{message}}{Message of the optimizer, followed by
#'     \code{"; maximum confirmed"} in the latter case.}
#'   \item{\code{boundary}}{\code{TRUE} if a fitted value of a modeled
#'     parameter is below \eqn{10^{-6}}; above \eqn{10^{6}} under the log link
#'     (\eqn{10^{30}} for \eqn{\beta}); or above \code{link_scale}
#'     \eqn{(1 - 10^{-6})} under a bounded link.}
#'   \item{\code{weak}}{Named logical, one value per modeled parameter:
#'     \code{TRUE} if the standard error of its linear predictor is 20 or more
#'     for some observation; \code{NA} when standard errors are not available.}
#'   \item{\code{iterations}}{Number of optimizer iterations, in the run that
#'     gave the estimates, for \code{method = "nlminb"}; \code{NA} for
#'     \code{method = "BFGS"}.}
#'   \item{\code{evaluations}}{Named integer vector with the numbers of
#'     objective function and gradient evaluations in that run
#'     (\code{function}, \code{gradient}).}
#'   \item{\code{rmse}}{Root mean squared error of the response residuals.
#'     This, \code{efron_r2} and \code{mean_absolute_error} are \code{NA}
#'     when a fitted mean is \code{NA}. With \code{weights}, the three are
#'     weighted and use the observations with positive weight.}
#'   \item{\code{efron_r2}}{Efron's pseudo R-squared, one minus the ratio of
#'     the residual to the total sum of squares of the response.}
#'   \item{\code{mean_absolute_error}}{Mean absolute response residual.}
#'   \item{\code{method}}{The optimizer, \code{"nlminb"} or \code{"BFGS"}.}
#'   \item{\code{terms}}{Named list of terms objects: \code{full}, the terms of
#'     the model frame, and one per modeled parameter for its formula part.}
#'   \item{\code{levels}}{Named list with, per modeled parameter, the levels of
#'     the factors in its formula part.}
#'   \item{\code{contrasts}}{Named list with, per modeled parameter, the
#'     contrasts of the factors in its formula part.}
#'   \item{\code{tmb_object}}{The object returned by
#'     \code{\link[TMB]{MakeADFun}}. With \code{weights}, its negative
#'     log-likelihood is that of the observations with positive weight, with
#'     the weights divided by their mean.}
#'   \item{\code{weights}}{The weights as a double vector, one per
#'     observation, if \code{weights} is supplied.}
#'   \item{\code{na.action}}{The rows removed because of missing values, if
#'     any.}
#'   \item{\code{y}}{The response, if \code{y = TRUE}.}
#'   \item{\code{model}}{The model frame, if \code{model = TRUE}.}
#'   \item{\code{x}}{Named list of design matrices, if \code{x = TRUE}.}
#' }
#'
#' The class has methods for \code{\link[=print.gkwreg]{print}},
#' \code{\link[=summary.gkwreg]{summary}}, \code{\link[=coef.gkwreg]{coef}},
#' \code{\link[=vcov.gkwreg]{vcov}}, \code{\link[=confint.gkwreg]{confint}},
#' \code{\link[=logLik.gkwreg]{logLik}}, \code{\link[=AIC.gkwreg]{AIC}},
#' \code{\link[=BIC.gkwreg]{BIC}}, \code{\link[=nobs.gkwreg]{nobs}},
#' \code{\link[=fitted.gkwreg]{fitted}}, \code{\link[=predict.gkwreg]{predict}},
#' \code{\link[=simulate.gkwreg]{simulate}},
#' \code{\link[=residuals.gkwreg]{residuals}}, \code{\link[=plot.gkwreg]{plot}},
#' \code{\link[=anova.gkwreg]{anova}}, \code{\link[=update.gkwreg]{update}},
#' \code{\link[=formula.gkwreg]{formula}}, \code{\link[=terms.gkwreg]{terms}},
#' \code{\link[=model.frame.gkwreg]{model.frame}},
#' \code{\link[=model.matrix.gkwreg]{model.matrix}},
#' \code{\link[=family.gkwreg]{family}},
#' \code{\link[=weights.gkwreg]{weights}} and
#' \code{\link[=getCall.gkwreg]{getCall}}, and for the generics
#' \code{\link[=estfun.gkwreg]{estfun}} and
#' \code{\link[=bread.gkwreg]{bread}} of package \pkg{sandwich} and
#' \code{\link[=tidy.gkwreg]{tidy}}, \code{\link[=glance.gkwreg]{glance}} and
#' \code{\link[=augment.gkwreg]{augment}} of package \pkg{generics}.
#'
#' @references
#' Carrasco, J. M. F., Ferrari, S. L. P., & Cordeiro, G. M. (2010). A new
#' generalized Kumaraswamy distribution. \emph{arXiv preprint} arXiv:1004.0911.
#'
#' Cordeiro, G. M., & de Castro, M. (2011). A new family of generalized
#' distributions. \emph{Journal of Statistical Computation and Simulation},
#' \strong{81}(7), 883--898. \doi{10.1080/00949650903530745}
#'
#' Ferrari, S. L. P., & Cribari-Neto, F. (2004). Beta regression for modelling
#' rates and proportions. \emph{Journal of Applied Statistics}, \strong{31}(7),
#' 799--815. \doi{10.1080/0266476042000214501}
#'
#' Jones, M. C. (2009). Kumaraswamy's distribution: A beta-type distribution
#' with some tractability advantages. \emph{Statistical Methodology},
#' \strong{6}(1), 70--81. \doi{10.1016/j.stamet.2008.04.001}
#'
#' Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M. (2016).
#' TMB: Automatic Differentiation and Laplace Approximation. \emph{Journal of
#' Statistical Software}, \strong{70}(5), 1--21. \doi{10.18637/jss.v070.i05}
#'
#' Kumaraswamy, P. (1980). A generalized probability density function for
#' double-bounded random processes. \emph{Journal of Hydrology},
#' \strong{46}(1-2), 79--88. \doi{10.1016/0022-1694(80)90036-0}
#'
#' Lopes, J. E., & Bonat, W. H. (2026). gkwreg: An R Package for Generalized
#' Kumaraswamy Regression Models for Bounded Data. \emph{Journal of Open Source
#' Software}, \strong{11}(117), 8991. \doi{10.21105/joss.08991}
#'
#' Zeileis, A., & Croissant, Y. (2010). Extended Model Formulas in R: Multiple
#' Parts and Multiple Responses. \emph{Journal of Statistical Software},
#' \strong{34}(1), 1--13. \doi{10.18637/jss.v034.i01}
#'
#' @seealso \code{\link{gkw_control}}, \code{\link{summary.gkwreg}},
#'   \code{\link{predict.gkwreg}}, \code{\link{residuals.gkwreg}},
#'   \code{\link{plot.gkwreg}}, \code{\link{anova.gkwreg}};
#'   \code{\link[gkwdist]{dgkw}} for the distributions.
#'
#' @examples
#' data(GasolineYield)
#'
#' # Kumaraswamy regression: alpha depends on batch and temp, beta is constant
#' fit_kw <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' summary(fit_kw)
#'
#' # Beta regression with a linear predictor for each parameter
#' fit_beta <- gkwreg(yield ~ batch + temp | temp,
#'   data = GasolineYield, family = "beta"
#' )
#' AIC(fit_kw, fit_beta)
#'
#' # A bounded link: alpha in (0, 5)
#' data(StressAnxiety)
#' fit_logit <- gkwreg(anxiety ~ stress | stress,
#'   data = StressAnxiety, family = "kw",
#'   link = list(alpha = "logit"), link_scale = list(alpha = 5)
#' )
#' coef(fit_logit)
#'
#' \donttest{
#' # Kumaraswamy-Kumaraswamy regression, compared with its nested kw model
#' data(MockJurors)
#' fit_kkw <- gkwreg(confidence ~ verdict * conflict,
#'   data = MockJurors, family = "kkw"
#' )
#' anova(update(fit_kkw, family = "kw"), fit_kkw)
#' }
#' @keywords regression models
#' @export
gkwreg <- function(formula,
                   data,
                   family = c("gkw", "bkw", "kkw", "ekw", "mc", "kw", "beta"),
                   link = NULL,
                   link_scale = NULL,
                   subset,
                   na.action,
                   weights,
                   contrasts = NULL,
                   control = gkw_control(),
                   model = TRUE,
                   x = FALSE,
                   y = TRUE) {
  # VALIDATION & SETUP
  # Store the call for the result
  call <- match.call()

  # Match family argument
  family <- match.arg(family, choices = c("gkw", "bkw", "kkw", "ekw", "mc", "kw", "beta"))

  # Validate control object
  if (!inherits(control, "gkw_control")) {
    stop(
      "'control' must be an object from gkw_control().\n",
      "  Use: control = gkw_control(...)",
      call. = FALSE
    )
  }

  # Check required packages
  if (!requireNamespace("Formula", quietly = TRUE)) {
    stop(
      "Package 'Formula' is required but not installed.\n",
      "  Install with: install.packages('Formula')",
      call. = FALSE
    )
  }

  if (!requireNamespace("TMB", quietly = TRUE)) {
    stop(
      "Package 'TMB' is required but not installed.\n",
      "  Install with: install.packages('TMB')",
      call. = FALSE
    )
  }

  method <- control$method
  silent <- control$silent

  # PARAMETERS & LINKS

  # Modeled and fixed parameters of the family
  param_info <- .get_family_param_info(family)
  param_names <- param_info$names
  fixed_params <- param_info$fixed

  # Link and link scale of every modeled parameter
  link_list <- .process_link(link, param_names)
  link_scale_list <- .process_link_scale(link_scale, link_list)

  # MODEL FRAME & DESIGN MATRICES

  formula_obj <- Formula::as.Formula(formula)
  if (length(formula_obj)[1L] != 1L) {
    stop("'formula' must have exactly one response", call. = FALSE)
  }

  # Formula part i belongs to the i-th modeled parameter of the family, so
  # there cannot be more parts than modeled parameters
  n_parts <- length(formula_obj)[2L]
  if (n_parts > length(param_names)) {
    stop("'formula' has ", n_parts, " parts but family '", family,
      "' models ", length(param_names), " parameters (",
      paste(param_names, collapse = ", "), ")",
      call. = FALSE
    )
  }

  # One model frame for all parts, so that data, subset and na.action act on
  # every variable of the model at once
  mf <- call[c(1L, match(
    c("formula", "data", "subset", "na.action", "weights"), names(call), 0L
  ))]
  mf$formula <- formula_obj
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())

  # The design matrices carry no offset, so an offset() term cannot be used
  if (!is.null(attr(attr(mf, "terms"), "offset"))) {
    stop("offset() terms are not supported in 'formula'", call. = FALSE)
  }

  if (nrow(mf) == 0L) {
    stop("No observations left after applying 'subset' and 'na.action'",
      call. = FALSE
    )
  }

  # Response in (0, 1)
  y_var <- .validate_response(stats::model.response(mf))

  # Case weights, NULL without them
  weights <- .validate_weights(stats::model.weights(mf))

  # One full-rank design matrix per modeled parameter
  model_data <- .extract_model_data(
    mf = mf,
    formula = formula_obj,
    data = if (missing(data)) NULL else data,
    param_names = param_names,
    contrasts = contrasts
  )

  # Rows with zero weight have fitted values but are left out of the fit
  positive <- if (is.null(weights)) rep(TRUE, length(y_var)) else weights > 0
  X_fit <- model_data$matrices
  y_fit <- y_var
  if (!all(positive)) {
    X_fit <- lapply(X_fit, function(X) X[positive, , drop = FALSE])
    y_fit <- y_var[positive]
    for (param in names(X_fit)) {
      .check_design(X_fit[[param]], param, positive = TRUE)
    }
  }

  # The fit uses the weights divided by their mean, so that the estimates and
  # the thresholds of the search do not depend on the scale of the weights
  weight_scale <- 1
  w_fit <- NULL
  if (!is.null(weights)) {
    weight_scale <- .gkw_weight_scale(weights)
    w_fit <- weights[positive] / weight_scale
    # Equal weights give the unweighted fit
    if (all(w_fit == 1)) w_fit <- NULL
  }

  # USER STARTING VALUES

  # One finite value per design column of a modeled parameter; parameters
  # not named start at zero
  start <- NULL
  if (!is.null(control$start)) {
    start <- lapply(model_data$matrices, function(X) rep(0, ncol(X)))
    for (param_name in names(control$start)) {
      if (!param_name %in% param_names) {
        stop("'start' names '", param_name, "', which is not a modeled ",
          "parameter of family '", family, "' (",
          paste(param_names, collapse = ", "), ")",
          call. = FALSE
        )
      }
      user_start <- control$start[[param_name]]
      expected_length <- length(start[[param_name]])
      if (!is.numeric(user_start) || length(user_start) != expected_length ||
        any(!is.finite(user_start))) {
        stop("'start$", param_name, "' must have ", expected_length,
          " finite numeric value(s)",
          call. = FALSE
        )
      }
      start[[param_name]] <- as.numeric(user_start)
    }
    start <- unlist(start, use.names = FALSE)
  }

  # OPTIMIZATION

  # Negative log-likelihood and its gradient
  obj <- .gkw_tmb_object(
    family, X_fit, y_fit, link_list, link_scale_list, silent,
    weights = w_fit
  )

  if (!silent) message("Optimizing with ", method, "...")
  fit_result <- if (is.null(start)) {
    fits <- new.env()
    fit <- .gkw_fit(
      obj, family, X_fit, y_fit, link_list, link_scale_list,
      control, fits,
      weights = w_fit
    )
    # A smaller iteration limit of the user also rules out the search
    if (control$maxit >= .gkw_search_control$maxit) {
      fit <- .gkw_finish(
        fit, obj, family, X_fit, y_fit, link_list,
        link_scale_list, control, fits,
        weights = w_fit
      )
    }
    fit
  } else {
    .gkw_optimize_retry(obj, start, control)
  }
  # Log-likelihood on the scale of the weights as given
  fit_result$loglik <- -fit_result$objective
  if (weight_scale != 1) fit_result$loglik <- weight_scale * fit_result$loglik

  # A fit without a finite log-likelihood is not a converged fit
  if (!is.finite(fit_result$loglik)) {
    fit_result$convergence <- FALSE
    fit_result$message <- "Log-likelihood is not finite"
  }

  if (!fit_result$convergence) {
    warning(
      "Optimizer did not converge: ", fit_result$message, ".\n",
      "  Estimates and inference may be unreliable.",
      call. = FALSE
    )
  }

  # COEFFICIENT NAMING

  # Format coefficient names with parameter mappings
  coef_names <- .format_coefficient_names(param_names, model_data)
  names(fit_result$coefficients) <- coef_names

  # HESSIAN & STANDARD ERRORS


  if (control$hessian) {
    if (!silent) message("Computing standard errors...")

    n_coef <- length(coef_names)

    # A failed sdreport() gives NA standard errors of the usual dimensions
    sd_result <- tryCatch(
      {
        # The Hessian of the negative log-likelihood comes from automatic
        # differentiation; sdreport() warnings are covered by the fit-status
        # warning below
        sd_report <- suppressWarnings(TMB::sdreport(obj,
          par.fixed = fit_result$coefficients,
          hessian.fixed = obj$he(fit_result$coefficients)
        ))
        # Covariance of the coefficients: the inverse Hessian, made exactly
        # symmetric. A Hessian that is not positive definite has no inverse
        # that is a covariance matrix: the result is NA.
        vcov <- as.matrix(sd_report$cov.fixed)
        # Back to the scale of the weights as given
        if (weight_scale != 1) vcov <- vcov / weight_scale
        pd_hess <- isTRUE(sd_report$pdHess) && all(is.finite(vcov))
        vcov <- if (pd_hess) (vcov + t(vcov)) / 2 else vcov * NA_real_
        list(
          se = suppressWarnings(sqrt(diag(vcov))),
          vcov = vcov,
          pd_hess = pd_hess
        )
      },
      error = function(e) {
        warning(
          "Could not compute standard errors: ", e$message, "\n",
          "  Model results are still valid for point estimates.",
          call. = FALSE
        )
        list(
          se = rep(NA_real_, n_coef),
          vcov = matrix(NA_real_, n_coef, n_coef),
          pd_hess = NA
        )
      }
    )

    fit_result$se <- sd_result$se
    fit_result$vcov <- sd_result$vcov

    # Add names
    names(fit_result$se) <- coef_names
    rownames(fit_result$vcov) <- coef_names
    colnames(fit_result$vcov) <- coef_names

    if (isFALSE(sd_result$pd_hess)) {
      warning(
        "The Hessian is not positive definite: standard errors are not ",
        "available.",
        call. = FALSE
      )
    }
  } else {
    # Hessian not requested
    fit_result$se <- NULL
    fit_result$vcov <- NULL
  }


  # PARAMETERS AND FITTED MEANS


  # Per-observation parameters at the estimates: inverse links of the linear
  # predictors, with the family-fixed parameters at their fixed values
  parameters <- .gkw_param_matrix(
    model_data$matrices, fit_result$coefficients, family,
    link_list, link_scale_list
  )
  param_matrix <- parameters$params
  parameter_vectors <- lapply(colnames(param_matrix), function(p) {
    as.vector(param_matrix[, p])
  })
  names(parameter_vectors) <- paste0(colnames(param_matrix), "Vec")

  # FIT STATUS: PARAMETERS AT THE BOUNDARY

  # Fit status on the rows used in the fit
  at_boundary <- .gkw_at_boundary(
    param_matrix[positive, param_names, drop = FALSE], link_list,
    link_scale_list
  )
  if (length(at_boundary) > 0L) {
    warning(
      "Estimates at the boundary of the parameter space (",
      paste(at_boundary, collapse = ", "), ").\n",
      "  Estimates and inference may be unreliable.",
      call. = FALSE
    )
  }

  # FIT STATUS: WEAKLY IDENTIFIED PARAMETERS

  # Largest standard error of each linear predictor; NA without a covariance
  predictor_se <- .gkw_predictor_se(X_fit, fit_result$vcov)
  weak <- predictor_se >= .gkw_weak_se
  if (any(weak, na.rm = TRUE)) {
    warning(
      "Weakly identified parameters (",
      paste(names(weak)[which(weak)], collapse = ", "),
      "): the standard error of the linear predictor is ", .gkw_weak_se,
      " or more.\n",
      "  Estimates and standard errors of these parameters are unreliable.",
      call. = FALSE
    )
  }

  # Parameter means over the observations used in the fit
  fitted_parameters <- if (is.null(weights)) {
    lapply(parameter_vectors, mean)
  } else if (is.null(w_fit)) {
    lapply(parameter_vectors, function(v) mean(v[positive]))
  } else {
    lapply(parameter_vectors, function(v) sum(w_fit * v[positive]) / sum(w_fit))
  }
  names(fitted_parameters) <- colnames(param_matrix)

  # Fitted means of the response
  fitted_values <- .gkw_moments(
    param_matrix, family,
    warn = "mean", log_params = parameters$log_params
  )$mean


  # FIT STATISTICS


  # Calculate residuals
  response_residuals <- y_var - fitted_values

  # Sample size (rows with positive weight) and parameter count
  n_obs <- sum(positive)
  npar <- length(fit_result$coefficients)

  # Information criteria
  nll <- -fit_result$loglik
  deviance <- 2.0 * nll
  aic <- deviance + 2.0 * npar
  bic <- deviance + log(n_obs) * npar

  # Degrees of freedom
  df.residual <- n_obs - npar

  # Summaries of the response residuals
  fit_stats <- if (is.null(weights)) {
    .gkw_fit_stats(y_var, fitted_values)
  } else {
    .gkw_fit_stats(y_var[positive], fitted_values[positive], w_fit)
  }


  # BUILD RESULT OBJECT


  result <- list(
    call = call,
    family = family,
    formula = formula,
    coefficients = fit_result$coefficients,
    fitted.values = as.vector(fitted_values),
    residuals = as.vector(response_residuals),
    fitted_parameters = fitted_parameters,
    parameter_vectors = parameter_vectors,
    link = link_list,
    link_scale = link_scale_list,
    param_names = param_names,
    fixed_params = fixed_params,
    loglik = fit_result$loglik,
    aic = aic,
    bic = bic,
    deviance = deviance,
    df.residual = df.residual,
    nobs = n_obs,
    npar = npar,
    vcov = fit_result$vcov,
    se = fit_result$se,
    convergence = fit_result$convergence,
    message = fit_result$message,
    boundary = length(at_boundary) > 0L,
    weak = weak,
    iterations = fit_result$iterations,
    evaluations = fit_result$evaluations,
    rmse = fit_stats$rmse,
    efron_r2 = fit_stats$efron_r2,
    mean_absolute_error = fit_stats$mean_absolute_error,
    method = method,
    terms = model_data$terms,
    levels = model_data$levels,
    contrasts = model_data$contrasts,
    tmb_object = obj
  )

  # Rows removed by na.action, which sandwich also removes from the clusters
  result$na.action <- attr(mf, "na.action")

  # Weights as given, zeros included
  if (!is.null(weights)) result$weights <- weights

  # Add optional components
  if (x) result$x <- model_data$matrices
  if (y) result$y <- y_var
  if (model) result$model <- mf

  # Set class
  class(result) <- "gkwreg"

  return(result)
}


#' Summaries of the Response Residuals
#'
#' @param y Numeric vector of responses.
#' @param fitted Numeric vector of fitted means.
#' @param weights Positive case weights of the observations, or \code{NULL}.
#' @return A list with \code{rmse}, \code{efron_r2} and
#'   \code{mean_absolute_error}, weighted when \code{weights} is given; all
#'   \code{NA} when a fitted mean is \code{NA}, and \code{efron_r2} also for a
#'   constant response.
#' @noRd
.gkw_fit_stats <- function(y, fitted, weights = NULL) {
  # A missing fitted mean leaves every summary undefined
  res <- y - fitted
  if (!is.null(weights)) {
    # Weighted means, so that integer weights give the replicated-row values
    total <- sum(weights)
    sst <- sum(weights * (y - sum(weights * y) / total)^2)
    return(list(
      rmse = sqrt(sum(weights * res^2) / total),
      efron_r2 = if (sst > 0) 1 - sum(weights * res^2) / sst else NA_real_,
      mean_absolute_error = sum(weights * abs(res)) / total
    ))
  }
  sst <- sum((y - mean(y))^2)
  list(
    rmse = sqrt(mean(res^2)),
    efron_r2 = if (sst > 0) 1 - sum(res^2) / sst else NA_real_,
    mean_absolute_error = mean(abs(res))
  )
}


# A fitted parameter below `lower` or above its `upper` value is at the
# boundary of the parameter space; under a bounded link the upper limit is
# the link scale. beta grows as y^(-alpha) and is large in regular fits with
# a large alpha, so its limit is wider.
.gkw_boundary <- list(
  lower = 1e-6,
  upper = c(alpha = 1e6, beta = 1e30, gamma = 1e6, delta = 1e6, lambda = 1e6)
)


#' Modeled Parameters at the Boundary of the Parameter Space
#'
#' @param params Matrix of fitted per-observation values, one named column
#'   per modeled parameter.
#' @param link,link_scale Named lists with the link and link scale of every
#'   modeled parameter.
#' @return Names of the parameters with a value that is not finite, below
#'   \code{.gkw_boundary$lower}, above its \code{.gkw_boundary$upper} or,
#'   under a bounded link, within a relative \code{.gkw_boundary$lower} of
#'   the link scale.
#' @noRd
.gkw_at_boundary <- function(params, link, link_scale) {
  outside <- vapply(colnames(params), function(p) {
    upper <- if (link[[p]] %in% .gkw_bounded_links) {
      link_scale[[p]] * (1 - .gkw_boundary$lower)
    } else {
      .gkw_boundary$upper[[p]]
    }
    value <- params[, p]
    !all(is.finite(value) & value >= .gkw_boundary$lower & value <= upper)
  }, logical(1))
  colnames(params)[outside]
}


# A linear predictor with a standard error of this size or more leaves the
# parameter undetermined on the scale of the link
.gkw_weak_se <- 20


#' Largest Standard Error of Each Linear Predictor
#'
#' @param X Named list with one design matrix per modeled parameter.
#' @param vcov Covariance matrix of the coefficients, ordered as the columns
#'   of the matrices in \code{X}; \code{NULL} or with \code{NA} when it is
#'   not available.
#' @return Named numeric vector with, per parameter, the maximum over the
#'   observations of sqrt(x' V x), V being the block of \code{vcov} of that
#'   parameter; \code{NA} without a covariance matrix.
#' @noRd
.gkw_predictor_se <- function(X, vcov) {
  out <- stats::setNames(rep(NA_real_, length(X)), names(X))
  if (is.null(vcov) || anyNA(vcov)) {
    return(out)
  }
  owner <- rep(names(X), vapply(X, ncol, 1L))
  for (p in names(X)) {
    V <- vcov[owner == p, owner == p, drop = FALSE]
    # diag(X V X') without forming the n x n matrix
    out[[p]] <- sqrt(max(rowSums((X[[p]] %*% V) * X[[p]])))
  }
  out
}


# Distribution parameters in the order of the compiled code
.gkw_all_params <- c("alpha", "beta", "gamma", "delta", "lambda")


#' TMB Object of a GKw Regression
#'
#' @param family Family name.
#' @param X Named list with one design matrix per modeled parameter.
#' @param y Response vector.
#' @param link,link_scale Named lists with the link and link scale of every
#'   modeled parameter.
#' @param silent Logical; passed to \code{TMB::MakeADFun}.
#' @param weights Positive case weights of the observations, or \code{NULL}
#'   for an unweighted fit.
#' @return The object returned by \code{TMB::MakeADFun}: \code{fn} is the
#'   negative log-likelihood, with row i multiplied by \code{weights[i]}, and
#'   \code{gr} its gradient, as functions of the coefficients of the modeled
#'   parameters in the order alpha, beta, gamma, delta, lambda.
#' @noRd
.gkw_tmb_object <- function(family, X, y, link, link_scale, silent = TRUE,
                            weights = NULL) {
  info <- .get_family_param_info(family)

  # Without weights the template takes its unweighted branch
  data <- list(
    y = y, link = rep(.gkw_links[["log"]], 5L), scale = rep(1, 5L),
    weighted = as.integer(!is.null(weights)),
    w = if (is.null(weights)) numeric(0) else as.double(weights)
  )
  parameters <- list()
  map <- list()

  for (k in seq_along(.gkw_all_params)) {
    p <- .gkw_all_params[k]
    coef_name <- paste0("beta", k)
    if (p %in% info$names) {
      data[[paste0("X", k)]] <- X[[p]]
      data$link[k] <- .gkw_links[[link[[p]]]]
      if (link[[p]] %in% .gkw_bounded_links) data$scale[k] <- link_scale[[p]]
      parameters[[coef_name]] <- rep(0, ncol(X[[p]]))
    } else {
      # A parameter fixed by the family is constant: log link, linear
      # predictor log(value) (-Inf for delta = 0), coefficient not estimated
      data[[paste0("X", k)]] <- matrix(1, length(y), 1L)
      parameters[[coef_name]] <- log(info$fixed[[p]])
      map[[coef_name]] <- factor(NA)
    }
  }

  TMB::MakeADFun(
    data = data, parameters = parameters, map = map, DLL = "gkwreg",
    silent = silent
  )
}


#' Closed-Form Negative Log-Likelihood of a GKw Regression
#'
#' @param family,X,y,link,link_scale,weights As in \code{.gkw_tmb_object()},
#'   whose objective, gradient and Hessian have the same values.
#' @return A function of the coefficients \code{b}, in the order of
#'   \code{.gkw_tmb_object()}, and of \code{order}: 0 for the value, 1 for
#'   the gradient as well and 2 for the Hessian as well. It returns a list with
#'   \code{value} (\code{Inf} when not finite), \code{gradient},
#'   \code{hessian} and, with \code{scores = TRUE} and a gradient,
#'   \code{scores}: the derivatives of the log-density of each row in the five
#'   linear predictors. They are computed in \code{src/likelihood.cpp}.
#' @noRd
.gkw_closed_form <- function(family, X, y, link, link_scale, weights = NULL) {
  info <- .get_family_param_info(family)
  designs <- vector("list", 5L)
  codes <- rep(.gkw_links[["log"]], 5L)
  log_scale <- fixed <- numeric(5L)

  for (k in seq_along(.gkw_all_params)) {
    p <- .gkw_all_params[k]
    if (p %in% info$names) {
      design <- X[[p]]
      storage.mode(design) <- "double"
      designs[[k]] <- design
      codes[k] <- .gkw_links[[link[[p]]]]
      if (link[[p]] %in% .gkw_bounded_links) {
        log_scale[k] <- log(link_scale[[p]])
      }
    } else {
      # -Inf for delta = 0
      fixed[k] <- log(info$fixed[[p]])
    }
  }
  y <- as.double(y)
  # NULL keeps the unweighted loop of the compiled code
  if (!is.null(weights)) weights <- as.double(weights)

  function(b, order = 2L, scores = FALSE) {
    out <- .Call(
      C_gkw_likelihood, y, weights, designs, codes, log_scale, fixed,
      as.double(b), as.integer(order), scores
    )
    names(out) <- c("value", "gradient", "hessian", "scores")
    out
  }
}


#' Minimize the Negative Log-Likelihood
#'
#' @param obj Object from \code{.gkw_tmb_object()}.
#' @param start Starting coefficient vector.
#' @param control An object of class \code{"gkw_control"}.
#' @return A list with \code{coefficients}, \code{objective} (the minimized
#'   negative log-likelihood), \code{convergence} (logical), \code{message},
#'   \code{iterations} and \code{evaluations}.
#' @noRd
.gkw_optimize <- function(obj, start, control) {
  # A step into a region where the objective is not finite is rejected by
  # the optimizer; its warnings are covered by the fit-status warnings
  if (control$method == "nlminb") {
    opt <- tryCatch(
      suppressWarnings(stats::nlminb(
        start = start,
        objective = obj$fn,
        gradient = obj$gr,
        control = .optimizer_control(control)
      )),
      error = function(e) {
        stop("Optimization with nlminb failed: ", e$message, call. = FALSE)
      }
    )

    list(
      coefficients = opt$par,
      objective = opt$objective,
      convergence = (opt$convergence == 0),
      message = opt$message,
      iterations = opt$iterations,
      evaluations = opt$evaluations
    )
  } else {
    opt <- tryCatch(
      suppressWarnings(stats::optim(
        par = start,
        fn = obj$fn,
        gr = obj$gr,
        method = control$method,
        control = .optimizer_control(control)
      )),
      error = function(e) {
        stop("Optimization with optim (", control$method, ") failed: ",
          e$message,
          call. = FALSE
        )
      }
    )

    # optim() counts evaluations, not iterations
    list(
      coefficients = opt$par,
      objective = opt$value,
      convergence = (opt$convergence == 0),
      message = if (opt$convergence == 0) {
        "Successful convergence"
      } else if (opt$convergence == 1) {
        "iteration limit reached without convergence"
      } else {
        paste0("Optimization failed (code ", opt$convergence, ")")
      },
      iterations = NA_integer_,
      evaluations = opt$counts
    )
  }
}


# Families nested in gkw, kkw and bkw whose estimates are starting points
.gkw_nested <- list(
  kkw = c("kw", "ekw"),
  bkw = c("kw", "beta"),
  gkw = c("kkw", "bkw")
)

# Nested families whose fits bound the log-likelihood of each family from below.
# A family nested in one of them, such as kw in ekw for kkw, is not repeated.
.gkw_order <- list(
  ekw = "kw", mc = "beta", kkw = "ekw", bkw = c("kw", "beta"),
  gkw = c("kkw", "bkw", "mc")
)

# delta = 0 (kw, ekw) is the limit of the families with delta > 0; an
# estimate with delta = 0 enters the larger family at this value
.gkw_delta_start <- 0.01

# So close to the limit that the log-likelihood at the start is that of the
# nested fit up to `.gkw_lrt_tol`; a smaller value costs standard errors, as
# the log-likelihood is then flat in delta
.gkw_delta_limit <- 1e-8

# Fields of the TMB object that depend on the points it was evaluated at
.gkw_tmb_state <- c("last.par", "last.par.best", "value.best")

# Values of delta at the starting points that differ from zero only in delta
.gkw_delta_values <- c(1, exp(2))

# A nested estimate with delta below this value, where the log-likelihood is
# nearly flat in delta, is also a starting point with delta moved to 1
.gkw_delta_small <- 1e-3


#' Coefficients That Make a Parameter Constant
#'
#' @param X Design matrix of the parameter.
#' @param eta Value of the linear predictor.
#' @return Coefficient vector b with X b = eta, or \code{NULL} when
#'   \code{eta} is not finite or the columns of \code{X} do not span the
#'   constant.
#' @noRd
.gkw_constant <- function(X, eta) {
  if (!is.finite(eta)) {
    return(NULL)
  }
  target <- rep(eta, nrow(X))
  b <- unname(qr.coef(qr(X), target))
  if (anyNA(b) || max(abs(drop(X %*% b) - target)) > 1e-8 * max(1, abs(eta))) {
    return(NULL)
  }
  b
}


# Limits of the closed-form search. A solution is a regular maximum if, with
# orthonormal covariates, the smallest eigenvalue of the Hessian is above
# `eigenvalue`, the gain expected from one more Newton step is below `gain` and
# the standard error of every linear predictor is below `.gkw_weak_se`.
# It replaces the fit if its log-likelihood is higher by more than `margin`.
.gkw_search_control <- list(
  maxit = 150L, eigenvalue = 1e-6, gain = 1e-6, margin = 0.01
)


#' Is a Point a Regular Maximum of the Log-Likelihood?
#'
#' @param nll Function from \code{.gkw_closed_form()} for the designs \code{Z}.
#' @param Z Designs from \code{.gkw_orthonormal()}.
#' @param b Coefficients.
#' @return \code{TRUE} if \code{b} meets \code{.gkw_search_control}. At a limit
#'   of the parameter space the log-likelihood is flat and the result is
#'   \code{FALSE}.
#' @noRd
.gkw_is_regular <- function(nll, Z, b) {
  at <- nll(b, 2L)
  if (!all(is.finite(unlist(at)))) {
    return(FALSE)
  }
  eig <- eigen(at$hessian, symmetric = TRUE)
  if (min(eig$values) <= .gkw_search_control$eigenvalue) {
    return(FALSE)
  }
  step <- drop(crossprod(eig$vectors, at$gradient))
  if (sum(step^2 / eig$values) / 2 >= .gkw_search_control$gain) {
    return(FALSE)
  }
  # Next to a limit of the parameter space a small gain can still go with a
  # long step; the standard errors of the linear predictors bound the step
  covariance <- eig$vectors %*% (t(eig$vectors) / eig$values)
  isTRUE(max(.gkw_predictor_se(Z, covariance)) < .gkw_weak_se)
}


#' Orthonormal Columns of the Design Matrices
#'
#' @param X List of design matrices of full column rank.
#' @param weights Positive case weights with mean 1, or \code{NULL}.
#' @return List with \code{Z}, the designs with orthogonal columns of mean
#'   square 1 and the same column spaces, and the functions \code{to_z} and
#'   \code{to_x}, which turn coefficients of \code{X} into coefficients of
#'   \code{Z} and back. With weights, orthogonality and mean square are those
#'   of the weighted inner product.
#' @noRd
.gkw_orthonormal <- function(X, weights = NULL) {
  root <- if (!is.null(weights)) sqrt(weights)
  decomposition <- lapply(X, function(x) qr(if (is.null(root)) x else root * x))
  n <- nrow(X[[1L]])
  size <- vapply(X, ncol, 1L)
  if (any(vapply(decomposition, function(d) d$rank, 1L) < size)) {
    stop("a design matrix is numerically rank deficient")
  }
  Z <- if (is.null(root)) {
    lapply(decomposition, function(d) qr.Q(d) * sqrt(n))
  } else {
    # Z = X R^-1 sqrt(n), so that Z' W Z = n I
    lapply(names(X), function(p) {
      R <- qr.R(decomposition[[p]])
      t(backsolve(R, t(X[[p]]), transpose = TRUE)) * sqrt(n)
    })
  }
  names(Z) <- names(X)
  owner <- rep(names(X), size)
  # X b = Z u with u = R b / sqrt(n)
  to_z <- function(b) {
    unlist(lapply(names(X), function(p) {
      drop(qr.R(decomposition[[p]]) %*% b[owner == p]) / sqrt(n)
    }), use.names = FALSE)
  }
  to_x <- function(u) {
    unlist(lapply(names(X), function(p) {
      backsolve(qr.R(decomposition[[p]]), u[owner == p]) * sqrt(n)
    }), use.names = FALSE)
  }
  list(Z = Z, to_z = to_z, to_x = to_x)
}


#' Closed-Form Search for the Maxima of the Log-Likelihood
#'
#' Newton iterations with \code{nlminb} on \code{.gkw_closed_form()} from zero;
#' from \code{.gkw_unit_start()} with bounded links; from the models with the
#' covariates of one parameter only, each started at the constant model; and,
#' for ekw and mc, from the best kw and beta solutions at lambda = 1.
#'
#' @param family,y,link,link_scale As in \code{.gkw_tmb_object()}; kw, beta, ekw
#'   or mc.
#' @param Z Designs from \code{.gkw_orthonormal()}.
#' @param maxit Maximum number of iterations of each run.
#' @param weights Case weights, as in \code{.gkw_tmb_object()}.
#' @return List of solutions in increasing order of the objective, each with
#'   \code{par}, \code{objective} and \code{regular}.
#' @noRd
.gkw_search <- function(family, Z, y, link, link_scale, maxit,
                        weights = NULL) {
  # Newton iterations for the designs `D`; NULL if there is no finite solution
  minimize <- function(D, start) {
    if (is.null(start)) {
      return(NULL)
    }
    nll <- .gkw_closed_form(family, D, y, link, link_scale, weights)
    opt <- tryCatch(
      suppressWarnings(stats::nlminb(
        start,
        objective = function(b) nll(b, 0L)$value,
        gradient = function(b) nll(b, 1L)$gradient,
        hessian = function(b) nll(b, 2L)$hessian,
        control = list(iter.max = maxit, eval.max = 2L * maxit)
      )),
      error = function(e) NULL
    )
    if (is.null(opt) || !is.finite(opt$objective)) {
      return(NULL)
    }
    list(
      par = opt$par, objective = opt$objective,
      regular = .gkw_is_regular(nll, D, opt$par)
    )
  }
  # Coefficients of `from` written for the designs `to`, which are equal or
  # replace an intercept by a full design; NULL if the constant is not there
  expand <- function(b, from, to) {
    owner <- rep(names(from), vapply(from, ncol, 1L))
    b <- lapply(names(to), function(p) {
      if (identical(from[[p]], to[[p]])) {
        b[owner == p]
      } else {
        .gkw_constant(to[[p]], b[owner == p])
      }
    })
    if (any(vapply(b, is.null, NA))) NULL else unlist(b)
  }

  bounded <- names(Z)[unlist(link[names(Z)]) != "log"]
  solutions <- list(minimize(Z, numeric(sum(vapply(Z, ncol, 1L)))))
  if (length(bounded) > 0L) {
    solutions <- c(solutions, list(
      minimize(Z, .gkw_unit_start(Z, link, link_scale, bounded))
    ))
  }

  # Covariates of one parameter at a time
  varying <- names(Z)[vapply(Z, ncol, 1L) > 1L]
  constant <- lapply(Z, function(z) matrix(1, nrow(z), 1L))
  base <- if (length(varying) > 0L) {
    minimize(constant, .gkw_unit_start(constant, link, link_scale, bounded))
  }
  if (!is.null(base)) {
    for (p in varying) {
      partial <- constant
      partial[[p]] <- Z[[p]]
      run <- minimize(partial, expand(base$par, constant, partial))
      if (!is.null(run)) {
        solutions <- c(solutions, list(
          minimize(Z, expand(run$par, partial, Z))
        ))
      }
    }
  }

  # The nested family without lambda
  nested <- switch(family, ekw = "kw", mc = "beta")
  if (!is.null(nested)) {
    shared <- .get_family_param_info(nested)$names
    inner <- .gkw_search(
      nested, Z[shared], y, link[shared], link_scale[shared], maxit, weights
    )
    lambda <- .gkw_constant(
      Z$lambda, .link_fun(1, link$lambda, link_scale$lambda)
    )
    if (length(inner) > 0L && !is.null(lambda)) {
      solutions <- c(solutions, list(
        minimize(Z, c(inner[[1L]]$par, lambda))
      ))
    }
  }

  solutions <- solutions[!vapply(solutions, is.null, NA)]
  solutions[order(vapply(solutions, function(s) s$objective, 0))]
}


#' Replace a Fit by a Better Regular Maximum
#'
#' The closed-form search only gives the starting point: the estimates come
#' from the TMB objective and the optimizer of \code{control}.
#'
#' @param fit Result of \code{.gkw_fit()} for kw, beta, ekw or mc.
#' @param obj,family,X,y,link,link_scale,control,weights As in
#'   \code{.gkw_fit()}.
#' @return \code{fit}, or the fit from the best regular maximum of
#'   \code{.gkw_search()} if it ends at a regular maximum with a
#'   log-likelihood higher by more than the margin of
#'   \code{.gkw_search_control} and no standard errors are lost.
#'   \code{convergence} is also \code{TRUE} at a regular maximum where the
#'   optimizer does not report it.
#' @noRd
.gkw_improve <- function(fit, obj, family, X, y, link, link_scale, control,
                         weights = NULL) {
  # Any failure of the search leaves the fit as it is
  tryCatch(
    {
      design <- .gkw_orthonormal(X, weights)
      solutions <- .gkw_search(
        family, design$Z, y, link, link_scale, .gkw_search_control$maxit,
        weights
      )
      regular <- vapply(solutions, function(s) s$regular, NA)
      best <- if (any(regular)) solutions[[which(regular)[1L]]]
      better <- function(objective) {
        is.finite(objective) && (!is.finite(fit$objective) ||
          objective < fit$objective - .gkw_search_control$margin)
      }
      nll <- .gkw_closed_form(family, design$Z, y, link, link_scale, weights)
      is_maximum <- function(run) {
        is.finite(run$objective) &&
          .gkw_is_regular(nll, design$Z, design$to_z(run$coefficients))
      }
      # Can the TMB Hessian be inverted to a covariance matrix?
      has_se <- function(run) {
        tryCatch(
          {
            hessian <- obj$he(run$coefficients)
            variance <- diag(solve(hessian))
            is.matrix(chol(hessian)) && all(is.finite(variance) & variance > 0)
          },
          error = function(e) FALSE
        )
      }
      if (!is.null(best) && better(best$objective)) {
        # The state of the TMB object belongs to the fit that is returned
        state <- mget(.gkw_tmb_state, obj$env)
        accepted <- FALSE
        on.exit(if (!accepted) list2env(state, obj$env), add = TRUE)
        again <- .gkw_optimize(obj, design$to_x(best$par), control)
        if (better(again$objective) && is_maximum(again) &&
          (has_se(again) || !has_se(fit))) {
          fit <- again
          accepted <- TRUE
        }
      }
      if (!fit$convergence && is_maximum(fit)) {
        fit$convergence <- TRUE
        fit$message <- paste0(fit$message, "; maximum confirmed")
      }
      fit
    },
    error = function(e) fit
  )
}


#' Run the Optimizer, and Again after an Error
#'
#' The gradient of the TMB objective can be \code{NaN} where the objective is
#' finite, for example when delta underflows, and \code{nlminb} then stops with
#' an error. \code{.gkw_optimize_guarded()} gives the objective as \code{Inf}
#' at such points, so the optimizer rejects the step;
#' \code{.gkw_optimize_retry()} uses it only after an error.
#'
#' @param obj,start,control As in \code{.gkw_optimize()}.
#' @return The result of \code{.gkw_optimize()}.
#' @noRd
.gkw_optimize_retry <- function(obj, start, control) {
  state <- mget(.gkw_tmb_state, obj$env)
  tryCatch(
    .gkw_optimize(obj, start, control),
    error = function(e) {
      # The run that failed may have visited a point that is now rejected
      list2env(state, obj$env)
      .gkw_optimize_guarded(obj, start, control)
    }
  )
}

.gkw_optimize_guarded <- function(obj, start, control) {
  guarded <- list(
    fn = function(b) {
      state <- mget(.gkw_tmb_state, obj$env)
      value <- obj$fn(b)
      if (is.finite(value) && !all(is.finite(obj$gr(b)))) {
        # A rejected point is not the best point of the TMB object
        list2env(state, obj$env)
        value <- Inf
      }
      value
    },
    gr = obj$gr
  )
  .gkw_optimize(guarded, start, control)
}


#' Finish a Fit from the Default Starting Points
#'
#' Applies \code{.gkw_improve()} to kw, beta, ekw and mc fits, and then
#' \code{.gkw_raise()} with the finished fit of each nested family in
#' \code{.gkw_order}.
#'
#' @param fit Result of \code{.gkw_fit()}.
#' @param obj,family,X,y,link,link_scale,control As in \code{.gkw_fit()}.
#' @param fits Environment with the results of \code{.gkw_fit()} by family.
#' @param final Environment with the finished fits by family, so that each
#'   family is finished once. It is separate from \code{fits}, which holds the
#'   starting points of \code{.gkw_fit()}.
#' @param weights Case weights, as in \code{.gkw_fit()}.
#' @return \code{fit}, or a fit with a higher log-likelihood.
#' @noRd
.gkw_finish <- function(fit, obj, family, X, y, link, link_scale, control,
                        fits = new.env(), final = new.env(), weights = NULL) {
  if (is.null(.gkw_nested[[family]])) {
    fit <- .gkw_improve(
      fit, obj, family, X, y, link, link_scale, control, weights
    )
  }
  for (nested in .gkw_order[[family]]) {
    # A failure in a nested family leaves the fit as it is
    fit <- tryCatch(
      {
        if (is.null(final[[nested]])) {
          # This value stays if the nested fit fails
          final[[nested]] <- list(objective = NA_real_)
          shared <- .get_family_param_info(nested)$names
          nested_obj <- .gkw_tmb_object(
            nested, X[shared], y, link[shared], link_scale[shared],
            weights = weights
          )
          if (is.null(fits[[nested]])) {
            fits[[nested]] <- .gkw_fit(
              nested_obj, nested, X[shared], y, link[shared],
              link_scale[shared], control, fits,
              weights = weights
            )
          }
          final[[nested]] <- .gkw_finish(
            fits[[nested]], nested_obj, nested, X[shared], y, link[shared],
            link_scale[shared], control, fits, final,
            weights = weights
          )
        }
        .gkw_raise(
          fit, obj, nested, X, y, link, link_scale, control, final,
          weights = weights
        )
      },
      error = function(e) fit
    )
  }
  fit
}


#' Raise a Fit That Is below the Fit of a Nested Family
#'
#' A nested fit with a higher log-likelihood shows that \code{fit} is not the
#' maximum, so the optimizer starts again from the nested estimate and the
#' solution with the higher log-likelihood is kept, with or without standard
#' errors.
#'
#' @param fit,obj,X,y,link,link_scale,control As in \code{.gkw_finish()}.
#' @param nested Name of the nested family.
#' @param final Environment with the finished fit of \code{nested}.
#' @param weights Case weights, as in \code{.gkw_fit()}.
#' @return \code{fit}, or the fit from the nested estimate.
#' @noRd
.gkw_raise <- function(fit, obj, nested, X, y, link, link_scale, control,
                       final, weights = NULL) {
  bound <- final[[nested]]$objective
  is_below <- function() {
    is.finite(bound) &&
      (!is.finite(fit$objective) || fit$objective > bound + .gkw_lrt_tol)
  }

  # The state of the TMB object belongs to the fit that is returned
  state <- mget(.gkw_tmb_state, obj$env)
  on.exit(list2env(state, obj$env))
  for (delta in c(.gkw_delta_start, .gkw_delta_limit)) {
    if (!is_below()) break
    start <- .gkw_nested_start(
      nested, X, y, link, link_scale, control, final, delta,
      weights = weights
    )
    run <- tryCatch(
      .gkw_optimize_retry(obj, start, control),
      error = function(e) list(objective = NA_real_)
    )
    if (is.finite(run$objective) &&
      (!is.finite(fit$objective) || run$objective < fit$objective)) {
      fit <- run
      state <- mget(.gkw_tmb_state, obj$env)
    }
  }
  fit
}


#' Fit a GKw Regression from the Default Starting Points
#'
#' Families without nested families in \code{.gkw_nested} are minimized from
#' zero and, with bounded links, from \code{.gkw_unit_start()} and
#' \code{.gkw_log_start()}. For gkw, kkw and bkw the negative log-likelihood is
#' minimized from zero and from \code{.gkw_unit_start()}, from both with delta
#' constant at each value of \code{.gkw_delta_values} that its link and design
#' can represent, from the estimate of each nested family written in the
#' coefficients of \code{family} and, for a nested estimate with delta below
#' \code{.gkw_delta_small}, from the same point with delta constant at 1. The
#' solution with the smallest objective is returned. If every run fails,
#' \code{.gkw_optimize_guarded()} starts from zero.
#'
#' @param obj Object from \code{.gkw_tmb_object()} for \code{family}.
#' @param family,X,y,link,link_scale As in \code{.gkw_tmb_object()}.
#' @param control An object of class \code{"gkw_control"}.
#' @param fits Environment holding the fits of nested families by name, so
#'   that each family is fitted once.
#' @param weights Positive case weights of the observations, the same as
#'   those of \code{obj}, or \code{NULL}.
#' @return The result of \code{.gkw_optimize()} with the smallest objective.
#' @noRd
.gkw_fit <- function(obj, family, X, y, link, link_scale, control,
                     fits = new.env(), weights = NULL) {
  bounded <- names(X)[unlist(link[names(X)]) != "log"]
  if (is.null(.gkw_nested[[family]]) && length(bounded) == 0L) {
    return(.gkw_optimize_retry(obj, obj$par, control))
  }

  best <- NULL
  # Minimize from `start` and keep the solution with the smallest objective;
  # a start that is NULL or already used, or a run that fails, is skipped
  used <- list()
  try_start <- function(start) {
    if (is.null(start)) {
      return(invisible())
    }
    key <- round(start, 8)
    if (any(vapply(used, identical, logical(1), key))) {
      return(invisible())
    }
    used[[length(used) + 1L]] <<- key
    run <- tryCatch(
      .gkw_optimize(obj, start, control),
      error = function(e) NULL
    )
    if (!is.null(run) && (is.null(best) || !is.finite(best$objective) ||
      isTRUE(run$objective < best$objective))) {
      best <<- run
    }
  }

  owner <- rep(names(X), vapply(X, ncol, 1L))
  # `start` with delta constant at `value`
  with_delta <- function(start, value) {
    b <- .gkw_constant(X$delta, .link_fun(value, link$delta, link_scale$delta))
    if (is.null(b)) {
      return(NULL)
    }
    start[owner == "delta"] <- b
    start
  }

  # Both points are the same without bounded links
  zero <- unname(obj$par)
  unit <- .gkw_unit_start(X, link, link_scale, bounded)
  try_start(zero)
  try_start(unit)

  if (is.null(.gkw_nested[[family]])) {
    try_start(tryCatch(
      .gkw_log_start(
        family, X, y, link, link_scale, bounded, control,
        weights = weights
      ),
      error = function(e) NULL
    ))
    if (is.null(best)) best <- .gkw_optimize_guarded(obj, zero, control)
    return(best)
  }

  for (value in .gkw_delta_values) {
    try_start(with_delta(zero, value))
    try_start(with_delta(unit, value))
  }

  for (nested in .gkw_nested[[family]]) {
    # A nested fit that fails, or whose fixed values are outside the range
    # of a link, gives no starting point
    start <- tryCatch(
      .gkw_nested_start(
        nested, X, y, link, link_scale, control, fits,
        weights = weights
      ),
      error = function(e) NULL
    )
    if (is.null(start)) next
    try_start(start)
    delta <- .inv_link(
      drop(X$delta %*% start[owner == "delta"]), link$delta, link_scale$delta
    )
    if (all(delta < .gkw_delta_small)) try_start(with_delta(start, 1))
  }

  if (is.null(best)) best <- .gkw_optimize_guarded(obj, zero, control)
  best
}


#' Starting Point with the Bounded Parameters at 1
#'
#' Zero under a bounded link is the middle of the range, far from usual
#' parameter values when the bound is large.
#'
#' @param X,link,link_scale Design matrices, links and link scales.
#' @param bounded Names of the parameters with a bounded link.
#' @return Coefficient vector: zero for the parameters with the log link, whose
#'   value is then 1, and for a bounded parameter that cannot be constant at 1.
#' @noRd
.gkw_unit_start <- function(X, link, link_scale, bounded) {
  unlist(lapply(names(X), function(p) {
    b <- if (p %in% bounded) {
      .gkw_constant(X[[p]], .link_fun(1, link[[p]], link_scale[[p]]))
    }
    if (is.null(b)) rep(0, ncol(X[[p]])) else b
  }), use.names = FALSE)
}


# Range of a bounded parameter, as a fraction of its bound, to which the
# estimates under the log link are moved before they are used as a start
.gkw_bound_range <- c(1e-6, 0.9)


#' Starting Point from the Estimates under the Log Link
#'
#' @param family,X,y,link,link_scale,control As in \code{.gkw_fit()}.
#' @param bounded Names of the parameters with a bounded link.
#' @param weights Case weights, as in \code{.gkw_fit()}.
#' @return Coefficient vector: the estimates under the log link and, for each
#'   bounded parameter, the least-squares coefficients (weighted with
#'   \code{weights}) of its fitted values on the scale of the link.
#'   \code{NULL} when that fit is not finite.
#' @noRd
.gkw_log_start <- function(family, X, y, link, link_scale, bounded, control,
                           weights = NULL) {
  log_link <- lapply(link, function(l) "log")
  log_obj <- .gkw_tmb_object(
    family, X, y, log_link, link_scale,
    weights = weights
  )
  fit <- .gkw_optimize(log_obj, log_obj$par, control)
  if (!is.finite(fit$objective)) {
    return(NULL)
  }
  owner <- rep(names(X), vapply(X, ncol, 1L))

  start <- unlist(lapply(names(X), function(p) {
    b <- unname(fit$coefficients[owner == p])
    if (!p %in% bounded) {
      return(b)
    }
    limits <- .gkw_bound_range * link_scale[[p]]
    theta <- pmin(pmax(exp(drop(X[[p]] %*% b)), limits[1]), limits[2])
    target <- .link_fun(theta, link[[p]], link_scale[[p]])
    if (is.null(weights)) {
      return(unname(qr.coef(qr(X[[p]]), target)))
    }
    root <- sqrt(weights)
    unname(qr.coef(qr(root * X[[p]]), root * target))
  }), use.names = FALSE)
  if (all(is.finite(start))) start else NULL
}


#' Estimate of a Nested Family in the Coefficients of a Larger One
#'
#' @param nested Name of the nested family.
#' @param X,y,link,link_scale Design matrices, response, links and link
#'   scales of the larger family.
#' @param control An object of class \code{"gkw_control"}.
#' @param fits Environment holding the fits of nested families by name.
#' @param delta Value of delta for a nested family with delta = 0.
#' @param weights Case weights, as in \code{.gkw_fit()}.
#' @return Coefficient vector of the larger family: the nested estimate for
#'   the shared parameters and, for each other parameter, the coefficients
#'   that make it constant at the value the nested family fixes.
#' @noRd
.gkw_nested_start <- function(nested, X, y, link, link_scale, control, fits,
                              delta = .gkw_delta_start, weights = NULL) {
  info <- .get_family_param_info(nested)
  shared <- info$names

  if (is.null(fits[[nested]])) {
    nested_obj <- .gkw_tmb_object(
      nested, X[shared], y, link[shared], link_scale[shared],
      weights = weights
    )
    fits[[nested]] <- .gkw_fit(
      nested_obj, nested, X[shared], y, link[shared], link_scale[shared],
      control, fits,
      weights = weights
    )
  }
  estimate <- fits[[nested]]$coefficients
  owner <- rep(shared, vapply(X[shared], ncol, 1L))

  unlist(lapply(names(X), function(p) {
    if (p %in% shared) {
      return(unname(estimate[owner == p]))
    }
    value <- info$fixed[[p]]
    if (value == 0) value <- delta
    b <- .gkw_constant(X[[p]], .link_fun(value, link[[p]], link_scale[[p]]))
    if (is.null(b)) {
      stop("the fixed value is not a point of the larger family")
    }
    b
  }), use.names = FALSE)
}
