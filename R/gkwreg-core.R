#' Fit Generalized Kumaraswamy Regression Models
#'
#' @description
#' Fits regression models using the Generalized Kumaraswamy (GKw) family of
#' distributions for modeling response variables strictly bounded in the interval
#' (0, 1). The function provides a unified interface for fitting seven nested
#' submodels of the GKw family, allowing flexible modeling of proportions, rates,
#' and other bounded continuous outcomes through regression on distributional
#' parameters.
#'
#' Maximum Likelihood Estimation is performed via automatic differentiation using
#' the TMB (Template Model Builder) package, ensuring computational efficiency and
#' numerical accuracy. The interface follows standard R regression modeling
#' conventions similar to \code{\link[stats]{lm}}, \code{\link[stats]{glm}}, and
#' \code{\link[betareg]{betareg}}, making it immediately familiar to R users.
#'
#' @param formula An object of class \code{\link[Formula]{Formula}} (or one that
#'   can be coerced to that class) with one response and up to one right-hand
#'   side part per modeled parameter, separated by \code{|}:
#'
#'   \code{y ~ part_1 | part_2 | ...}
#'
#'   Part \eqn{i} is the linear predictor of the \eqn{i}-th modeled parameter of
#'   \code{family}, in the order listed under \code{family} (for example
#'   \eqn{\alpha, \beta} for \code{"kw"} and \eqn{\gamma, \delta} for
#'   \code{"beta"}). Omitted trailing parts are intercept-only, so
#'   \code{y ~ x} models only the first parameter with \code{x}. More parts
#'   than modeled parameters are an error. \code{offset()} terms are not
#'   supported and are an error. The response must lie in the open interval
#'   (0, 1) and may be an expression such as \code{I(a / b)}. See Details.
#'
#' @param data An optional data frame with the variables of \code{formula}.
#'   Variables not found in \code{data} are taken from the environment of
#'   \code{formula}.
#'
#' @param family A character string specifying the distribution family from the
#'   Generalized Kumaraswamy hierarchy. Must be one of:
#'   \describe{
#'     \item{\code{"gkw"}}{Generalized Kumaraswamy (default). Five parameters:
#'       \eqn{\alpha, \beta, \gamma, \delta, \lambda}. Most flexible, suitable
#'       when data show complex behavior not captured by simpler families.}
#'     \item{\code{"bkw"}}{Beta-Kumaraswamy. Four parameters:
#'       \eqn{\alpha, \beta, \gamma, \delta} (fixes \eqn{\lambda = 1}).
#'       Combines Beta and Kumaraswamy flexibility.}
#'     \item{\code{"kkw"}}{Kumaraswamy-Kumaraswamy. Four parameters:
#'       \eqn{\alpha, \beta, \delta, \lambda} (fixes \eqn{\gamma = 1}).
#'       Alternative four-parameter generalization.}
#'     \item{\code{"ekw"}}{Exponentiated Kumaraswamy. Three parameters:
#'       \eqn{\alpha, \beta, \lambda} (fixes \eqn{\gamma = 1, \delta = 0}).
#'       Adds flexibility to standard Kumaraswamy.}
#'     \item{\code{"mc"}}{McDonald (Beta Power). Three parameters:
#'       \eqn{\gamma, \delta, \lambda} (fixes \eqn{\alpha = 1, \beta = 1}).
#'       Generalization of Beta distribution.}
#'     \item{\code{"kw"}}{Kumaraswamy. Two parameters: \eqn{\alpha, \beta}
#'       (fixes \eqn{\gamma = 1, \delta = 0, \lambda = 1}). Computationally
#'       efficient alternative to Beta with closed-form CDF.}
#'     \item{\code{"beta"}}{Beta distribution. Two parameters: \eqn{\gamma, \delta}
#'       (fixes \eqn{\alpha = 1, \beta = 1, \lambda = 1}). Standard choice for
#'       proportions and rates; the Beta distribution with
#'       shape1 = \eqn{\gamma} and shape2 = \eqn{\delta + 1}.}
#'   }
#'   See Details for guidance on family selection.
#'
#' @param link Link function(s) of the modeled parameters, all of which are
#'   positive. Either \code{NULL} (default), one link name for every modeled
#'   parameter (\code{link = "log"}), or a named list for some of them, such
#'   as \code{link = list(delta = "logit")}; parameters not named keep the
#'   default. The default is \code{"log"} for \eqn{\alpha}, \eqn{\beta},
#'   \eqn{\gamma}, \eqn{\delta} and \eqn{\lambda}.
#'
#'   With linear predictor \eqn{\eta} and upper bound \eqn{s}
#'   (\code{link_scale}), the parameter \eqn{\theta} is:
#'   \tabular{lll}{
#'     \strong{Link} \tab \strong{Parameter} \tab \strong{Range} \cr
#'     \code{"log"} \tab \eqn{\theta = \exp(\eta)} \tab \eqn{(0, \infty)} \cr
#'     \code{"logit"} \tab \eqn{\theta = s / (1 + \exp(-\eta))} \tab
#'       \eqn{(0, s)} \cr
#'     \code{"probit"} \tab \eqn{\theta = s \, \Phi(\eta)} \tab
#'       \eqn{(0, s)} \cr
#'     \code{"cauchy"} \tab \eqn{\theta = s \, (1/2 + \arctan(\eta) / \pi)}
#'       \tab \eqn{(0, s)} \cr
#'     \code{"cloglog"} \tab \eqn{\theta = s \, (1 - \exp(-\exp(\eta)))} \tab
#'       \eqn{(0, s)}
#'   }
#'   Any other link name is an error.
#'
#' @param link_scale Upper bound \eqn{s} of a parameter with a bounded link
#'   (\code{"logit"}, \code{"probit"}, \code{"cauchy"}, \code{"cloglog"}),
#'   which then lies in (0, \code{link_scale}); the default is 10. Either a
#'   single positive number for all parameters with a bounded link or a named
#'   list such as \code{link_scale = list(delta = 20)}; parameters not named
#'   keep the default. The \code{"log"} link has no scale: naming a parameter
#'   with the log link, or giving a single number when no parameter has a
#'   bounded link, is an error, and the stored scale of a parameter with the
#'   log link is \code{NA}.
#'
#' @param subset An optional expression, evaluated in \code{data}, that selects
#'   the observations used in the fit (e.g., \code{subset = x1 > 0}).
#'
#' @param na.action A function that handles missing values in the variables of
#'   any formula part; the default is \code{getOption("na.action")}, usually
#'   \code{\link[stats]{na.omit}}, which drops every row with a missing value.
#'   \code{\link[stats]{na.fail}} stops with an error.
#'   \code{\link[stats]{na.exclude}} drops the same rows as \code{na.omit};
#'   fitted values and residuals are not padded with \code{NA}.
#'
#' @param contrasts Optional list specifying contrasts for factor variables in the
#'   model. Format: named list where names are factor variable names and values are
#'   contrast specifications. See \code{\link[stats]{contrasts}} and the
#'   \code{contrasts.arg} argument of \code{\link[stats]{model.matrix}}.
#'
#' @param control An object from \code{\link{gkw_control}} with the optimizer
#'   (\code{method}), the starting values (\code{start}), the iteration limit
#'   and tolerance (\code{maxit}, \code{reltol}), the Hessian computation
#'   (\code{hessian}) and the verbosity (\code{silent}, \code{trace}).
#'   Default \code{gkw_control()}.
#'
#' @param model Logical. If \code{TRUE} (default), the model frame (the response
#'   and the variables of all formula parts, for the observations used in the
#'   fit) is returned as component \code{model} of the result. Set to
#'   \code{FALSE} to reduce object size; in-sample linear predictors
#'   (\code{predict(type = "link")} and their \code{plot()} panel) then
#'   require \code{x = TRUE}.
#'
#' @param x Logical. If \code{TRUE}, the list of model matrices (one for each
#'   modeled parameter) is returned as component \code{x}. Default \code{FALSE}.
#'   Set to \code{TRUE} if you need direct access to design matrices for custom
#'   calculations.
#'
#' @param y Logical. If \code{TRUE} (default), the response vector (after processing
#'   by \code{na.action} and \code{subset}) is returned as component \code{y}.
#'   Useful for residual calculations and diagnostics.
#'
#' @return
#' An object of class \code{"gkwreg"}, which is a list containing the following
#' components. Standard S3 methods are available for this class (see Methods section).
#'
#' \strong{Model Specification:}
#' \describe{
#'   \item{\code{call}}{The matched function call}
#'   \item{\code{formula}}{The \code{formula} argument as passed in the call}
#'   \item{\code{family}}{Character string: distribution family used}
#'   \item{\code{link}}{Named list: link function of every modeled parameter
#'     of the family, in the order of \code{param_names}}
#'   \item{\code{link_scale}}{Named list: link scale of every modeled parameter
#'     of the family, in the same order}
#'   \item{\code{param_names}}{Character vector: names of parameters for this family}
#'   \item{\code{fixed_params}}{Named list: parameters fixed by family definition}
#'   \item{\code{terms}}{Named list of terms objects: \code{full}, the terms of
#'     the model frame, and one per modeled parameter for its formula part}
#'   \item{\code{levels}}{Named list with, per modeled parameter, the levels of
#'     the factors in its formula part}
#'   \item{\code{contrasts}}{Named list with, per modeled parameter, the
#'     contrasts used for the factors in its formula part}
#' }
#'
#' \strong{Parameter Estimates:}
#' \describe{
#'   \item{\code{coefficients}}{Named numeric vector: estimated regression coefficients
#'     (on link scale). Names follow the pattern "parameter:predictor", e.g.,
#'     "alpha:(Intercept)", "alpha:x1", "beta:(Intercept)", "beta:x2".}
#'   \item{\code{fitted_parameters}}{Named list: mean over the observations of
#'     each distribution parameter (\eqn{\alpha, \beta, \gamma, \delta, \lambda})}
#'   \item{\code{parameter_vectors}}{Named list: observation-specific parameter
#'     values at the estimates. Contains vectors \code{alphaVec}, \code{betaVec},
#'     \code{gammaVec}, \code{deltaVec}, \code{lambdaVec}, each of length
#'     \code{nobs}. Parameters fixed by the family hold their fixed value
#'     (e.g., \code{lambdaVec} is 1 for \code{"bkw"})}
#' }
#'
#' \strong{Fitted Values and Residuals:}
#' \describe{
#'   \item{\code{fitted.values}}{Numeric vector: mean \eqn{E[Y|X]} of the
#'     fitted distribution of each observation, at the estimates (see
#'     \code{\link{predict.gkwreg}})}
#'   \item{\code{residuals}}{Numeric vector: response residuals
#'     (observed - fitted) for each observation}
#' }
#'
#' \strong{Inference:}
#' \describe{
#'   \item{\code{vcov}}{Variance-covariance matrix of coefficient estimates.
#'     Only present if \code{control$hessian = TRUE}. \code{NULL} otherwise.}
#'   \item{\code{se}}{Numeric vector: standard errors of coefficients.
#'     Only present if \code{control$hessian = TRUE}. \code{NULL} otherwise.}
#' }
#' If the standard errors cannot be computed or the Hessian is not positive
#' definite, \code{se} and \code{vcov} are filled with \code{NA} and a warning
#' is issued.
#'
#' \strong{Model Fit Statistics:}
#' \describe{
#'   \item{\code{loglik}}{Numeric: maximized log-likelihood value}
#'   \item{\code{aic}}{Numeric: Akaike Information Criterion
#'     (AIC = -2*loglik + 2*npar)}
#'   \item{\code{bic}}{Numeric: Bayesian Information Criterion
#'     (BIC = -2*loglik + log(nobs)*npar)}
#'   \item{\code{deviance}}{Numeric: deviance (-2 * loglik)}
#'   \item{\code{df.residual}}{Integer: residual degrees of freedom (nobs - npar)}
#'   \item{\code{nobs}}{Integer: number of observations used in fit}
#'   \item{\code{npar}}{Integer: total number of estimated parameters}
#' }
#'
#' \strong{Diagnostic Statistics:}
#' \describe{
#'   \item{\code{rmse}}{Numeric: Root Mean Squared Error of response residuals}
#'   \item{\code{efron_r2}}{Numeric: Efron's pseudo R-squared
#'     (1 - SSE/SST, where SSE = sum of squared errors,
#'     SST = total sum of squares)}
#'   \item{\code{mean_absolute_error}}{Numeric: Mean Absolute Error of response
#'     residuals}
#' }
#'
#' \strong{Optimization Details:}
#' \describe{
#'   \item{\code{convergence}}{Logical: \code{TRUE} if the optimizer reported
#'     convergence and the log-likelihood is finite, \code{FALSE} otherwise.
#'     A fit with \code{convergence = FALSE} is returned with a warning}
#'   \item{\code{message}}{Character: convergence message from optimizer}
#'   \item{\code{boundary}}{Logical: \code{TRUE} if a fitted value of a
#'     modeled parameter is at the boundary of the parameter space: below
#'     \eqn{10^{-6}} under any link; above \eqn{10^{6}} under the log link
#'     (\eqn{10^{30}} for \eqn{\beta}, which is large in regular fits with a
#'     large \eqn{\alpha}); above \code{link_scale} \eqn{(1 - 10^{-6})} under
#'     a bounded link. Such a fit is returned with a warning}
#'   \item{\code{weak}}{Named logical, one value per modeled parameter:
#'     \code{TRUE} if the standard error of its linear predictor is 20 or
#'     more for some observation, so that the data leave the parameter
#'     undetermined; \code{NA} when the standard errors are not available.
#'     A fit with a \code{TRUE} value is returned with a warning}
#'   \item{\code{iterations}}{Integer: number of optimizer iterations for
#'     \code{method = "nlminb"}; \code{NA} for \code{method = "BFGS"},
#'     because \code{optim} does not count iterations}
#'   \item{\code{evaluations}}{Named integer vector: number of objective
#'     function and gradient evaluations (\code{function}, \code{gradient})}
#'   \item{\code{method}}{Character: optimization method used
#'     (e.g., "nlminb", "BFGS")}
#' }
#'
#' \strong{Optional Components} (returned if requested via \code{model}, \code{x}, \code{y}):
#' \describe{
#'   \item{\code{model}}{Data frame: the model frame of all formula parts
#'     (if \code{model = TRUE})}
#'   \item{\code{x}}{Named list: model matrices for each parameter
#'     (if \code{x = TRUE})}
#'   \item{\code{y}}{Numeric vector: the response variable (if \code{y = TRUE})}
#' }
#'
#' \strong{Internal:}
#' \describe{
#'   \item{\code{tmb_object}}{The raw object returned by \code{\link[TMB]{MakeADFun}}.
#'     Contains the TMB automatic differentiation function and environment.
#'     Primarily for internal use and advanced debugging.}
#' }
#'
#' @section Methods:
#' The following S3 methods are available for objects of class \code{"gkwreg"}:
#'
#' \strong{Basic Methods:}
#' \itemize{
#'   \item \code{\link{print.gkwreg}}: Print basic model information
#'   \item \code{\link{summary.gkwreg}}: Detailed model summary with coefficient
#'     tables, tests, and fit statistics
#'   \item \code{\link{coef.gkwreg}}: Extract coefficients
#'   \item \code{\link{vcov.gkwreg}}: Extract variance-covariance matrix
#'   \item \code{\link[stats]{logLik}}: Extract log-likelihood
#'   \item \code{\link[stats]{AIC}}, \code{\link[stats]{BIC}}: Information criteria
#' }
#'
#' \strong{Prediction and Fitted Values:}
#' \itemize{
#'   \item \code{\link{fitted.gkwreg}}: Extract fitted values
#'   \item \code{\link{residuals.gkwreg}}: Response, quantile, Cox-Snell and
#'     Pearson residuals
#'   \item \code{\link{predict.gkwreg}}: Means, variances, parameters,
#'     densities, probabilities and quantiles, in-sample or for new data
#' }
#'
#' \strong{Inference:}
#' \itemize{
#'   \item \code{\link{confint.gkwreg}}: Confidence intervals for parameters
#'   \item \code{\link{anova.gkwreg}}: Compare nested models via likelihood ratio tests
#' }
#'
#' \strong{Diagnostics:}
#' \itemize{
#'   \item \code{\link{plot.gkwreg}}: Diagnostic plots
#' }
#'
#' @details
#'
#' \subsection{Distribution Family Selection}{
#'
#' The Generalized Kumaraswamy family provides a flexible hierarchy for modeling
#' bounded responses. Selection should be guided by:
#'
#' \strong{1. Start Simple:} Begin with two-parameter families (\code{"kw"} or
#' \code{"beta"}) unless you have strong reasons to use more complex models.
#'
#' \strong{2. Model Comparison:} Use information criteria (AIC, BIC) and likelihood
#' ratio tests to compare nested models:
#' \preformatted{
#'   # Fit sequence of nested models
#'   fit_kw   <- gkwreg(y ~ x, data, family = "kw")
#'   fit_ekw  <- gkwreg(y ~ x, data, family = "ekw")
#'   fit_gkw  <- gkwreg(y ~ x, data, family = "gkw")
#'
#'   # Compare via AIC
#'   AIC(fit_kw, fit_ekw, fit_gkw)
#'
#'   # Formal test (nested models only)
#'   anova(fit_kw, fit_ekw, fit_gkw)
#' }
#'
#' \strong{3. Family Characteristics:}
#' \itemize{
#'   \item \strong{Beta (beta)}: two parameters, \eqn{\gamma} and
#'     \eqn{\delta}; fixes \eqn{\alpha = \beta = \lambda = 1}
#'   \item \strong{Kumaraswamy (kw)}: two parameters, \eqn{\alpha} and
#'     \eqn{\beta}; fixes \eqn{\gamma = 1}, \eqn{\delta = 0},
#'     \eqn{\lambda = 1}; closed-form distribution and quantile functions
#'   \item \strong{Exponentiated Kumaraswamy (ekw)}: adds \eqn{\lambda} to kw;
#'     fixes \eqn{\gamma = 1}, \eqn{\delta = 0}
#'   \item \strong{McDonald (mc)}: adds \eqn{\lambda} to beta; fixes
#'     \eqn{\alpha = \beta = 1}
#'   \item \strong{Kumaraswamy-Kumaraswamy (kkw)}: adds \eqn{\delta} to ekw;
#'     fixes \eqn{\gamma = 1}
#'   \item \strong{Beta-Kumaraswamy (bkw)}: adds \eqn{\gamma} and
#'     \eqn{\delta} to kw; fixes \eqn{\lambda = 1}
#'   \item \strong{Generalized Kumaraswamy (gkw)}: all five parameters
#' }
#'
#' \strong{4. Avoid Overfitting:} A family with more parameters has a
#' log-likelihood at least as high, which alone is not evidence of a better
#' model. Compare families with information criteria or with predictive
#' performance on held-out data.
#' }
#'
#' \subsection{Formula Specification}{
#'
#' Each formula part is the linear predictor of one modeled parameter:
#'
#' \preformatted{
#'   # family = "kw" models alpha and beta
#'   y ~ x1 + x2            # alpha ~ x1 + x2, beta ~ 1
#'   y ~ x1 + x2 | x3 + x4  # alpha ~ x1 + x2, beta ~ x3 + x4
#'   y ~ 1 | x3             # alpha ~ 1,       beta ~ x3
#'
#'   # family = "beta" models gamma and delta
#'   y ~ x1 | x2            # gamma ~ x1, delta ~ x2
#'
#'   # family = "gkw" models alpha, beta, gamma, delta and lambda
#'   y ~ x1 | x2 | x3 | x4 | x5
#' }
#'
#' \itemize{
#'   \item The parts follow the modeled parameters of the family, not the fixed
#'     ones: for \code{"mc"} they are \eqn{\gamma}, \eqn{\delta}, \eqn{\lambda}.
#'   \item One model frame is built from all parts, so \code{subset} and
#'     \code{na.action} select the same observations for every parameter.
#'   \item \code{.} in a part stands for all variables in \code{data} other
#'     than the response: \code{y ~ . | .}
#'   \item Factors, interactions (\code{x1:x2}), and transformations
#'     (\code{poly(x, 2)}, \code{log(x)}) work as in \code{\link[stats]{lm}}.
#'   \item The design matrix of every part must have full column rank; a
#'     constant or collinear column is an error that names the parameter.
#' }
#' }
#'
#' \subsection{Link Functions and Scales}{
#'
#' Every distribution parameter is positive and the default link of all of
#' them is the log link, under which the parameter is unbounded. Under a
#' bounded link (logit, probit, cauchy, cloglog) the parameter is
#' \code{link_scale} times the inverse link of the linear predictor, so it
#' lies in (0, \code{link_scale}); the default bound is 10. A bounded link
#' restricts the model: an estimate close to \code{link_scale} indicates
#' that the bound is too small for the data.
#' }
#'
#' \subsection{Optimization and Convergence}{
#'
#' The negative log-likelihood is minimized with \code{\link[stats]{nlminb}}
#' (default) or with the BFGS method of \code{\link[stats]{optim}}, both using
#' the gradient computed by automatic differentiation; see
#' \code{\link{gkw_control}}. The responses are used as given: the
#' log-likelihood is evaluated at every value in (0, 1), however close to
#' 0 or 1.
#'
#' Without user-supplied starting values, the coefficients of the families
#' \code{"kw"}, \code{"beta"}, \code{"ekw"} and \code{"mc"} start at zero.
#' For \code{"gkw"}, \code{"kkw"} and \code{"bkw"} the log-likelihood can have
#' several local maxima and nearly flat directions, so the fit starts from
#' several points and keeps the solution with the highest log-likelihood:
#' zero; zero with \eqn{\delta} at 1 and at \eqn{e^2}; the estimates of
#' the nested families (\code{"kw"} and \code{"ekw"} for \code{"kkw"}, with
#' \eqn{\delta = 0.01} in place of their \eqn{\delta = 0}; \code{"kw"} and
#' \code{"beta"} for \code{"bkw"}; \code{"kkw"} and \code{"bkw"} for
#' \code{"gkw"}); and a nested estimate with \eqn{\delta} below 0.001, moved
#' to \eqn{\delta = 1}. When every formula part has an intercept and the
#' links can represent the values that a nested family fixes, the
#' log-likelihood of a \code{"gkw"} fit is not below those of the
#' \code{"kkw"} and \code{"bkw"} fits with the same linear predictors for the
#' shared parameters, links and control settings, and that of a
#' \code{"bkw"} fit not below that of the \code{"beta"} fit. A solution
#' found this way need not be the global maximum.
#'
#' A warning reports each of the following: the optimizer did not converge;
#' the Hessian is not positive definite; a fitted parameter is at the
#' boundary of the parameter space (component \code{boundary}); the standard
#' error of a linear predictor is 20 or more (component \code{weak}). The
#' last two indicate that the data do not determine all parameters of the
#' family and that a nested family may be adequate.
#'
#' If convergence issues occur:
#'
#' \strong{1. Check Data:}
#' \itemize{
#'   \item Check for extreme outliers or influential points
#'   \item Check for nearly collinear predictors
#'   \item Consider rescaling predictors to similar ranges
#' }
#'
#' \strong{2. Try the Other Optimizer:}
#' \preformatted{
#'   fit <- gkwreg(y ~ x, data,
#'                 control = gkw_control(method = "BFGS"))
#' }
#'
#' \strong{3. Adjust the Iteration Limit and Tolerance:}
#' \preformatted{
#'   fit <- gkwreg(y ~ x, data,
#'                 control = gkw_control(maxit = 1000, reltol = 1e-6))
#' }
#'
#' \strong{4. Provide Starting Values:}
#' \preformatted{
#'   # Fit simpler model first, use as starting values
#'   fit_simple <- gkwreg(y ~ 1, data, family = "kw")
#'   start_vals <- list(
#'     alpha = c(coef(fit_simple)[1], rep(0, ncol(X_alpha) - 1)),
#'     beta  = c(coef(fit_simple)[2], rep(0, ncol(X_beta) - 1))
#'   )
#'   fit_complex <- gkwreg(y ~ x1 + x2 | x3 + x4, data, family = "kw",
#'                          control = gkw_control(start = start_vals))
#' }
#'
#' \strong{5. Simplify Model:}
#' \itemize{
#'   \item Use simpler family (e.g., "kw" instead of "gkw")
#'   \item Reduce number of predictors
#'   \item Use intercept-only for some parameters
#' }
#' }
#'
#' \subsection{Standard Errors and Inference}{
#'
#' By default, standard errors are computed via the Hessian matrix at the MLE.
#' This provides valid asymptotic standard errors under standard regularity conditions.
#'
#' \strong{When Standard Errors May Be Unreliable:}
#' \itemize{
#'   \item Small sample sizes (n < 30-50 per parameter)
#'   \item Parameters near boundaries
#'   \item Highly collinear predictors
#'   \item Mis-specified models
#' }
#'
#' \strong{Alternatives:}
#' \itemize{
#'   \item Bootstrap confidence intervals (more robust, computationally expensive)
#'   \item Profile likelihood intervals via \code{confint(..., type = "profile")}
#'     (not yet implemented)
#'   \item Cross-validation for predictive performance assessment
#' }
#'
#' To skip Hessian computation (faster, no SEs):
#' \preformatted{
#'   fit <- gkwreg(y ~ x, data,
#'                 control = gkw_control(hessian = FALSE))
#' }
#' }
#'
#' \subsection{Model Diagnostics}{
#'
#' Always check model adequacy using diagnostic plots:
#' \preformatted{
#'   fit <- gkwreg(y ~ x, data, family = "kw")
#'   plot(fit)  # Four diagnostic plots
#' }
#'
#' Key diagnostics:
#' \itemize{
#'   \item \strong{Residual plots}: Check for patterns, heteroscedasticity
#'   \item \strong{Half-normal plot}: Assess distributional adequacy
#'   \item \strong{Observed vs fitted}: Overall fit quality
#' }
#'
#' See \code{\link{plot.gkwreg}} for detailed interpretation guidance.
#' }
#'
#' \subsection{Computational Considerations}{
#'
#' \strong{Performance Tips:}
#' \itemize{
#'   \item The \code{"gkw"}, \code{"kkw"} and \code{"bkw"} fits start from
#'     several points, include the fits of their nested families and take the
#'     longest
#'   \item Beta/Kw families: Fastest, use when adequate
#'   \item Large datasets (n > 10,000): Consider sampling for exploratory analysis
#'   \item TMB uses automatic differentiation: Fast gradient/Hessian computation
#'   \item Disable Hessian (\code{hessian = FALSE}) for faster fitting without SEs
#' }
#'
#' \strong{Memory Usage:}
#' \itemize{
#'   \item Set \code{model = FALSE}, \code{x = FALSE}, \code{y = FALSE} to reduce
#'     object size (but limits some post-fitting capabilities)
#'   \item Hessian matrix scales as O(p²) where p = number of parameters
#' }
#' }
#'
#' @references
#' \strong{Generalized Kumaraswamy Distribution:}
#'
#' Cordeiro, G. M., & de Castro, M. (2011). A new family of generalized distributions.
#' \emph{Journal of Statistical Computation and Simulation}, \strong{81}(7), 883-898.
#' \doi{10.1080/00949650903530745}
#'
#' \strong{Kumaraswamy Distribution:}
#'
#' Kumaraswamy, P. (1980). A generalized probability density function for
#' double-bounded random processes. \emph{Journal of Hydrology}, \strong{46}(1-2), 79-88.
#' \doi{10.1016/0022-1694(80)90036-0}
#'
#' Jones, M. C. (2009). Kumaraswamy's distribution: A beta-type distribution with
#' some tractability advantages. \emph{Statistical Methodology}, \strong{6}(1), 70-81.
#' \doi{10.1016/j.stamet.2008.04.001}
#'
#' \strong{Beta Regression:}
#'
#' Ferrari, S. L. P., & Cribari-Neto, F. (2004). Beta regression for modelling
#' rates and proportions. \emph{Journal of Applied Statistics}, \strong{31}(7), 799-815.
#' \doi{10.1080/0266476042000214501}
#'
#' Smithson, M., & Verkuilen, J. (2006). A better lemon squeezer? Maximum-likelihood
#' regression with beta-distributed dependent variables. \emph{Psychological Methods},
#' \strong{11}(1), 54-71.
#' \doi{10.1037/1082-989X.11.1.54}
#'
#' \strong{Template Model Builder (TMB):}
#'
#' Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M. (2016).
#' TMB: Automatic Differentiation and Laplace Approximation. \emph{Journal of
#' Statistical Software}, \strong{70}(5), 1-21.
#' \doi{10.18637/jss.v070.i05}
#'
#' \strong{Related Software:}
#'
#' Zeileis, A., & Croissant, Y. (2010). Extended Model Formulas in R: Multiple
#' Parts and Multiple Responses. \emph{Journal of Statistical Software},
#' \strong{34}(1), 1-13.
#' \doi{10.18637/jss.v034.i01}
#'
#' @author Lopes, J. E.
#'
#' Maintainer: Lopes, J. E.
#'
#' @seealso
#' \strong{Control and Inference:}
#' \code{\link{gkw_control}} for fitting control parameters,
#' \code{\link{confint.gkwreg}} for confidence intervals,
#' \code{\link{anova.gkwreg}} for model comparison
#'
#' \strong{Methods:}
#' \code{\link{summary.gkwreg}}, \code{\link{plot.gkwreg}},
#' \code{\link{coef.gkwreg}}, \code{\link{vcov.gkwreg}},
#' \code{\link{fitted.gkwreg}}, \code{\link{residuals.gkwreg}},
#' \code{\link{predict.gkwreg}}
#'
#' \strong{Distributions:}
#' \code{\link[gkwdist]{dgkw}}, \code{\link[gkwdist]{pgkw}},
#' \code{\link[gkwdist]{qgkw}}, \code{\link[gkwdist]{rgkw}}
#' for the GKw distribution family functions
#'
#' \strong{Related Packages:}
#' \code{\link[betareg]{betareg}} for traditional beta regression,
#' \code{\link[Formula]{Formula}} for extended formula interface,
#' \code{\link[TMB]{MakeADFun}} for TMB functionality
#'
#' @examples
#' \donttest{
#' # SECTION 1: Basic Usage - Getting Started
#' # Load packages and data
#' library(gkwreg)
#' library(gkwdist)
#' data(GasolineYield)
#'
#' # Example 1.1: Simplest possible model (intercept-only, all defaults)
#' fit_basic <- gkwreg(yield ~ 1, data = GasolineYield, family = "kw")
#' summary(fit_basic)
#'
#' # Example 1.2: Model with predictors (uses all defaults)
#' # Default: family = "gkw", method = "nlminb", hessian = TRUE
#' fit_default <- gkwreg(yield ~ batch + temp, data = GasolineYield)
#' summary(fit_default)
#'
#' # Example 1.3: Kumaraswamy model (two-parameter family)
#' # Default link functions: log for both alpha and beta
#' fit_kw <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' summary(fit_kw)
#'
#' par(mfrow = c(2, 2))
#' plot(fit_kw, ask = FALSE)
#'
#' # Example 1.4: Beta model for comparison
#' # Default links: log for gamma and delta
#' fit_beta <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "beta")
#'
#' # Compare models using AIC/BIC
#' AIC(fit_kw, fit_beta)
#' BIC(fit_kw, fit_beta)
#'
#' # SECTION 2: Using gkw_control() for Customization
#'
#' # Example 2.1: Change optimization method to BFGS
#' fit_bfgs <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   control = gkw_control(method = "BFGS")
#' )
#' summary(fit_bfgs)
#'
#' # Example 2.2: Increase iterations and enable verbose output
#' fit_verbose <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   control = gkw_control(
#'     method = "nlminb",
#'     maxit = 1000,
#'     silent = FALSE, # Show optimization progress
#'     trace = 1 # Print iteration details
#'   )
#' )
#'
#' # Example 2.3: Fast fitting without standard errors
#' # Useful for model exploration or large datasets
#' fit_fast <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   control = gkw_control(hessian = FALSE)
#' )
#' # Note: Cannot compute confint() without hessian
#' coef(fit_fast) # Point estimates still available
#'
#' # Example 2.4: Custom convergence tolerances
#' fit_tight <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   control = gkw_control(
#'     reltol = 1e-10, # Tighter convergence
#'     maxit = 2000 # More iterations allowed
#'   )
#' )
#'
#' # SECTION 3: Advanced Formula Specifications
#'
#' # Example 3.1: Different predictors for different parameters
#' # alpha depends on batch, beta depends on temp
#' fit_diff <- gkwreg(
#'   yield ~ batch | temp,
#'   data = GasolineYield,
#'   family = "kw"
#' )
#' summary(fit_diff)
#'
#' # Example 3.2: Intercept-only for one parameter
#' # alpha varies with predictors, beta is constant
#' fit_partial <- gkwreg(
#'   yield ~ batch + temp | 1,
#'   data = GasolineYield,
#'   family = "kw"
#' )
#'
#' # Example 3.3: Complex model with interactions
#' fit_interact <- gkwreg(
#'   yield ~ batch * temp | temp + I(temp^2),
#'   data = GasolineYield,
#'   family = "kw"
#' )
#'
#' # SECTION 4: Working with Different Families
#'
#' # Example 4.1: Fit multiple families and compare
#' families <- c("beta", "kw", "ekw", "bkw", "gkw")
#' fits <- lapply(families, function(fam) {
#'   gkwreg(yield ~ batch + temp, data = GasolineYield, family = fam)
#' })
#' names(fits) <- families
#'
#' # Compare via information criteria
#' comparison <- data.frame(
#'   Family = families,
#'   LogLik = sapply(fits, logLik),
#'   AIC = sapply(fits, AIC),
#'   BIC = sapply(fits, BIC),
#'   npar = sapply(fits, function(x) x$npar)
#' )
#' print(comparison)
#'
#' # Example 4.2: Formal nested model testing
#' fit_kw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#' fit_ekw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "ekw")
#' fit_gkw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "gkw")
#' anova(fit_kw, fit_ekw, fit_gkw)
#'
#' # SECTION 5: Link Functions and Scales
#'
#' # Example 5.1: A bounded link for one parameter
#' # alpha in (0, 10), beta with the default log link
#' fit_links <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   link = list(alpha = "logit")
#' )
#'
#' # Example 5.2: Upper bound of a bounded link
#' # alpha in (0, 50)
#' fit_scale <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   link = list(alpha = "logit"),
#'   link_scale = list(alpha = 50)
#' )
#'
#' # Example 5.3: Uniform link for all parameters
#' fit_uniform <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   link = "log" # Single string applied to all
#' )
#'
#' # SECTION 6: Prediction and Inference
#'
#' # Fit model for prediction examples
#' fit <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#'
#' # Example 6.1: Confidence intervals at different levels
#' confint(fit, level = 0.95) # 95% CI
#' confint(fit, level = 0.90) # 90% CI
#' confint(fit, level = 0.99) # 99% CI
#'
#' # SECTION 7: Diagnostic Plots and Model Checking
#'
#' fit <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#'
#' # Example 7.1: All diagnostic plots (default)
#' par(mfrow = c(2, 2))
#' plot(fit, ask = FALSE)
#'
#' # Example 7.2: Select specific plots
#' par(mfrow = c(3, 1))
#' plot(fit, which = c(1, 2, 3)) # Residuals, Half-normal
#'
#' # Example 7.3: Using ggplot2 for modern graphics
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'   requireNamespace("gridExtra", quietly = TRUE)) {
#'   plot(fit, use_ggplot = TRUE, arrange_plots = TRUE)
#' }
#'
#' # Example 7.4: Customized half-normal plot
#' par(mfrow = c(1, 1))
#' plot(fit,
#'   which = 3,
#'   type = "quantile",
#'   nsim = 200, # More simulations for smoother envelope
#'   level = 0.95
#' ) # 95% confidence envelope
#'
#' # Example 7.5: Extract diagnostic data programmatically
#' diagnostics <- plot(fit, save_diagnostics = TRUE)
#' head(diagnostics$data) # Residuals, fitted means, envelope
#'
#' # SECTION 8: Real Data Example - Food Expenditure
#'
#' # Load and prepare data
#' data(FoodExpenditure, package = "betareg")
#' food_data <- FoodExpenditure
#' food_data$prop <- food_data$food / food_data$income
#'
#' # Example 8.1: Basic model
#' fit_food <- gkwreg(
#'   prop ~ persons | income,
#'   data = food_data,
#'   family = "kw"
#' )
#' summary(fit_food)
#'
#' # Example 8.2: Compare with Beta regression
#' fit_food_beta <- gkwreg(
#'   prop ~ persons | income,
#'   data = food_data,
#'   family = "beta"
#' )
#'
#' # Which fits better?
#' AIC(fit_food, fit_food_beta)
#'
#' # Example 8.3: Model diagnostics
#' par(mfrow = c(3, 1))
#' plot(fit_food, which = c(1, 3, 4))
#'
#' # Example 8.4: Interpretation via effects
#' # How does proportion spent on food change with income?
#' income_seq <- seq(min(food_data$income), max(food_data$income), length = 50)
#' pred_data <- data.frame(
#'   persons = median(food_data$persons),
#'   income = income_seq
#' )
#' pred_food <- predict(fit_food, newdata = pred_data, type = "response")
#'
#' par(mfrow = c(1, 1))
#' plot(food_data$income, food_data$prop,
#'   xlab = "Income", ylab = "Proportion Spent on Food",
#'   main = "Food Expenditure Pattern"
#' )
#' lines(income_seq, pred_food, col = "red", lwd = 2)
#'
#' # SECTION 9: Simulation Studies
#'
#' # Example 9.1: Simple Kumaraswamy simulation
#' set.seed(123)
#' n <- 500
#' x1 <- runif(n, -2, 2)
#' x2 <- rnorm(n)
#'
#' # True model: log(alpha) = 0.8 + 0.3*x1, log(beta) = 1.2 - 0.2*x2
#' eta_alpha <- 0.8 + 0.3 * x1
#' eta_beta <- 1.2 - 0.2 * x2
#' alpha_true <- exp(eta_alpha)
#' beta_true <- exp(eta_beta)
#'
#' # Generate response
#' y <- rkw(n, alpha = alpha_true, beta = beta_true)
#' sim_data <- data.frame(y = y, x1 = x1, x2 = x2)
#'
#' # Fit and check parameter recovery
#' fit_sim <- gkwreg(y ~ x1 | x2, data = sim_data, family = "kw")
#'
#' # Compare estimated vs true coefficients
#' cbind(
#'   True = c(0.8, 0.3, 1.2, -0.2),
#'   Estimated = coef(fit_sim),
#'   SE = fit_sim$se
#' )
#'
#' # Example 9.2: Complex simulation with all five parameters
#' set.seed(2203)
#' n <- 2000
#' x <- runif(n, -1, 1)
#'
#' # True parameters
#' alpha <- exp(0.5 + 0.3 * x)
#' beta <- exp(1.0 - 0.2 * x)
#' gamma <- exp(0.7 + 0.4 * x)
#' delta <- exp(-0.5 + 0.5 * x)
#' lambda <- exp(-0.3 + 0.2 * x)
#'
#' # Generate from GKw
#' y <- rgkw(n,
#'   alpha = alpha, beta = beta, gamma = gamma,
#'   delta = delta, lambda = lambda
#' )
#' sim_data2 <- data.frame(y = y, x = x)
#'
#' # Fit GKw model
#' fit_gkw <- gkwreg(
#'   y ~ x | x | x | x | x,
#'   data = sim_data2,
#'   family = "gkw",
#'   control = gkw_control(method = "BFGS", maxit = 2000)
#' )
#' summary(fit_gkw)
#'
#' # SECTION 10: Handling Convergence Issues
#'
#' # Example 10.1: Try both optimizers
#' methods <- c("nlminb", "BFGS")
#' fits_methods <- lapply(methods, function(m) {
#'   tryCatch(
#'     gkwreg(yield ~ batch + temp, GasolineYield,
#'       family = "kw",
#'       control = gkw_control(method = m, silent = TRUE)
#'     ),
#'     error = function(e) NULL
#'   )
#' })
#' names(fits_methods) <- methods
#'
#' # Check which converged
#' converged <- sapply(fits_methods, function(f) {
#'   if (is.null(f)) {
#'     return(FALSE)
#'   }
#'   f$convergence
#' })
#' print(converged)
#'
#' # Example 10.2: Verbose mode for debugging
#' fit_debug <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   control = gkw_control(
#'     method = "BFGS",
#'     silent = TRUE,
#'     trace = 0, # 2, Maximum verbosity
#'     maxit = 1000
#'   )
#' )
#'
#' # SECTION 11: Memory and Performance Optimization
#'
#' # Example 11.1: Minimal object for large datasets
#' fit_minimal <- gkwreg(
#'   yield ~ batch + temp,
#'   data = GasolineYield,
#'   family = "kw",
#'   model = FALSE, # Don't store model frame
#'   x = FALSE, # Don't store design matrices
#'   y = FALSE, # Don't store response
#'   control = gkw_control(hessian = FALSE) # Skip Hessian
#' )
#'
#' # Much smaller object
#' object.size(fit_minimal)
#'
#' # Trade-off: Limited post-fitting capabilities
#' # Can still use: coef(), logLik(), AIC(), BIC(), fitted(), predict()
#' # residuals() and plot() need the response (y = TRUE)
#'
#' # Example 11.2: Fast exploratory analysis
#' # Fit many models quickly without standard errors
#' formulas <- list(
#'   yield ~ batch,
#'   yield ~ temp,
#'   yield ~ batch + temp,
#'   yield ~ batch * temp
#' )
#'
#' fast_fits <- lapply(formulas, function(f) {
#'   gkwreg(f, GasolineYield,
#'     family = "kw",
#'     control = gkw_control(hessian = FALSE),
#'     model = FALSE, x = FALSE, y = FALSE
#'   )
#' })
#'
#' # Compare models via AIC
#' sapply(fast_fits, AIC)
#'
#' # Refit best model with full inference
#' best_formula <- formulas[[which.min(sapply(fast_fits, AIC))]]
#' fit_final <- gkwreg(best_formula, GasolineYield, family = "kw")
#' summary(fit_final)
#'
#' # SECTION 12: Model Selection and Comparison
#'
#' # Example 12.1: Nested model testing
#' fit1 <- gkwreg(yield ~ 1, GasolineYield, family = "kw")
#' fit2 <- gkwreg(yield ~ batch, GasolineYield, family = "kw")
#' fit3 <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#'
#' # Likelihood ratio tests
#' anova(fit1, fit2, fit3)
#'
#' # Example 12.2: Information criteria table
#' models <- list(
#'   "Intercept only" = fit1,
#'   "Batch effect" = fit2,
#'   "Batch + Temp" = fit3
#' )
#'
#' ic_table <- data.frame(
#'   Model = names(models),
#'   df = sapply(models, function(m) m$npar),
#'   LogLik = sapply(models, logLik),
#'   AIC = sapply(models, AIC),
#'   BIC = sapply(models, BIC),
#'   Delta_AIC = sapply(models, AIC) - min(sapply(models, AIC))
#' )
#' print(ic_table)
#'
#' # Example 12.3: Cross-validation for predictive performance
#' # 5-fold cross-validation
#' set.seed(2203)
#' n <- nrow(GasolineYield)
#' folds <- sample(rep(1:5, length.out = n))
#'
#' cv_rmse <- sapply(1:5, function(fold) {
#'   train <- GasolineYield[folds != fold, ]
#'   test <- GasolineYield[folds == fold, ]
#'
#'   fit_train <- gkwreg(yield ~ batch + temp, train,
#'     family = "kw"
#'   )
#'   pred_test <- predict(fit_train, newdata = test, type = "response")
#'
#'   sqrt(mean((test$yield - pred_test)^2))
#' })
#'
#' cat("Cross-validated RMSE:", mean(cv_rmse), "\n")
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
  mf <- call[c(1L, match(c("formula", "data", "subset", "na.action"), names(call), 0L))]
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

  # One full-rank design matrix per modeled parameter
  model_data <- .extract_model_data(
    mf = mf,
    formula = formula_obj,
    data = if (missing(data)) NULL else data,
    param_names = param_names,
    contrasts = contrasts
  )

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
    family, model_data$matrices, y_var, link_list, link_scale_list, silent
  )

  if (!silent) message("Optimizing with ", method, "...")
  fit_result <- if (is.null(start)) {
    .gkw_fit(
      obj, family, model_data$matrices, y_var, link_list, link_scale_list,
      control
    )
  } else {
    .gkw_optimize(obj, start, control)
  }
  fit_result$loglik <- -fit_result$objective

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
  param_matrix <- .gkw_param_matrix(
    model_data$matrices, fit_result$coefficients, family,
    link_list, link_scale_list
  )$params
  parameter_vectors <- lapply(colnames(param_matrix), function(p) {
    as.vector(param_matrix[, p])
  })
  names(parameter_vectors) <- paste0(colnames(param_matrix), "Vec")

  # FIT STATUS: PARAMETERS AT THE BOUNDARY

  at_boundary <- .gkw_at_boundary(
    param_matrix[, param_names, drop = FALSE], link_list, link_scale_list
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
  predictor_se <- .gkw_predictor_se(model_data$matrices, fit_result$vcov)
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

  # Parameter means over the observations
  fitted_parameters <- lapply(parameter_vectors, mean)
  names(fitted_parameters) <- colnames(param_matrix)

  # Fitted means of the response
  fitted_values <- .gkw_moments(param_matrix, family, warn = "mean")$mean


  # FIT STATISTICS


  # Calculate residuals
  response_residuals <- y_var - fitted_values

  # Sample size and parameter count
  n_obs <- length(y_var)
  npar <- length(fit_result$coefficients)

  # Information criteria
  nll <- -fit_result$loglik
  deviance <- 2.0 * nll
  aic <- deviance + 2.0 * npar
  bic <- deviance + log(n_obs) * npar

  # Degrees of freedom
  df.residual <- n_obs - npar

  # Additional fit statistics
  rmse <- sqrt(mean(response_residuals^2, na.rm = TRUE))
  sse <- sum((y_var - fitted_values)^2, na.rm = TRUE)
  sst <- sum((y_var - mean(y_var, na.rm = TRUE))^2, na.rm = TRUE)
  efron_r2 <- if (sst > 0) 1 - sse / sst else NA_real_
  mean_absolute_error <- mean(abs(response_residuals), na.rm = TRUE)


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
    rmse = rmse,
    efron_r2 = efron_r2,
    mean_absolute_error = mean_absolute_error,
    method = method,
    terms = model_data$terms,
    levels = model_data$levels,
    contrasts = model_data$contrasts,
    tmb_object = obj
  )

  # Add optional components
  if (x) result$x <- model_data$matrices
  if (y) result$y <- y_var
  if (model) result$model <- mf

  # Set class
  class(result) <- "gkwreg"

  return(result)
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


#' TMB Object of a GKw Regression
#'
#' @param family Family name.
#' @param X Named list with one design matrix per modeled parameter.
#' @param y Response vector.
#' @param link,link_scale Named lists with the link and link scale of every
#'   modeled parameter.
#' @param silent Logical; passed to \code{TMB::MakeADFun}.
#' @return The object returned by \code{TMB::MakeADFun}: \code{fn} is the
#'   negative log-likelihood and \code{gr} its gradient, as functions of the
#'   coefficients of the modeled parameters in the order alpha, beta, gamma,
#'   delta, lambda.
#' @noRd
.gkw_tmb_object <- function(family, X, y, link, link_scale, silent = TRUE) {
  info <- .get_family_param_info(family)
  all_params <- c("alpha", "beta", "gamma", "delta", "lambda")

  data <- list(y = y, link = rep(.gkw_links[["log"]], 5L), scale = rep(1, 5L))
  parameters <- list()
  map <- list()

  for (k in seq_along(all_params)) {
    p <- all_params[k]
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

# delta = 0 (kw, ekw) is the limit of the families with delta > 0; an
# estimate with delta = 0 enters the larger family at this value
.gkw_delta_start <- 0.01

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


#' Fit a GKw Regression from the Default Starting Points
#'
#' Families without nested families in \code{.gkw_nested} are minimized from
#' zero. For gkw, kkw and bkw the negative log-likelihood is minimized from
#' zero, from zero with delta constant at each value of
#' \code{.gkw_delta_values} that its link and design can represent, from the
#' estimate of each nested family written in the coefficients of
#' \code{family} and, for a nested estimate with delta below
#' \code{.gkw_delta_small}, from the same point with delta constant at 1. The
#' solution with the smallest objective is returned; its log-likelihood is
#' not below that of a nested family whose estimate is a point of
#' \code{family}.
#'
#' @param obj Object from \code{.gkw_tmb_object()} for \code{family}.
#' @param family,X,y,link,link_scale As in \code{.gkw_tmb_object()}.
#' @param control An object of class \code{"gkw_control"}.
#' @param fits Environment holding the fits of nested families by name, so
#'   that each family is fitted once.
#' @return The result of \code{.gkw_optimize()} with the smallest objective.
#' @noRd
.gkw_fit <- function(obj, family, X, y, link, link_scale, control,
                     fits = new.env()) {
  if (is.null(.gkw_nested[[family]])) {
    return(.gkw_optimize(obj, obj$par, control))
  }

  best <- NULL
  failure <- NULL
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
    run <- tryCatch(.gkw_optimize(obj, start, control), error = function(e) e)
    if (inherits(run, "error")) {
      failure <<- run
    } else if (is.null(best) || !is.finite(best$objective) ||
      isTRUE(run$objective < best$objective)) {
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

  zero <- unname(obj$par)
  try_start(zero)
  for (value in .gkw_delta_values) try_start(with_delta(zero, value))

  for (nested in .gkw_nested[[family]]) {
    # A nested fit that fails, or whose fixed values are outside the range
    # of a link, gives no starting point
    start <- tryCatch(
      .gkw_nested_start(nested, X, y, link, link_scale, control, fits),
      error = function(e) NULL
    )
    if (is.null(start)) next
    try_start(start)
    delta <- .inv_link(
      drop(X$delta %*% start[owner == "delta"]), link$delta, link_scale$delta
    )
    if (all(delta < .gkw_delta_small)) try_start(with_delta(start, 1))
  }

  if (is.null(best)) stop(failure)
  best
}


#' Estimate of a Nested Family in the Coefficients of a Larger One
#'
#' @param nested Name of the nested family.
#' @param X,y,link,link_scale Design matrices, response, links and link
#'   scales of the larger family.
#' @param control An object of class \code{"gkw_control"}.
#' @param fits Environment holding the fits of nested families by name.
#' @return Coefficient vector of the larger family: the nested estimate for
#'   the shared parameters and, for each other parameter, the coefficients
#'   that make it constant at the value the nested family fixes.
#' @noRd
.gkw_nested_start <- function(nested, X, y, link, link_scale, control, fits) {
  info <- .get_family_param_info(nested)
  shared <- info$names

  if (is.null(fits[[nested]])) {
    nested_obj <- .gkw_tmb_object(
      nested, X[shared], y, link[shared], link_scale[shared]
    )
    fits[[nested]] <- .gkw_fit(
      nested_obj, nested, X[shared], y, link[shared], link_scale[shared],
      control, fits
    )
  }
  estimate <- fits[[nested]]$coefficients
  owner <- rep(shared, vapply(X[shared], ncol, 1L))

  unlist(lapply(names(X), function(p) {
    if (p %in% shared) {
      return(unname(estimate[owner == p]))
    }
    value <- info$fixed[[p]]
    if (value == 0) value <- .gkw_delta_start
    b <- .gkw_constant(X[[p]], .link_fun(value, link[[p]], link_scale[[p]]))
    if (is.null(b)) {
      stop("the fixed value is not a point of the larger family")
    }
    b
  }), use.names = FALSE)
}
