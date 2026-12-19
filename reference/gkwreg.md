# Fit Generalized Kumaraswamy Regression Models

Fits regression models using the Generalized Kumaraswamy (GKw) family of
distributions for modeling response variables strictly bounded in the
interval (0, 1). The function provides a unified interface for fitting
seven nested submodels of the GKw family, allowing flexible modeling of
proportions, rates, and other bounded continuous outcomes through
regression on distributional parameters.

Maximum Likelihood Estimation is performed via automatic differentiation
using the TMB (Template Model Builder) package, ensuring computational
efficiency and numerical accuracy. The interface follows standard R
regression modeling conventions similar to
[`lm`](https://rdrr.io/r/stats/lm.html),
[`glm`](https://rdrr.io/r/stats/glm.html), and
[`betareg`](https://rdrr.io/pkg/betareg/man/betareg.html), making it
immediately familiar to R users.

## Usage

``` r
gkwreg(
  formula,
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
  y = TRUE
)
```

## Arguments

- formula:

  An object of class
  [`Formula`](https://rdrr.io/pkg/Formula/man/Formula.html) (or one that
  can be coerced to that class) with one response and up to one
  right-hand side part per modeled parameter, separated by `|`:

  `y ~ part_1 | part_2 | ...`

  Part \\i\\ is the linear predictor of the \\i\\-th modeled parameter
  of `family`, in the order listed under `family` (for example \\\alpha,
  \beta\\ for `"kw"` and \\\gamma, \delta\\ for `"beta"`). Omitted
  trailing parts are intercept-only, so `y ~ x` models only the first
  parameter with `x`. More parts than modeled parameters are an error.
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms are not
  supported and are an error. The response must lie in the open interval
  (0, 1) and may be an expression such as `I(a / b)`. See Details.

- data:

  An optional data frame with the variables of `formula`. Variables not
  found in `data` are taken from the environment of `formula`.

- family:

  A character string specifying the distribution family from the
  Generalized Kumaraswamy hierarchy. Must be one of:

  `"gkw"`

  :   Generalized Kumaraswamy (default). Five parameters: \\\alpha,
      \beta, \gamma, \delta, \lambda\\. Most flexible, suitable when
      data show complex behavior not captured by simpler families.

  `"bkw"`

  :   Beta-Kumaraswamy. Four parameters: \\\alpha, \beta, \gamma,
      \delta\\ (fixes \\\lambda = 1\\). Combines Beta and Kumaraswamy
      flexibility.

  `"kkw"`

  :   Kumaraswamy-Kumaraswamy. Four parameters: \\\alpha, \beta, \delta,
      \lambda\\ (fixes \\\gamma = 1\\). Alternative four-parameter
      generalization.

  `"ekw"`

  :   Exponentiated Kumaraswamy. Three parameters: \\\alpha, \beta,
      \lambda\\ (fixes \\\gamma = 1, \delta = 0\\). Adds flexibility to
      standard Kumaraswamy.

  `"mc"`

  :   McDonald (Beta Power). Three parameters: \\\gamma, \delta,
      \lambda\\ (fixes \\\alpha = 1, \beta = 1\\). Generalization of
      Beta distribution.

  `"kw"`

  :   Kumaraswamy. Two parameters: \\\alpha, \beta\\ (fixes \\\gamma =
      1, \delta = 0, \lambda = 1\\). Computationally efficient
      alternative to Beta with closed-form CDF.

  `"beta"`

  :   Beta distribution. Two parameters: \\\gamma, \delta\\ (fixes
      \\\alpha = 1, \beta = 1, \lambda = 1\\). Standard choice for
      proportions and rates; the Beta distribution with shape1 =
      \\\gamma\\ and shape2 = \\\delta + 1\\.

  See Details for guidance on family selection.

- link:

  Link function(s) of the modeled parameters, all of which are positive.
  Either `NULL` (default), one link name for every modeled parameter
  (`link = "log"`), or a named list for some of them, such as
  `link = list(delta = "logit")`; parameters not named keep the default.
  The default is `"log"` for \\\alpha\\, \\\beta\\, \\\gamma\\,
  \\\delta\\ and \\\lambda\\.

  With linear predictor \\\eta\\ and upper bound \\s\\ (`link_scale`),
  the parameter \\\theta\\ is:

  |             |                                               |                 |
  |-------------|-----------------------------------------------|-----------------|
  | **Link**    | **Parameter**                                 | **Range**       |
  | `"log"`     | \\\theta = \exp(\eta)\\                       | \\(0, \infty)\\ |
  | `"logit"`   | \\\theta = s / (1 + \exp(-\eta))\\            | \\(0, s)\\      |
  | `"probit"`  | \\\theta = s \\ \Phi(\eta)\\                  | \\(0, s)\\      |
  | `"cauchy"`  | \\\theta = s \\ (1/2 + \arctan(\eta) / \pi)\\ | \\(0, s)\\      |
  | `"cloglog"` | \\\theta = s \\ (1 - \exp(-\exp(\eta)))\\     | \\(0, s)\\      |

  Any other link name is an error.

- link_scale:

  Upper bound \\s\\ of a parameter with a bounded link (`"logit"`,
  `"probit"`, `"cauchy"`, `"cloglog"`), which then lies in (0,
  `link_scale`); the default is 10. Either a single positive number for
  all parameters with a bounded link or a named list such as
  `link_scale = list(delta = 20)`; parameters not named keep the
  default. The `"log"` link has no scale: naming a parameter with the
  log link, or giving a single number when no parameter has a bounded
  link, is an error, and the stored scale of a parameter with the log
  link is `NA`.

- subset:

  An optional expression, evaluated in `data`, that selects the
  observations used in the fit (e.g., `subset = x1 > 0`).

- na.action:

  A function that handles missing values in the variables of any formula
  part; the default is `getOption("na.action")`, usually
  [`na.omit`](https://rdrr.io/r/stats/na.fail.html), which drops every
  row with a missing value.
  [`na.fail`](https://rdrr.io/r/stats/na.fail.html) stops with an error.
  [`na.exclude`](https://rdrr.io/r/stats/na.fail.html) drops the same
  rows as `na.omit`; fitted values and residuals are not padded with
  `NA`.

- contrasts:

  Optional list specifying contrasts for factor variables in the model.
  Format: named list where names are factor variable names and values
  are contrast specifications. See
  [`contrasts`](https://rdrr.io/r/stats/contrasts.html) and the
  `contrasts.arg` argument of
  [`model.matrix`](https://rdrr.io/r/stats/model.matrix.html).

- control:

  An object from
  [`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  with the optimizer (`method`), the starting values (`start`), the
  iteration limit and tolerance (`maxit`, `reltol`), the Hessian
  computation (`hessian`) and the verbosity (`silent`, `trace`). Default
  [`gkw_control()`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md).

- model:

  Logical. If `TRUE` (default), the model frame (the response and the
  variables of all formula parts, for the observations used in the fit)
  is returned as component `model` of the result. Set to `FALSE` to
  reduce object size; in-sample linear predictors
  (`predict(type = "link")` and their
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) panel) then
  require `x = TRUE`.

- x:

  Logical. If `TRUE`, the list of model matrices (one for each modeled
  parameter) is returned as component `x`. Default `FALSE`. Set to
  `TRUE` if you need direct access to design matrices for custom
  calculations.

- y:

  Logical. If `TRUE` (default), the response vector (after processing by
  `na.action` and `subset`) is returned as component `y`. Useful for
  residual calculations and diagnostics.

## Value

An object of class `"gkwreg"`, which is a list containing the following
components. Standard S3 methods are available for this class (see
Methods section).

**Model Specification:**

- `call`:

  The matched function call

- `formula`:

  The `formula` argument as passed in the call

- `family`:

  Character string: distribution family used

- `link`:

  Named list: link function of every modeled parameter of the family, in
  the order of `param_names`

- `link_scale`:

  Named list: link scale of every modeled parameter of the family, in
  the same order

- `param_names`:

  Character vector: names of parameters for this family

- `fixed_params`:

  Named list: parameters fixed by family definition

- `terms`:

  Named list of terms objects: `full`, the terms of the model frame, and
  one per modeled parameter for its formula part

- `levels`:

  Named list with, per modeled parameter, the levels of the factors in
  its formula part

- `contrasts`:

  Named list with, per modeled parameter, the contrasts used for the
  factors in its formula part

**Parameter Estimates:**

- `coefficients`:

  Named numeric vector: estimated regression coefficients (on link
  scale). Names follow the pattern "parameter:predictor", e.g.,
  "alpha:(Intercept)", "alpha:x1", "beta:(Intercept)", "beta:x2".

- `fitted_parameters`:

  Named list: mean over the observations of each distribution parameter
  (\\\alpha, \beta, \gamma, \delta, \lambda\\)

- `parameter_vectors`:

  Named list: observation-specific parameter values at the estimates.
  Contains vectors `alphaVec`, `betaVec`, `gammaVec`, `deltaVec`,
  `lambdaVec`, each of length `nobs`. Parameters fixed by the family
  hold their fixed value (e.g., `lambdaVec` is 1 for `"bkw"`)

**Fitted Values and Residuals:**

- `fitted.values`:

  Numeric vector: mean \\E\[Y\|X\]\\ of the fitted distribution of each
  observation, at the estimates (see
  [`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md))

- `residuals`:

  Numeric vector: response residuals (observed - fitted) for each
  observation

**Inference:**

- `vcov`:

  Variance-covariance matrix of coefficient estimates. Only present if
  `control$hessian = TRUE`. `NULL` otherwise.

- `se`:

  Numeric vector: standard errors of coefficients. Only present if
  `control$hessian = TRUE`. `NULL` otherwise.

If the standard errors cannot be computed or the Hessian is not positive
definite, `se` and `vcov` are filled with `NA` and a warning is issued.

**Model Fit Statistics:**

- `loglik`:

  Numeric: maximized log-likelihood value

- `aic`:

  Numeric: Akaike Information Criterion (AIC = -2*loglik + 2*npar)

- `bic`:

  Numeric: Bayesian Information Criterion (BIC = -2\*loglik +
  log(nobs)\*npar)

- `deviance`:

  Numeric: deviance (-2 \* loglik)

- `df.residual`:

  Integer: residual degrees of freedom (nobs - npar)

- `nobs`:

  Integer: number of observations used in fit

- `npar`:

  Integer: total number of estimated parameters

**Diagnostic Statistics:**

- `rmse`:

  Numeric: Root Mean Squared Error of response residuals

- `efron_r2`:

  Numeric: Efron's pseudo R-squared (1 - SSE/SST, where SSE = sum of
  squared errors, SST = total sum of squares)

- `mean_absolute_error`:

  Numeric: Mean Absolute Error of response residuals

**Optimization Details:**

- `convergence`:

  Logical: `TRUE` if the optimizer reported convergence and the
  log-likelihood is finite, `FALSE` otherwise. A fit with
  `convergence = FALSE` is returned with a warning

- `message`:

  Character: convergence message from optimizer

- `boundary`:

  Logical: `TRUE` if a fitted value of a modeled parameter is at the
  boundary of the parameter space: below \\10^{-6}\\ under any link;
  above \\10^{6}\\ under the log link (\\10^{30}\\ for \\\beta\\, which
  is large in regular fits with a large \\\alpha\\); above `link_scale`
  \\(1 - 10^{-6})\\ under a bounded link. Such a fit is returned with a
  warning

- `weak`:

  Named logical, one value per modeled parameter: `TRUE` if the standard
  error of its linear predictor is 20 or more for some observation, so
  that the data leave the parameter undetermined; `NA` when the standard
  errors are not available. A fit with a `TRUE` value is returned with a
  warning

- `iterations`:

  Integer: number of optimizer iterations for `method = "nlminb"`; `NA`
  for `method = "BFGS"`, because `optim` does not count iterations

- `evaluations`:

  Named integer vector: number of objective function and gradient
  evaluations (`function`, `gradient`)

- `method`:

  Character: optimization method used (e.g., "nlminb", "BFGS")

**Optional Components** (returned if requested via `model`, `x`, `y`):

- `model`:

  Data frame: the model frame of all formula parts (if `model = TRUE`)

- `x`:

  Named list: model matrices for each parameter (if `x = TRUE`)

- `y`:

  Numeric vector: the response variable (if `y = TRUE`)

**Internal:**

- `tmb_object`:

  The raw object returned by
  [`MakeADFun`](https://rdrr.io/pkg/TMB/man/MakeADFun.html). Contains
  the TMB automatic differentiation function and environment. Primarily
  for internal use and advanced debugging.

## Details

### Distribution Family Selection

The Generalized Kumaraswamy family provides a flexible hierarchy for
modeling bounded responses. Selection should be guided by:

**1. Start Simple:** Begin with two-parameter families (`"kw"` or
`"beta"`) unless you have strong reasons to use more complex models.

**2. Model Comparison:** Use information criteria (AIC, BIC) and
likelihood ratio tests to compare nested models:


      # Fit sequence of nested models
      fit_kw   <- gkwreg(y ~ x, data, family = "kw")
      fit_ekw  <- gkwreg(y ~ x, data, family = "ekw")
      fit_gkw  <- gkwreg(y ~ x, data, family = "gkw")

      # Compare via AIC
      AIC(fit_kw, fit_ekw, fit_gkw)

      # Formal test (nested models only)
      anova(fit_kw, fit_ekw, fit_gkw)

**3. Family Characteristics:**

- **Beta (beta)**: two parameters, \\\gamma\\ and \\\delta\\; fixes
  \\\alpha = \beta = \lambda = 1\\

- **Kumaraswamy (kw)**: two parameters, \\\alpha\\ and \\\beta\\; fixes
  \\\gamma = 1\\, \\\delta = 0\\, \\\lambda = 1\\; closed-form
  distribution and quantile functions

- **Exponentiated Kumaraswamy (ekw)**: adds \\\lambda\\ to kw; fixes
  \\\gamma = 1\\, \\\delta = 0\\

- **McDonald (mc)**: adds \\\lambda\\ to beta; fixes \\\alpha = \beta =
  1\\

- **Kumaraswamy-Kumaraswamy (kkw)**: adds \\\delta\\ to ekw; fixes
  \\\gamma = 1\\

- **Beta-Kumaraswamy (bkw)**: adds \\\gamma\\ and \\\delta\\ to kw;
  fixes \\\lambda = 1\\

- **Generalized Kumaraswamy (gkw)**: all five parameters

**4. Avoid Overfitting:** A family with more parameters has a
log-likelihood at least as high, which alone is not evidence of a better
model. Compare families with information criteria or with predictive
performance on held-out data.

### Formula Specification

Each formula part is the linear predictor of one modeled parameter:


      # family = "kw" models alpha and beta
      y ~ x1 + x2            # alpha ~ x1 + x2, beta ~ 1
      y ~ x1 + x2 | x3 + x4  # alpha ~ x1 + x2, beta ~ x3 + x4
      y ~ 1 | x3             # alpha ~ 1,       beta ~ x3

      # family = "beta" models gamma and delta
      y ~ x1 | x2            # gamma ~ x1, delta ~ x2

      # family = "gkw" models alpha, beta, gamma, delta and lambda
      y ~ x1 | x2 | x3 | x4 | x5

- The parts follow the modeled parameters of the family, not the fixed
  ones: for `"mc"` they are \\\gamma\\, \\\delta\\, \\\lambda\\.

- One model frame is built from all parts, so `subset` and `na.action`
  select the same observations for every parameter.

- `.` in a part stands for all variables in `data` other than the
  response: `y ~ . | .`

- Factors, interactions (`x1:x2`), and transformations (`poly(x, 2)`,
  `log(x)`) work as in [`lm`](https://rdrr.io/r/stats/lm.html).

- The design matrix of every part must have full column rank; a constant
  or collinear column is an error that names the parameter.

### Link Functions and Scales

Every distribution parameter is positive and the default link of all of
them is the log link, under which the parameter is unbounded. Under a
bounded link (logit, probit, cauchy, cloglog) the parameter is
`link_scale` times the inverse link of the linear predictor, so it lies
in (0, `link_scale`); the default bound is 10. A bounded link restricts
the model: an estimate close to `link_scale` indicates that the bound is
too small for the data.

### Optimization and Convergence

The negative log-likelihood is minimized with
[`nlminb`](https://rdrr.io/r/stats/nlminb.html) (default) or with the
BFGS method of [`optim`](https://rdrr.io/r/stats/optim.html), both using
the gradient computed by automatic differentiation; see
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md).
The responses are used as given: the log-likelihood is evaluated at
every value in (0, 1), however close to 0 or 1.

Without user-supplied starting values, the coefficients of the families
`"kw"`, `"beta"`, `"ekw"` and `"mc"` start at zero. For `"gkw"`, `"kkw"`
and `"bkw"` the log-likelihood can have several local maxima and nearly
flat directions, so the fit starts from several points and keeps the
solution with the highest log-likelihood: zero; zero with \\\delta\\ at
1 and at \\e^2\\; the estimates of the nested families (`"kw"` and
`"ekw"` for `"kkw"`, with \\\delta = 0.01\\ in place of their \\\delta =
0\\; `"kw"` and `"beta"` for `"bkw"`; `"kkw"` and `"bkw"` for `"gkw"`);
and a nested estimate with \\\delta\\ below 0.001, moved to \\\delta =
1\\. When every formula part has an intercept and the links can
represent the values that a nested family fixes, the log-likelihood of a
`"gkw"` fit is not below those of the `"kkw"` and `"bkw"` fits with the
same linear predictors for the shared parameters, links and control
settings, and that of a `"bkw"` fit not below that of the `"beta"` fit.
A solution found this way need not be the global maximum.

A warning reports each of the following: the optimizer did not converge;
the Hessian is not positive definite; a fitted parameter is at the
boundary of the parameter space (component `boundary`); the standard
error of a linear predictor is 20 or more (component `weak`). The last
two indicate that the data do not determine all parameters of the family
and that a nested family may be adequate.

If convergence issues occur:

**1. Check Data:**

- Check for extreme outliers or influential points

- Check for nearly collinear predictors

- Consider rescaling predictors to similar ranges

**2. Try the Other Optimizer:**


      fit <- gkwreg(y ~ x, data,
                    control = gkw_control(method = "BFGS"))

**3. Adjust the Iteration Limit and Tolerance:**


      fit <- gkwreg(y ~ x, data,
                    control = gkw_control(maxit = 1000, reltol = 1e-6))

**4. Provide Starting Values:**


      # Fit simpler model first, use as starting values
      fit_simple <- gkwreg(y ~ 1, data, family = "kw")
      start_vals <- list(
        alpha = c(coef(fit_simple)[1], rep(0, ncol(X_alpha) - 1)),
        beta  = c(coef(fit_simple)[2], rep(0, ncol(X_beta) - 1))
      )
      fit_complex <- gkwreg(y ~ x1 + x2 | x3 + x4, data, family = "kw",
                             control = gkw_control(start = start_vals))

**5. Simplify Model:**

- Use simpler family (e.g., "kw" instead of "gkw")

- Reduce number of predictors

- Use intercept-only for some parameters

### Standard Errors and Inference

By default, standard errors are computed via the Hessian matrix at the
MLE. This provides valid asymptotic standard errors under standard
regularity conditions.

**When Standard Errors May Be Unreliable:**

- Small sample sizes (n \< 30-50 per parameter)

- Parameters near boundaries

- Highly collinear predictors

- Mis-specified models

**Alternatives:**

- Bootstrap confidence intervals (more robust, computationally
  expensive)

- Profile likelihood intervals via `confint(..., type = "profile")` (not
  yet implemented)

- Cross-validation for predictive performance assessment

To skip Hessian computation (faster, no SEs):


      fit <- gkwreg(y ~ x, data,
                    control = gkw_control(hessian = FALSE))

### Model Diagnostics

Always check model adequacy using diagnostic plots:


      fit <- gkwreg(y ~ x, data, family = "kw")
      plot(fit)  # Four diagnostic plots

Key diagnostics:

- **Residual plots**: Check for patterns, heteroscedasticity

- **Half-normal plot**: Assess distributional adequacy

- **Observed vs fitted**: Overall fit quality

See
[`plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)
for detailed interpretation guidance.

### Computational Considerations

**Performance Tips:**

- The `"gkw"`, `"kkw"` and `"bkw"` fits start from several points,
  include the fits of their nested families and take the longest

- Beta/Kw families: Fastest, use when adequate

- Large datasets (n \> 10,000): Consider sampling for exploratory
  analysis

- TMB uses automatic differentiation: Fast gradient/Hessian computation

- Disable Hessian (`hessian = FALSE`) for faster fitting without SEs

**Memory Usage:**

- Set `model = FALSE`, `x = FALSE`, `y = FALSE` to reduce object size
  (but limits some post-fitting capabilities)

- Hessian matrix scales as O(p²) where p = number of parameters

## Methods

The following S3 methods are available for objects of class `"gkwreg"`:

**Basic Methods:**

- [`print.gkwreg`](https://evandeilton.github.io/gkwreg/reference/print.gkwreg.md):
  Print basic model information

- [`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md):
  Detailed model summary with coefficient tables, tests, and fit
  statistics

- [`coef.gkwreg`](https://evandeilton.github.io/gkwreg/reference/coef.gkwreg.md):
  Extract coefficients

- [`vcov.gkwreg`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md):
  Extract variance-covariance matrix

- [`logLik`](https://rdrr.io/r/stats/logLik.html): Extract
  log-likelihood

- [`AIC`](https://rdrr.io/r/stats/AIC.html),
  [`BIC`](https://rdrr.io/r/stats/AIC.html): Information criteria

**Prediction and Fitted Values:**

- [`fitted.gkwreg`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md):
  Extract fitted values

- [`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md):
  Response, quantile, Cox-Snell and Pearson residuals

- [`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md):
  Means, variances, parameters, densities, probabilities and quantiles,
  in-sample or for new data

**Inference:**

- [`confint.gkwreg`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md):
  Confidence intervals for parameters

- [`anova.gkwreg`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md):
  Compare nested models via likelihood ratio tests

**Diagnostics:**

- [`plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md):
  Diagnostic plots

## References

**Generalized Kumaraswamy Distribution:**

Cordeiro, G. M., & de Castro, M. (2011). A new family of generalized
distributions. *Journal of Statistical Computation and Simulation*,
**81**(7), 883-898.
[doi:10.1080/00949650903530745](https://doi.org/10.1080/00949650903530745)

**Kumaraswamy Distribution:**

Kumaraswamy, P. (1980). A generalized probability density function for
double-bounded random processes. *Journal of Hydrology*, **46**(1-2),
79-88.
[doi:10.1016/0022-1694(80)90036-0](https://doi.org/10.1016/0022-1694%2880%2990036-0)

Jones, M. C. (2009). Kumaraswamy's distribution: A beta-type
distribution with some tractability advantages. *Statistical
Methodology*, **6**(1), 70-81.
[doi:10.1016/j.stamet.2008.04.001](https://doi.org/10.1016/j.stamet.2008.04.001)

**Beta Regression:**

Ferrari, S. L. P., & Cribari-Neto, F. (2004). Beta regression for
modelling rates and proportions. *Journal of Applied Statistics*,
**31**(7), 799-815.
[doi:10.1080/0266476042000214501](https://doi.org/10.1080/0266476042000214501)

Smithson, M., & Verkuilen, J. (2006). A better lemon squeezer?
Maximum-likelihood regression with beta-distributed dependent variables.
*Psychological Methods*, **11**(1), 54-71.
[doi:10.1037/1082-989X.11.1.54](https://doi.org/10.1037/1082-989X.11.1.54)

**Template Model Builder (TMB):**

Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M.
(2016). TMB: Automatic Differentiation and Laplace Approximation.
*Journal of Statistical Software*, **70**(5), 1-21.
[doi:10.18637/jss.v070.i05](https://doi.org/10.18637/jss.v070.i05)

**Related Software:**

Zeileis, A., & Croissant, Y. (2010). Extended Model Formulas in R:
Multiple Parts and Multiple Responses. *Journal of Statistical
Software*, **34**(1), 1-13.
[doi:10.18637/jss.v034.i01](https://doi.org/10.18637/jss.v034.i01)

## See also

**Control and Inference:**
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
for fitting control parameters,
[`confint.gkwreg`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md)
for confidence intervals,
[`anova.gkwreg`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md)
for model comparison

**Methods:**
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md),
[`coef.gkwreg`](https://evandeilton.github.io/gkwreg/reference/coef.gkwreg.md),
[`vcov.gkwreg`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md),
[`fitted.gkwreg`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md),
[`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md),
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)

**Distributions:**
[`dgkw`](https://evandeilton.github.io/gkwdist/reference/dgkw.html),
[`pgkw`](https://evandeilton.github.io/gkwdist/reference/pgkw.html),
[`qgkw`](https://evandeilton.github.io/gkwdist/reference/qgkw.html),
[`rgkw`](https://evandeilton.github.io/gkwdist/reference/rgkw.html) for
the GKw distribution family functions

**Related Packages:**
[`betareg`](https://rdrr.io/pkg/betareg/man/betareg.html) for
traditional beta regression,
[`Formula`](https://rdrr.io/pkg/Formula/man/Formula.html) for extended
formula interface,
[`MakeADFun`](https://rdrr.io/pkg/TMB/man/MakeADFun.html) for TMB
functionality

## Author

Lopes, J. E.

Maintainer: Lopes, J. E.

## Examples

``` r
# \donttest{
# SECTION 1: Basic Usage - Getting Started
# Load packages and data
library(gkwreg)
library(gkwdist)
data(GasolineYield)

# Example 1.1: Simplest possible model (intercept-only, all defaults)
fit_basic <- gkwreg(yield ~ 1, data = GasolineYield, family = "kw")
summary(fit_basic)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = yield ~ 1, data = GasolineYield, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.1687 -0.0802 -0.0187 -0.0001  0.0738  0.2603 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)   0.6342     0.1538   4.124 3.73e-05 ***
#> beta:(Intercept)    2.7951     0.4319   6.472 9.68e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                    2.5 % 97.5 %
#> alpha:(Intercept) 0.3328 0.9356
#> beta:(Intercept)  1.9486 3.6416
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.886
#> beta: 16.36
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 2 
#> Residual degrees of freedom: 30 
#> Log-likelihood: 28.51 
#> AIC: -53.02 
#> BIC: -50.09 
#> RMSE: 0.1055 
#> Efron's R2: -1.524e-06 
#> Mean Absolute Error: 0.09087 
#> 
#> Convergence status: Successful 
#> Iterations: 11 
#> 

# Example 1.2: Model with predictors (uses all defaults)
# Default: family = "gkw", method = "nlminb", hessian = TRUE
fit_default <- gkwreg(yield ~ batch + temp, data = GasolineYield)
#> Warning: Optimizer did not converge: iteration limit reached without convergence (10).
#>   Estimates and inference may be unreliable.
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, delta).
#>   Estimates and inference may be unreliable.
summary(fit_default)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: gkw 
#> 
#> Call:
#> gkwreg(formula = yield ~ batch + temp, data = GasolineYield)
#> 
#> Residuals:
#>    Min     1Q Median   Mean     3Q    Max 
#>     NA     NA     NA    NaN     NA     NA 
#> 
#> Coefficients:
#>                      Estimate Std. Error z value Pr(>|z|)
#> alpha:(Intercept)     5.49389        NaN     NaN      NaN
#> alpha:batch1          0.82414        NaN     NaN      NaN
#> alpha:batch2          0.57282        NaN     NaN      NaN
#> alpha:batch3          0.68196        NaN     NaN      NaN
#> alpha:batch4          0.43390        NaN     NaN      NaN
#> alpha:batch5          0.51528        NaN     NaN      NaN
#> alpha:batch6          0.41864        NaN     NaN      NaN
#> alpha:batch7          0.20899        NaN     NaN      NaN
#> alpha:batch8          0.18061        NaN     NaN      NaN
#> alpha:batch9          0.12243        NaN     NaN      NaN
#> alpha:temp            0.00527        NaN     NaN      NaN
#> beta:(Intercept)   3422.77883        NaN     NaN      NaN
#> gamma:(Intercept)    -8.47787        NaN     NaN      NaN
#> delta:(Intercept)   395.75180        NaN     NaN      NaN
#> lambda:(Intercept)    3.42636        NaN     NaN      NaN
#> 
#> Confidence intervals (95%):
#>                    2.5 % 97.5 %
#> alpha:(Intercept)    NaN    NaN
#> alpha:batch1         NaN    NaN
#> alpha:batch2         NaN    NaN
#> alpha:batch3         NaN    NaN
#> alpha:batch4         NaN    NaN
#> alpha:batch5         NaN    NaN
#> alpha:batch6         NaN    NaN
#> alpha:batch7         NaN    NaN
#> alpha:batch8         NaN    NaN
#> alpha:batch9         NaN    NaN
#> alpha:temp           NaN    NaN
#> beta:(Intercept)     NaN    NaN
#> gamma:(Intercept)    NaN    NaN
#> delta:(Intercept)    NaN    NaN
#> lambda:(Intercept)   NaN    NaN
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> gamma: log
#> delta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 2247
#> beta: Inf
#> gamma: 0.000208
#> delta: 7.461e+171
#> lambda: 30.76
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 15 
#> Residual degrees of freedom: 17 
#> Log-likelihood: 109.2 
#> AIC: -188.3 
#> BIC: -166.4 
#> RMSE: NaN 
#> Efron's R2: 1 
#> Mean Absolute Error: NaN 
#> 
#> Convergence status: Failed 
#> Iterations: 500 
#> 

# Example 1.3: Kumaraswamy model (two-parameter family)
# Default link functions: log for both alpha and beta
fit_kw <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0279 -0.0078  0.0037  0.0001  0.0098  0.0200 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.668859   0.169274   3.951 7.77e-05 ***
#> alpha:batch1       0.838084   0.031232  26.834  < 2e-16 ***
#> alpha:batch2       0.591330   0.032832  18.011  < 2e-16 ***
#> alpha:batch3       0.710300   0.030420  23.349  < 2e-16 ***
#> alpha:batch4       0.466712   0.028574  16.334  < 2e-16 ***
#> alpha:batch5       0.520231   0.028490  18.260  < 2e-16 ***
#> alpha:batch6       0.449836   0.029642  15.176  < 2e-16 ***
#> alpha:batch7       0.224711   0.027308   8.229  < 2e-16 ***
#> alpha:batch8       0.203218   0.028789   7.059 1.68e-12 ***
#> alpha:batch9       0.141716   0.032193   4.402 1.07e-05 ***
#> alpha:temp         0.005282   0.000124  42.592  < 2e-16 ***
#> beta:(Intercept)  28.865181   4.384357   6.584 4.59e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.3371  1.0006
#> alpha:batch1       0.7769  0.8993
#> alpha:batch2       0.5270  0.6557
#> alpha:batch3       0.6507  0.7699
#> alpha:batch4       0.4107  0.5227
#> alpha:batch5       0.4644  0.5761
#> alpha:batch6       0.3917  0.5079
#> alpha:batch7       0.1712  0.2782
#> alpha:batch8       0.1468  0.2596
#> alpha:batch9       0.0786  0.2048
#> alpha:temp         0.0050  0.0055
#> beta:(Intercept)  20.2720 37.4584
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 18.46
#> beta: 3.435e+12
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 12 
#> Residual degrees of freedom: 20 
#> Log-likelihood: 96.97 
#> AIC: -169.9 
#> BIC: -152.3 
#> RMSE: 0.01275 
#> Efron's R2: 0.9854 
#> Mean Absolute Error: 0.01043 
#> 
#> Convergence status: Successful 
#> Iterations: 69 
#> 

par(mfrow = c(2, 2))
plot(fit_kw, ask = FALSE)


# Example 1.4: Beta model for comparison
# Default links: log for gamma and delta
fit_beta <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "beta")

# Compare models using AIC/BIC
AIC(fit_kw, fit_beta)
#>          df       AIC
#> fit_kw   12 -169.9361
#> fit_beta 12 -145.8758
BIC(fit_kw, fit_beta)
#>          df       BIC
#> fit_kw   12 -152.3472
#> fit_beta 12 -128.2870

# SECTION 2: Using gkw_control() for Customization

# Example 2.1: Change optimization method to BFGS
fit_bfgs <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(method = "BFGS")
)
summary(fit_bfgs)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw", control = gkw_control(method = "BFGS"))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0279 -0.0078  0.0037  0.0001  0.0098  0.0200 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.668859   0.169273   3.951 7.77e-05 ***
#> alpha:batch1       0.838084   0.031232  26.834  < 2e-16 ***
#> alpha:batch2       0.591330   0.032832  18.011  < 2e-16 ***
#> alpha:batch3       0.710299   0.030420  23.349  < 2e-16 ***
#> alpha:batch4       0.466712   0.028574  16.334  < 2e-16 ***
#> alpha:batch5       0.520231   0.028490  18.260  < 2e-16 ***
#> alpha:batch6       0.449836   0.029642  15.176  < 2e-16 ***
#> alpha:batch7       0.224711   0.027308   8.229  < 2e-16 ***
#> alpha:batch8       0.203217   0.028789   7.059 1.68e-12 ***
#> alpha:batch9       0.141716   0.032193   4.402 1.07e-05 ***
#> alpha:temp         0.005282   0.000124  42.592  < 2e-16 ***
#> beta:(Intercept)  28.865198   4.384307   6.584 4.59e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.3371  1.0006
#> alpha:batch1       0.7769  0.8993
#> alpha:batch2       0.5270  0.6557
#> alpha:batch3       0.6507  0.7699
#> alpha:batch4       0.4107  0.5227
#> alpha:batch5       0.4644  0.5761
#> alpha:batch6       0.3917  0.5079
#> alpha:batch7       0.1712  0.2782
#> alpha:batch8       0.1468  0.2596
#> alpha:batch9       0.0786  0.2048
#> alpha:temp         0.0050  0.0055
#> beta:(Intercept)  20.2721 37.4583
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 18.46
#> beta: 3.436e+12
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 12 
#> Residual degrees of freedom: 20 
#> Log-likelihood: 96.97 
#> AIC: -169.9 
#> BIC: -152.3 
#> RMSE: 0.01275 
#> Efron's R2: 0.9854 
#> Mean Absolute Error: 0.01043 
#> 
#> Convergence status: Successful 
#> 

# Example 2.2: Increase iterations and enable verbose output
fit_verbose <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(
    method = "nlminb",
    maxit = 1000,
    silent = FALSE, # Show optimization progress
    trace = 1 # Print iteration details
  )
)
#> Optimizing with nlminb...
#> outer mgc:  7535.888 
#>   0:-4.4408921e-16:  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000
#> outer mgc:  3565.547 
#>   1:    -3.1762653: -1.00222e-05 -5.61650e-07 -1.11977e-06 -9.70450e-07 -1.16355e-06 -5.07876e-07 -7.17015e-07 -2.10972e-06 -1.11463e-06 -5.54390e-07 -0.00292743 9.59638e-06
#> outer mgc:  1111.685 
#>   2:    -5.4750758: -0.000542138 0.000124442 -0.000157858 -0.000114386 -4.89802e-05 0.000116465 3.30109e-05 -0.000377733 -8.20327e-05 2.82446e-05 -0.00198175 0.00268802
#> outer mgc:  290.6101 
#>   3:    -5.7046319: -0.00100229 0.000215327 -0.000297198 -0.000219310 -9.40784e-05 0.000212070 5.86950e-05 -0.000690723 -0.000145212 5.80400e-05 -0.00154831 0.00551946
#> outer mgc:  23100.22 
#>   4:    -17.897760: -0.336244 0.0685158 -0.101024 -0.0755108 -0.0324699 0.0702351 0.0190446 -0.229642 -0.0471001 0.0209206 0.00348035  1.97474
#> outer mgc:  13725.27 
#>   5:    -18.841987: -0.826725  1.34677 0.321885 0.619597 0.122037 0.124902 0.00742645 -0.339871 -0.714364 -0.626550 0.00359743  2.76970
#> outer mgc:  12916.53 
#>   6:    -38.308401: -1.39946 0.707583 0.352301 0.559926 0.212225 0.223005 0.151351 -0.0584975 -0.332238 -0.527660 0.00521265  2.82896
#> outer mgc:  127.6348 
#>   7:    -41.026576: -1.39946 0.707583 0.352301 0.559926 0.212225 0.223005 0.151351 -0.0584973 -0.332238 -0.527659 0.00563977  2.82896
#> outer mgc:  568.8036 
#>   8:    -44.127485: -1.32690 0.749092 0.429945 0.530182 0.231823 0.196189 0.187368 -0.0200390 -0.0747113 -0.216956 0.00533224  2.93217
#> outer mgc:  2947.148 
#>   9:    -47.298451: -1.08844 0.680116 0.508789 0.659179 0.567423 0.585014 0.497153 0.327204 0.129716 0.278109 0.00439432  3.35510
#> outer mgc:  2408.206 
#>  10:    -48.984572: -1.24766 0.740474 0.570429 0.718279 0.552604 0.741465 0.645366 0.369203 0.359780 0.263040 0.00478331  3.57546
#> outer mgc:  2087.385 
#>  11:    -50.410846: -1.50530 0.768989 0.714765 0.782743 0.679225 0.665330 0.633104 0.461618 0.444227 0.282272 0.00545779  3.81257
#> outer mgc:  2170.31 
#>  12:    -50.886709: -1.59948 0.783209 0.713124 0.827970 0.606519 0.657358 0.632893 0.471834 0.390268 0.366970 0.00586827  3.88339
#> outer mgc:  2985.896 
#>  13:    -51.961891: -1.58756 0.838772 0.701898 0.784678 0.664999 0.672726 0.635000 0.349451 0.394783 0.378131 0.00590885  3.97093
#> outer mgc:  7942.741 
#>  14:    -53.155832: -1.50144 0.894527 0.728478 0.782060 0.642769 0.648952 0.619464 0.349459 0.430215 0.331119 0.00553951  4.09612
#> outer mgc:  3534.847 
#>  15:    -54.511042: -1.40383 0.929401 0.751323 0.783077 0.636077 0.618073 0.602406 0.349478 0.474732 0.266261 0.00551995  4.20983
#> outer mgc:  787.3843 
#>  16:    -56.438479: -1.19504 0.943712 0.683864 0.827285 0.573859 0.511067 0.548147 0.262845 0.482722 0.173299 0.00521441  4.58669
#> outer mgc:  909.0709 
#>  17:    -57.924158: -1.03473 0.996221 0.695945 0.658492 0.472318 0.498254 0.463478 0.247304 0.408979 0.109177 0.00506696  4.96388
#> outer mgc:  5636.054 
#>  18:    -59.911053: -0.936098 0.943147 0.682921 0.648878 0.376652 0.461502 0.450671 0.128471 0.269091 0.130925 0.00521659  5.37518
#> outer mgc:  6073.414 
#>  19:    -60.735671: -0.899343 0.990220 0.440070 0.628592 0.366822 0.431375 0.369072 0.149544 0.198615 0.149729 0.00539489  5.76302
#> outer mgc:  31432.48 
#>  20:    -60.887329: -0.827300 0.965331 0.476355 0.661360 0.426697 0.461132 0.347555 0.166982 0.159640 0.116905 0.00510011  6.22211
#> outer mgc:  1688.891 
#>  21:    -65.271860: -0.795467 0.966191 0.484015 0.644953 0.456436 0.422647 0.426713 0.191099 0.139341 0.0992394 0.00530678  6.43524
#> outer mgc:  4456.319 
#>  22:    -65.732566: -0.788152 0.956348 0.497827 0.668669 0.460767 0.461819 0.370904 0.185901 0.151923 0.103024 0.00532206  6.49201
#> outer mgc:  6730.017 
#>  23:    -66.210658: -0.777500 0.953471 0.507644 0.675016 0.470686 0.467713 0.375967 0.193151 0.155315 0.103340 0.00523944  6.58428
#> outer mgc:  191.711 
#>  24:    -71.097444: -0.661145 0.925017 0.608318 0.739737 0.569548 0.526853 0.436046 0.269677 0.196316 0.113898 0.00519899  7.58582
#> outer mgc:  14571.87 
#>  25:    -74.637788: -0.593259 0.869990 0.687425 0.787890 0.573949 0.579241 0.513505 0.319943 0.304593 0.207060 0.00528871  8.58999
#> outer mgc:  31724.44 
#>  26:    -75.048644: -0.612096 0.917405 0.737495 0.843439 0.552862 0.621887 0.579039 0.322857 0.216232 0.146709 0.00569768  9.60491
#> outer mgc:  27026.07 
#>  27:    -76.708212: -0.227809 0.716874 0.568167 0.589235 0.421404 0.419567 0.433859 0.139325 0.101472 0.0900033 0.00521025  10.4085
#> outer mgc:  4473.085 
#>  28:    -77.800332: -0.227810 0.716874 0.568167 0.589235 0.421404 0.419567 0.433859 0.139325 0.101472 0.0900033 0.00511852  10.4085
#> outer mgc:  473.0606 
#>  29:    -77.826880: -0.227812 0.716897 0.568178 0.589248 0.421417 0.419576 0.433870 0.139339 0.101491 0.0900283 0.00513153  10.4086
#> outer mgc:  3879.697 
#>  30:    -79.541851: -0.239875 0.842838 0.627843 0.658815 0.490793 0.463435 0.493494 0.213819 0.206383 0.225428 0.00505174  10.8243
#> outer mgc:  4707.95 
#>  31:    -81.962649: -0.265654 0.867329 0.602159 0.703744 0.509800 0.503421 0.489178 0.246288 0.287160 0.187783 0.00518099  11.3013
#> outer mgc:  5693.534 
#>  32:    -83.433199: -0.259863 0.911423 0.644728 0.811648 0.532317 0.586704 0.494051 0.327633 0.276397 0.261514 0.00530046  12.2680
#> outer mgc:  34064.64 
#>  33:    -84.610057: -0.271038 0.931165 0.686004 0.820201 0.549463 0.578146 0.500183 0.298553 0.265438 0.180283 0.00561089  13.2475
#> outer mgc:  16255.46 
#>  34:    -86.062118: -0.185454 0.912818 0.645093 0.784039 0.517672 0.584552 0.508778 0.277800 0.248677 0.151032 0.00540042  13.3660
#> outer mgc:  21042.27 
#>  35:    -86.663026: -0.184855 0.882202 0.622649 0.753164 0.499912 0.532804 0.478539 0.270227 0.217009 0.149593 0.00543205  13.5074
#> outer mgc:  1839.269 
#>  36:    -87.367033: -0.151601 0.874457 0.612567 0.744958 0.498289 0.532009 0.477908 0.265579 0.216445 0.153800 0.00541274  13.6686
#> outer mgc:  297.4252 
#>  37:    -88.391517: -0.0467861 0.860037 0.606244 0.729249 0.503411 0.545634 0.484107 0.250079 0.230530 0.176638 0.00523985  14.3207
#> outer mgc:  9893.313 
#>  38:    -89.013540: 0.0411394 0.843072 0.599294 0.715244 0.474707 0.526416 0.474480 0.246175 0.229259 0.160214 0.00516320  14.9749
#> outer mgc:  21764.08 
#>  39:    -89.708512: 0.0703124 0.853269 0.604817 0.714854 0.486481 0.535921 0.486721 0.248603 0.227662 0.164776 0.00520159  15.6356
#> outer mgc:  24571.28 
#>  40:    -90.319352: 0.115235 0.846996 0.595263 0.730775 0.484709 0.521359 0.478269 0.225258 0.216351 0.156403 0.00521460  16.2947
#> outer mgc:  31752.37 
#>  41:    -91.756798: 0.152219 0.857917 0.620398 0.722342 0.487593 0.533717 0.470510 0.227342 0.217095 0.157274 0.00532636  17.6172
#> outer mgc:  7780.534 
#>  42:    -92.990935: 0.198659 0.857026 0.609321 0.720165 0.503195 0.523306 0.475677 0.248479 0.208759 0.151475 0.00530557  18.5008
#> outer mgc:  2522.188 
#>  43:    -93.467407: 0.210614 0.858896 0.606508 0.726764 0.491260 0.527151 0.487477 0.248549 0.213679 0.165395 0.00533544  19.0129
#> outer mgc:  27545.11 
#>  44:    -94.252994: 0.352262 0.849165 0.578975 0.715470 0.463682 0.524984 0.450210 0.236693 0.208547 0.151194 0.00527098  20.9490
#> outer mgc:  1862.669 
#>  45:    -94.873511: 0.368304 0.855217 0.605207 0.729444 0.470694 0.532888 0.449952 0.237642 0.221014 0.147929 0.00526815  21.5364
#> outer mgc:  15847.29 
#>  46:    -95.233723: 0.389344 0.851090 0.615382 0.732667 0.477094 0.530594 0.462035 0.238553 0.222949 0.148111 0.00528597  22.1244
#> outer mgc:  2399.81 
#>  47:    -95.611445: 0.426960 0.834943 0.600614 0.706622 0.469644 0.515023 0.452949 0.216775 0.198737 0.137614 0.00528745  22.7096
#> outer mgc:  19626.11 
#>  48:    -95.976405: 0.460439 0.853331 0.604065 0.716006 0.488957 0.521917 0.463069 0.231895 0.209976 0.151808 0.00531888  23.9207
#> outer mgc:  8152.893 
#>  49:    -95.997106: 0.492773 0.840670 0.595154 0.725688 0.481103 0.531748 0.467059 0.245163 0.204229 0.144813 0.00531321  24.6961
#> outer mgc:  14883.22 
#>  50:    -96.321192: 0.522522 0.839953 0.592797 0.718702 0.469319 0.523347 0.462462 0.238555 0.204576 0.143192 0.00528786  25.0829
#> outer mgc:  3163.177 
#>  51:    -96.480633: 0.519760 0.842216 0.593286 0.716889 0.471834 0.521051 0.460084 0.234347 0.212143 0.145973 0.00528347  25.0610
#> outer mgc:  4881.9 
#>  52:    -96.624561: 0.539589 0.842331 0.595247 0.715082 0.472570 0.523288 0.453228 0.227372 0.209268 0.147353 0.00528471  25.5021
#> outer mgc:  6115.239 
#>  53:    -96.706067: 0.554646 0.845723 0.597485 0.714574 0.472561 0.522255 0.454724 0.227545 0.206799 0.146052 0.00529135  25.9434
#> outer mgc:  12072.54 
#>  54:    -96.755027: 0.574689 0.842702 0.595607 0.711815 0.470460 0.519720 0.452301 0.226376 0.206279 0.143844 0.00529022  26.3846
#> outer mgc:  8035.123 
#>  55:    -96.824175: 0.593487 0.841741 0.595721 0.711614 0.469076 0.519858 0.452203 0.226854 0.204380 0.145622 0.00528345  26.8258
#> outer mgc:  7421.242 
#>  56:    -96.887101: 0.627523 0.840424 0.591332 0.710284 0.465973 0.521057 0.451750 0.223636 0.203169 0.136878 0.00528505  27.7084
#> outer mgc:  2230.245 
#>  57:    -96.938240: 0.641806 0.839008 0.593188 0.712061 0.467993 0.517766 0.449663 0.226118 0.202226 0.141613 0.00530268  28.3024
#> outer mgc:  3000.113 
#>  58:    -96.956532: 0.653510 0.838419 0.592530 0.711222 0.468861 0.520376 0.451017 0.226695 0.204299 0.143883 0.00528571  28.4863
#> outer mgc:  4239.321 
#>  59:    -96.960295: 0.658733 0.837615 0.590756 0.709652 0.466287 0.520391 0.449369 0.224261 0.203043 0.141319 0.00527633  28.5257
#> outer mgc:  1186.537 
#>  60:    -96.963866: 0.660056 0.837705 0.590773 0.709801 0.466234 0.520365 0.449382 0.224183 0.203018 0.141333 0.00527845  28.5658
#> outer mgc:  307.9976 
#>  61:    -96.966977: 0.662047 0.838637 0.591971 0.710699 0.467194 0.520710 0.450593 0.225142 0.203768 0.142105 0.00528283  28.6903
#> outer mgc:  96.44703 
#>  62:    -96.967805: 0.667068 0.838286 0.591397 0.710614 0.466946 0.520157 0.450030 0.224797 0.203293 0.141772 0.00528191  28.8147
#> outer mgc:  132.6553 
#>  63:    -96.968008: 0.668559 0.838119 0.591329 0.710257 0.466717 0.520178 0.449785 0.224736 0.203154 0.141684 0.00528220  28.8564
#> outer mgc:  1.749289 
#>  64:    -96.968014: 0.668982 0.838058 0.591321 0.710323 0.466653 0.520238 0.449847 0.224646 0.203216 0.141745 0.00528217  28.8687
#> outer mgc:  11.32569 
#>  65:    -96.968026: 0.668856 0.838069 0.591330 0.710298 0.466721 0.520232 0.449837 0.224717 0.203228 0.141708 0.00528210  28.8649
#> outer mgc:  3.286132 
#>  66:    -96.968027: 0.668844 0.838098 0.591329 0.710302 0.466714 0.520235 0.449836 0.224715 0.203215 0.141721 0.00528215  28.8650
#> outer mgc:  2.002042 
#>  67:    -96.968027: 0.668857 0.838087 0.591330 0.710299 0.466711 0.520231 0.449836 0.224711 0.203216 0.141717 0.00528214  28.8652
#> outer mgc:  0.7721767 
#>  68:    -96.968027: 0.668858 0.838084 0.591329 0.710300 0.466712 0.520231 0.449836 0.224711 0.203218 0.141716 0.00528213  28.8652
#> outer mgc:  0.3328697 
#>  69:    -96.968027: 0.668859 0.838084 0.591330 0.710300 0.466712 0.520231 0.449836 0.224711 0.203218 0.141716 0.00528213  28.8652
#> Computing standard errors...
#> outer mgc:  0.3328697 

# Example 2.3: Fast fitting without standard errors
# Useful for model exploration or large datasets
fit_fast <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(hessian = FALSE)
)
# Note: Cannot compute confint() without hessian
coef(fit_fast) # Point estimates still available
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>       0.668858679       0.838083862       0.591329576       0.710299635 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>       0.466711944       0.520230915       0.449836006       0.224710865 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>       0.203217741       0.141715936       0.005282135      28.865181062 

# Example 2.4: Custom convergence tolerances
fit_tight <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(
    reltol = 1e-10, # Tighter convergence
    maxit = 2000 # More iterations allowed
  )
)

# SECTION 3: Advanced Formula Specifications

# Example 3.1: Different predictors for different parameters
# alpha depends on batch, beta depends on temp
fit_diff <- gkwreg(
  yield ~ batch | temp,
  data = GasolineYield,
  family = "kw"
)
summary(fit_diff)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = yield ~ batch | temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0784 -0.0130  0.0032 -0.0035  0.0165  0.0283 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.88007    0.15886  11.835  < 2e-16 ***
#> alpha:batch1       0.86278    0.05705  15.123  < 2e-16 ***
#> alpha:batch2       0.60798    0.05791  10.500  < 2e-16 ***
#> alpha:batch3       0.75730    0.05716  13.248  < 2e-16 ***
#> alpha:batch4       0.51460    0.05684   9.054  < 2e-16 ***
#> alpha:batch5       0.51945    0.06022   8.625  < 2e-16 ***
#> alpha:batch6       0.49750    0.05940   8.376  < 2e-16 ***
#> alpha:batch7       0.25303    0.05720   4.424 9.69e-06 ***
#> alpha:batch8       0.20447    0.06019   3.397 0.000681 ***
#> alpha:batch9       0.20745    0.06819   3.042 0.002350 ** 
#> beta:(Intercept)  51.67531    7.88005   6.558 5.46e-11 ***
#> beta:temp         -0.10076    0.01591  -6.333 2.41e-10 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.5687  2.1914
#> alpha:batch1       0.7510  0.9746
#> alpha:batch2       0.4945  0.7215
#> alpha:batch3       0.6453  0.8693
#> alpha:batch4       0.4032  0.6260
#> alpha:batch5       0.4014  0.6375
#> alpha:batch6       0.3811  0.6139
#> alpha:batch7       0.1409  0.3651
#> alpha:batch8       0.0865  0.3224
#> alpha:batch9       0.0738  0.3411
#> beta:(Intercept)  36.2307 67.1199
#> beta:temp         -0.1319 -0.0696
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 10.72
#> beta: 1.73e+12
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 12 
#> Residual degrees of freedom: 20 
#> Log-likelihood: 80.49 
#> AIC: -137 
#> BIC: -119.4 
#> RMSE: 0.02955 
#> Efron's R2: 0.9216 
#> Mean Absolute Error: 0.02194 
#> 
#> Convergence status: Successful 
#> Iterations: 57 
#> 

# Example 3.2: Intercept-only for one parameter
# alpha varies with predictors, beta is constant
fit_partial <- gkwreg(
  yield ~ batch + temp | 1,
  data = GasolineYield,
  family = "kw"
)

# Example 3.3: Complex model with interactions
fit_interact <- gkwreg(
  yield ~ batch * temp | temp + I(temp^2),
  data = GasolineYield,
  family = "kw"
)
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta).
#>   Estimates and inference may be unreliable.

# SECTION 4: Working with Different Families

# Example 4.1: Fit multiple families and compare
families <- c("beta", "kw", "ekw", "bkw", "gkw")
fits <- lapply(families, function(fam) {
  gkwreg(yield ~ batch + temp, data = GasolineYield, family = fam)
})
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (lambda).
#>   Estimates and inference may be unreliable.
#> Warning: Optimizer did not converge: iteration limit reached without convergence (10).
#>   Estimates and inference may be unreliable.
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, delta).
#>   Estimates and inference may be unreliable.
#> Warning: Optimizer did not converge: iteration limit reached without convergence (10).
#>   Estimates and inference may be unreliable.
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, delta).
#>   Estimates and inference may be unreliable.
names(fits) <- families

# Compare via information criteria
comparison <- data.frame(
  Family = families,
  LogLik = sapply(fits, logLik),
  AIC = sapply(fits, AIC),
  BIC = sapply(fits, BIC),
  npar = sapply(fits, function(x) x$npar)
)
print(comparison)
#>      Family    LogLik       AIC       BIC npar
#> beta   beta  84.93791 -145.8758 -128.2870   12
#> kw       kw  96.96803 -169.9361 -152.3472   12
#> ekw     ekw  97.36506 -168.7301 -149.6755   13
#> bkw     bkw 108.36200 -188.7240 -168.2037   14
#> gkw     gkw 109.17091 -188.3418 -166.3558   15

# Example 4.2: Formal nested model testing
fit_kw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
fit_ekw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "ekw")
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (lambda).
#>   Estimates and inference may be unreliable.
fit_gkw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "gkw")
#> Warning: Optimizer did not converge: iteration limit reached without convergence (10).
#>   Estimates and inference may be unreliable.
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, delta).
#>   Estimates and inference may be unreliable.
anova(fit_kw, fit_ekw, fit_gkw)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ batch + temp
#> Model 2: yield ~ batch + temp
#> Model 3: yield ~ batch + temp
#> 
#>         Resid. Df Resid. Dev Df Deviance Pr(>Chi)    
#> fit_kw   20.00000 -193.93605                         
#> fit_ekw  19.00000 -194.73011  1  0.79406  0.37288    
#> fit_gkw  17.00000 -218.34181  2 23.61170  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# SECTION 5: Link Functions and Scales

# Example 5.1: A bounded link for one parameter
# alpha in (0, 10), beta with the default log link
fit_links <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  link = list(alpha = "logit")
)

# Example 5.2: Upper bound of a bounded link
# alpha in (0, 50)
fit_scale <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  link = list(alpha = "logit"),
  link_scale = list(alpha = 50)
)

# Example 5.3: Uniform link for all parameters
fit_uniform <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  link = "log" # Single string applied to all
)

# SECTION 6: Prediction and Inference

# Fit model for prediction examples
fit <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")

# Example 6.1: Confidence intervals at different levels
confint(fit, level = 0.95) # 95% CI
#>                          2.5 %       97.5 %
#> alpha:(Intercept)  0.337086686  1.000630672
#> alpha:batch1       0.776869314  0.899298410
#> alpha:batch2       0.526980916  0.655678237
#> alpha:batch3       0.650676668  0.769922601
#> alpha:batch4       0.410708537  0.522715352
#> alpha:batch5       0.464390534  0.576071296
#> alpha:batch6       0.391739804  0.507932208
#> alpha:batch7       0.171187354  0.278234376
#> alpha:batch8       0.146793109  0.259642372
#> alpha:batch9       0.078619359  0.204812514
#> alpha:temp         0.005039065  0.005525205
#> beta:(Intercept)  20.271999177 37.458362946
confint(fit, level = 0.90) # 90% CI
#>                            5 %         95 %
#> alpha:(Intercept)  0.390426845  0.947290512
#> alpha:batch1       0.786710994  0.889456730
#> alpha:batch2       0.537326478  0.645332675
#> alpha:batch3       0.660262464  0.760336806
#> alpha:batch4       0.419712403  0.513711486
#> alpha:batch5       0.473368190  0.567093640
#> alpha:batch6       0.401080136  0.498591875
#> alpha:batch7       0.179792519  0.269629212
#> alpha:batch8       0.155864697  0.250570784
#> alpha:batch9       0.088763619  0.194668253
#> alpha:temp         0.005078144  0.005486126
#> beta:(Intercept)  21.653555491 36.076806633
confint(fit, level = 0.99) # 99% CI
#>                          0.5 %       99.5 %
#> alpha:(Intercept)  0.232836370  1.104880987
#> alpha:batch1       0.757634309  0.918533415
#> alpha:batch2       0.506761101  0.675898051
#> alpha:batch3       0.631941774  0.788657495
#> alpha:batch4       0.393110991  0.540312898
#> alpha:batch5       0.446844215  0.593617615
#> alpha:batch6       0.373484654  0.526187357
#> alpha:batch7       0.154369048  0.295052682
#> alpha:batch8       0.129063205  0.277372277
#> alpha:batch9       0.058792977  0.224638896
#> alpha:temp         0.004962686  0.005601583
#> beta:(Intercept)  17.571825733 40.158536390

# SECTION 7: Diagnostic Plots and Model Checking

fit <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")

# Example 7.1: All diagnostic plots (default)
par(mfrow = c(2, 2))
plot(fit, ask = FALSE)

# Example 7.2: Select specific plots
par(mfrow = c(3, 1))
plot(fit, which = c(1, 2, 3)) # Residuals, Half-normal


# Example 7.3: Using ggplot2 for modern graphics
if (requireNamespace("ggplot2", quietly = TRUE) &&
  requireNamespace("gridExtra", quietly = TRUE)) {
  plot(fit, use_ggplot = TRUE, arrange_plots = TRUE)
}


# Example 7.4: Customized half-normal plot
par(mfrow = c(1, 1))
plot(fit,
  which = 3,
  type = "quantile",
  nsim = 200, # More simulations for smoother envelope
  level = 0.95
) # 95% confidence envelope


# Example 7.5: Extract diagnostic data programmatically
diagnostics <- plot(fit, save_diagnostics = TRUE)




head(diagnostics$data) # Residuals, fitted means, envelope
#>   index     y     fitted      resid  linpred hn_quantile   hn_lower hn_median
#> 1     1 0.122 0.11027415  1.2750185 2.589780   1.1839468 0.90412243 1.1735924
#> 2     2 0.223 0.21778774  0.2609498 2.959530   0.1021915 0.03523426 0.1081055
#> 3     3 0.347 0.34869501 -0.2633032 3.329279   0.1413456 0.07251839 0.1518542
#> 4     4 0.457 0.46788369 -0.8211453 3.656771   0.8021251 0.60059098 0.7915917
#> 5     5 0.080 0.07182211  1.1052577 2.411694   0.9752075 0.74701731 0.9604831
#> 6     6 0.131 0.13935390 -0.8067957 2.702211   0.7496121 0.56312543 0.7370646
#>    hn_upper
#> 1 1.4854519
#> 2 0.2368028
#> 3 0.2681569
#> 4 1.0203233
#> 5 1.2169241
#> 6 0.9785282

# SECTION 8: Real Data Example - Food Expenditure

# Load and prepare data
data(FoodExpenditure, package = "betareg")
food_data <- FoodExpenditure
food_data$prop <- food_data$food / food_data$income

# Example 8.1: Basic model
fit_food <- gkwreg(
  prop ~ persons | income,
  data = food_data,
  family = "kw"
)
summary(fit_food)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = prop ~ persons | income, data = food_data, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.1627 -0.0383  0.0120 -0.0012  0.0425  0.1547 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept) 1.268759   0.142061   8.931  < 2e-16 ***
#> alpha:persons     0.072096   0.018946   3.805 0.000142 ***
#> beta:(Intercept)  3.213124   0.638847   5.030 4.92e-07 ***
#> beta:income       0.036233   0.009228   3.926 8.62e-05 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                    2.5 % 97.5 %
#> alpha:(Intercept) 0.9903 1.5472
#> alpha:persons     0.0350 0.1092
#> beta:(Intercept)  1.9610 4.4652
#> beta:income       0.0181 0.0543
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 4.638
#> beta: 262.3
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 38 
#> Number of parameters: 4 
#> Residual degrees of freedom: 34 
#> Log-likelihood: 46.34 
#> AIC: -84.69 
#> BIC: -78.14 
#> RMSE: 0.07417 
#> Efron's R2: 0.4503 
#> Mean Absolute Error: 0.05814 
#> 
#> Convergence status: Successful 
#> Iterations: 19 
#> 

# Example 8.2: Compare with Beta regression
fit_food_beta <- gkwreg(
  prop ~ persons | income,
  data = food_data,
  family = "beta"
)

# Which fits better?
AIC(fit_food, fit_food_beta)
#>               df       AIC
#> fit_food       4 -84.68830
#> fit_food_beta  4 -81.28119

# Example 8.3: Model diagnostics
par(mfrow = c(3, 1))
plot(fit_food, which = c(1, 3, 4))


# Example 8.4: Interpretation via effects
# How does proportion spent on food change with income?
income_seq <- seq(min(food_data$income), max(food_data$income), length = 50)
pred_data <- data.frame(
  persons = median(food_data$persons),
  income = income_seq
)
pred_food <- predict(fit_food, newdata = pred_data, type = "response")

par(mfrow = c(1, 1))
plot(food_data$income, food_data$prop,
  xlab = "Income", ylab = "Proportion Spent on Food",
  main = "Food Expenditure Pattern"
)
lines(income_seq, pred_food, col = "red", lwd = 2)


# SECTION 9: Simulation Studies

# Example 9.1: Simple Kumaraswamy simulation
set.seed(123)
n <- 500
x1 <- runif(n, -2, 2)
x2 <- rnorm(n)

# True model: log(alpha) = 0.8 + 0.3*x1, log(beta) = 1.2 - 0.2*x2
eta_alpha <- 0.8 + 0.3 * x1
eta_beta <- 1.2 - 0.2 * x2
alpha_true <- exp(eta_alpha)
beta_true <- exp(eta_beta)

# Generate response
y <- rkw(n, alpha = alpha_true, beta = beta_true)
sim_data <- data.frame(y = y, x1 = x1, x2 = x2)

# Fit and check parameter recovery
fit_sim <- gkwreg(y ~ x1 | x2, data = sim_data, family = "kw")

# Compare estimated vs true coefficients
cbind(
  True = c(0.8, 0.3, 1.2, -0.2),
  Estimated = coef(fit_sim),
  SE = fit_sim$se
)
#>                   True  Estimated         SE
#> alpha:(Intercept)  0.8  0.8013309 0.04562776
#> alpha:x1           0.3  0.3011778 0.02418271
#> beta:(Intercept)   1.2  1.1896259 0.07482078
#> beta:x2           -0.2 -0.2419706 0.04607829

# Example 9.2: Complex simulation with all five parameters
set.seed(2203)
n <- 2000
x <- runif(n, -1, 1)

# True parameters
alpha <- exp(0.5 + 0.3 * x)
beta <- exp(1.0 - 0.2 * x)
gamma <- exp(0.7 + 0.4 * x)
delta <- exp(-0.5 + 0.5 * x)
lambda <- exp(-0.3 + 0.2 * x)

# Generate from GKw
y <- rgkw(n,
  alpha = alpha, beta = beta, gamma = gamma,
  delta = delta, lambda = lambda
)
sim_data2 <- data.frame(y = y, x = x)

# Fit GKw model
fit_gkw <- gkwreg(
  y ~ x | x | x | x | x,
  data = sim_data2,
  family = "gkw",
  control = gkw_control(method = "BFGS", maxit = 2000)
)
#> Warning: Estimates at the boundary of the parameter space (gamma, delta, lambda).
#>   Estimates and inference may be unreliable.
#> Warning: Weakly identified parameters (delta): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.
#> Warning: The mean of the response could not be computed for 49 observation(s); NA returned
summary(fit_gkw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: gkw 
#> 
#> Call:
#> gkwreg(formula = y ~ x | x | x | x | x, data = sim_data2, family = "gkw", 
#>     control = gkw_control(method = "BFGS", maxit = 2000))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.4176 -0.1224 -0.0137 -0.0005  0.1123  0.5198 
#> 
#> Coefficients:
#>                      Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)     0.39291    0.14045   2.797  0.00515 ** 
#> alpha:x               0.28845    0.19549   1.476  0.14007    
#> beta:(Intercept)      1.39675    0.08008  17.442  < 2e-16 ***
#> beta:x               -0.02822    0.11410  -0.247  0.80466    
#> gamma:(Intercept)   -33.80764    2.10121 -16.090  < 2e-16 ***
#> gamma:x             -26.41083    2.09865 -12.585  < 2e-16 ***
#> delta:(Intercept)   107.63620  119.17814   0.903  0.36644    
#> delta:x            -261.13731  123.69753  -2.111  0.03476 *  
#> lambda:(Intercept)   34.37984    2.03483  16.896  < 2e-16 ***
#> lambda:x             27.09202    2.20322  12.297  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                        2.5 %   97.5 %
#> alpha:(Intercept)     0.1176   0.6682
#> alpha:x              -0.0947   0.6716
#> beta:(Intercept)      1.2398   1.5537
#> beta:x               -0.2518   0.1954
#> gamma:(Intercept)   -37.9259 -29.6894
#> gamma:x             -30.5241 -22.2976
#> delta:(Intercept)  -125.9487 341.2211
#> delta:x            -503.5800 -18.6946
#> lambda:(Intercept)   30.3916  38.3680
#> lambda:x             22.7738  31.4103
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> gamma: log
#> delta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1.497
#> beta: 4.044
#> gamma: 1.206e-05
#> delta: 2.555e+157
#> lambda: 8.944e+24
#> 
#> Model fit statistics:
#> Number of observations: 2000 
#> Number of parameters: 10 
#> Residual degrees of freedom: 1990 
#> Log-likelihood: 898.3 
#> AIC: -1777 
#> BIC: -1721 
#> RMSE: 0.1647 
#> Efron's R2: 0.3365 
#> Mean Absolute Error: 0.1342 
#> 
#> Convergence status: Successful 
#> 

# SECTION 10: Handling Convergence Issues

# Example 10.1: Try both optimizers
methods <- c("nlminb", "BFGS")
fits_methods <- lapply(methods, function(m) {
  tryCatch(
    gkwreg(yield ~ batch + temp, GasolineYield,
      family = "kw",
      control = gkw_control(method = m, silent = TRUE)
    ),
    error = function(e) NULL
  )
})
names(fits_methods) <- methods

# Check which converged
converged <- sapply(fits_methods, function(f) {
  if (is.null(f)) {
    return(FALSE)
  }
  f$convergence
})
print(converged)
#> nlminb   BFGS 
#>   TRUE   TRUE 

# Example 10.2: Verbose mode for debugging
fit_debug <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(
    method = "BFGS",
    silent = TRUE,
    trace = 0, # 2, Maximum verbosity
    maxit = 1000
  )
)

# SECTION 11: Memory and Performance Optimization

# Example 11.1: Minimal object for large datasets
fit_minimal <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  model = FALSE, # Don't store model frame
  x = FALSE, # Don't store design matrices
  y = FALSE, # Don't store response
  control = gkw_control(hessian = FALSE) # Skip Hessian
)

# Much smaller object
object.size(fit_minimal)
#> 757992 bytes

# Trade-off: Limited post-fitting capabilities
# Can still use: coef(), logLik(), AIC(), BIC(), fitted(), predict()
# residuals() and plot() need the response (y = TRUE)

# Example 11.2: Fast exploratory analysis
# Fit many models quickly without standard errors
formulas <- list(
  yield ~ batch,
  yield ~ temp,
  yield ~ batch + temp,
  yield ~ batch * temp
)

fast_fits <- lapply(formulas, function(f) {
  gkwreg(f, GasolineYield,
    family = "kw",
    control = gkw_control(hessian = FALSE),
    model = FALSE, x = FALSE, y = FALSE
  )
})

# Compare models via AIC
sapply(fast_fits, AIC)
#> [1]  -42.93436  -74.90259 -169.93605 -184.94194

# Refit best model with full inference
best_formula <- formulas[[which.min(sapply(fast_fits, AIC))]]
fit_final <- gkwreg(best_formula, GasolineYield, family = "kw")
summary(fit_final)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = best_formula, data = GasolineYield, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0433 -0.0023  0.0029  0.0000  0.0049  0.0093 
#> 
#> Coefficients:
#>                     Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  2.2004886  0.2853426   7.712 1.24e-14 ***
#> alpha:batch1      -0.0091885  0.2199442  -0.042 0.966677    
#> alpha:batch2      -0.2887995  0.2218628  -1.302 0.193018    
#> alpha:batch3      -0.4488944  0.2556630  -1.756 0.079122 .  
#> alpha:batch4      -0.4431682  0.2240609  -1.978 0.047941 *  
#> alpha:batch5      -1.0406066  0.2373865  -4.384 1.17e-05 ***
#> alpha:batch6      -0.4807256  0.2316895  -2.075 0.037999 *  
#> alpha:batch7      -0.8008524  0.2207678  -3.628 0.000286 ***
#> alpha:batch8      -1.0599610  0.2646934  -4.004 6.22e-05 ***
#> alpha:batch9      -0.3628824  0.2618950  -1.386 0.165868    
#> alpha:temp         0.0028265  0.0005537   5.105 3.31e-07 ***
#> alpha:batch1:temp  0.0020752  0.0005683   3.652 0.000261 ***
#> alpha:batch2:temp  0.0021936  0.0005814   3.773 0.000161 ***
#> alpha:batch3:temp  0.0031910  0.0007457   4.279 1.87e-05 ***
#> alpha:batch4:temp  0.0023204  0.0005816   3.990 6.61e-05 ***
#> alpha:batch5:temp  0.0040655  0.0006177   6.582 4.65e-11 ***
#> alpha:batch6:temp  0.0023900  0.0006039   3.958 7.57e-05 ***
#> alpha:batch7:temp  0.0026784  0.0005712   4.689 2.74e-06 ***
#> alpha:batch8:temp  0.0032782  0.0006944   4.721 2.35e-06 ***
#> alpha:batch9:temp  0.0012410  0.0006715   1.848 0.064590 .  
#> beta:(Intercept)  51.4682882  7.9692366   6.458 1.06e-10 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.6412  2.7597
#> alpha:batch1      -0.4403  0.4219
#> alpha:batch2      -0.7236  0.1460
#> alpha:batch3      -0.9500  0.0522
#> alpha:batch4      -0.8823 -0.0040
#> alpha:batch5      -1.5059 -0.5753
#> alpha:batch6      -0.9348 -0.0266
#> alpha:batch7      -1.2335 -0.3682
#> alpha:batch8      -1.5788 -0.5412
#> alpha:batch9      -0.8762  0.1504
#> alpha:temp         0.0017  0.0039
#> alpha:batch1:temp  0.0010  0.0032
#> alpha:batch2:temp  0.0011  0.0033
#> alpha:batch3:temp  0.0017  0.0047
#> alpha:batch4:temp  0.0012  0.0035
#> alpha:batch5:temp  0.0029  0.0053
#> alpha:batch6:temp  0.0012  0.0036
#> alpha:batch7:temp  0.0016  0.0038
#> alpha:batch8:temp  0.0019  0.0046
#> alpha:batch9:temp -0.0001  0.0026
#> beta:(Intercept)  35.8489 67.0877
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 32.65
#> beta: 2.251e+22
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 21 
#> Residual degrees of freedom: 11 
#> Log-likelihood: 113.5 
#> AIC: -184.9 
#> BIC: -154.2 
#> RMSE: 0.009446 
#> Efron's R2: 0.992 
#> Mean Absolute Error: 0.006053 
#> 
#> Convergence status: Successful 
#> Iterations: 254 
#> 

# SECTION 12: Model Selection and Comparison

# Example 12.1: Nested model testing
fit1 <- gkwreg(yield ~ 1, GasolineYield, family = "kw")
fit2 <- gkwreg(yield ~ batch, GasolineYield, family = "kw")
fit3 <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")

# Likelihood ratio tests
anova(fit1, fit2, fit3)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ 1
#> Model 2: yield ~ batch
#> Model 3: yield ~ batch + temp
#> 
#>      Resid. Df Resid. Dev Df  Deviance Pr(>Chi)    
#> fit1  30.00000  -57.02258                          
#> fit2  21.00000  -64.93436  9   7.91178  0.54306    
#> fit3  20.00000 -193.93605  1 129.00170  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 12.2: Information criteria table
models <- list(
  "Intercept only" = fit1,
  "Batch effect" = fit2,
  "Batch + Temp" = fit3
)

ic_table <- data.frame(
  Model = names(models),
  df = sapply(models, function(m) m$npar),
  LogLik = sapply(models, logLik),
  AIC = sapply(models, AIC),
  BIC = sapply(models, BIC),
  Delta_AIC = sapply(models, AIC) - min(sapply(models, AIC))
)
print(ic_table)
#>                         Model df   LogLik        AIC        BIC Delta_AIC
#> Intercept only Intercept only  2 28.51129  -53.02258  -50.09111  116.9135
#> Batch effect     Batch effect 11 32.46718  -42.93436  -26.81126  127.0017
#> Batch + Temp     Batch + Temp 12 96.96803 -169.93605 -152.34722    0.0000

# Example 12.3: Cross-validation for predictive performance
# 5-fold cross-validation
set.seed(2203)
n <- nrow(GasolineYield)
folds <- sample(rep(1:5, length.out = n))

cv_rmse <- sapply(1:5, function(fold) {
  train <- GasolineYield[folds != fold, ]
  test <- GasolineYield[folds == fold, ]

  fit_train <- gkwreg(yield ~ batch + temp, train,
    family = "kw"
  )
  pred_test <- predict(fit_train, newdata = test, type = "response")

  sqrt(mean((test$yield - pred_test)^2))
})

cat("Cross-validated RMSE:", mean(cv_rmse), "\n")
#> Cross-validated RMSE: 0.02017282 
# }
```
