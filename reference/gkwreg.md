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
      proportions and rates, corresponds to shape1 = \\\gamma\\, shape2
      = \\\delta\\.

  See Details for guidance on family selection.

- link:

  Link function(s) for the distributional parameters. Can be specified
  as:

  - **Single character string**: Same link for all relevant parameters.
    Example: `link = "log"` applies log link to all parameters.

  - **Named list**: Parameter-specific links for fine control. Example:
    `link = list(alpha = "log", beta = "log", delta = "logit")`
    Parameters not named in the list keep their default link.

  **Default links** (used if `link = NULL`):

  - `"log"` for \\\alpha, \beta, \gamma, \lambda\\ (positive parameters)

  - `"logit"` for \\\delta\\ (parameter in (0, 1))

  **Available link functions:**

  `"log"`

  :   Logarithmic link. Maps \\(0, \infty) \to (-\infty, \infty)\\.
      Ensures positivity. Most common for shape parameters.

  `"logit"`

  :   Logistic link. Maps \\(0, 1) \to (-\infty, \infty)\\. Standard for
      probability-type parameters like \\\delta\\.

  `"probit"`

  :   Probit link using normal CDF. Maps \\(0, 1) \to (-\infty,
      \infty)\\. Alternative to logit, symmetric tails.

  `"cloglog"`

  :   Complementary log-log. Maps \\(0, 1) \to (-\infty, \infty)\\.
      Asymmetric, useful for skewed probabilities.

  `"cauchy"`

  :   Cauchy link using Cauchy CDF. Maps \\(0, 1) \to (-\infty,
      \infty)\\. Heavy-tailed alternative to probit.

  `"identity"`

  :   Identity link (no transformation). Use with caution; does not
      guarantee parameter constraints.

  `"sqrt"`

  :   Square root link. Maps \\x \to \sqrt{x}\\. Variance-stabilizing
      for some contexts.

  `"inverse"`

  :   Inverse link. Maps \\x \to 1/x\\. Useful for rate-type parameters.

  `"inverse-square"`

  :   Inverse squared link. Maps \\x \to 1/x^2\\.

- link_scale:

  Scale of the bounded links (`"logit"`, `"probit"`, `"cloglog"`,
  `"cauchy"`): the upper bound of the parameter, which then lies in (0,
  `link_scale`); the default is 10. The other links do not use it
  (default 1). Either a single positive number for all modeled
  parameters or a named list such as `link_scale = list(delta = 20)`;
  parameters not named keep their default.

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

If the standard errors cannot be computed, `se` and `vcov` are filled
with `NA` and a warning is issued. A warning is also issued when the
Hessian is not positive definite or a standard error is not finite.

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

- **Beta**: Traditional choice, well-understood, good for symmetric or
  moderately skewed data

- **Kumaraswamy (kw)**: Computationally efficient alternative to Beta,
  closed-form CDF, similar flexibility

- **Exponentiated Kumaraswamy (ekw)**: Adds flexibility for extreme
  values and heavy tails

- **Beta-Kumaraswamy (bkw)**, **Kumaraswamy-Kumaraswamy (kkw)**:
  Four-parameter alternatives when three parameters insufficient

- **McDonald (mc)**: Beta generalization via power parameter, useful for
  J-shaped distributions

- **Kumaraswamy-Kumaraswamy (kkw)**: Most flexible, use only when
  simpler families inadequate. It extends kw

- **Generalized Kumaraswamy (gkw)**: Most flexible, use only when
  simpler families inadequate

**4. Avoid Overfitting:** More different parameters better model. Use
cross-validation or hold-out validation to assess predictive
performance.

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

Link functions map the range of distributional parameters to the real
line, ensuring parameter constraints are satisfied during optimization.

**Choosing Links:**

- **Defaults are usually best**: The automatic choices (log for shape
  parameters, logit for delta) work well in most cases

- **Alternative links**: Consider if you have theoretical reasons (e.g.,
  probit for latent variable interpretation) or convergence issues

- **Identity link**: Avoid unless you have constraints elsewhere; can
  lead to invalid parameter values during optimization

**Link Scales:** Under a bounded link (logit, probit, cloglog, cauchy)
the parameter is `link_scale` times the inverse link of the linear
predictor, so it lies in (0, `link_scale`). The default is 10; the other
links do not use the scale.

### Optimization and Convergence

The negative log-likelihood is minimized with
[`nlminb`](https://rdrr.io/r/stats/nlminb.html) (default) or with the
BFGS method of [`optim`](https://rdrr.io/r/stats/optim.html), both using
the gradient computed by automatic differentiation; see
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md).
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

- GKw family: Most computationally expensive (~2-5x slower than kw/beta)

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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0184 -0.0110  0.0007  0.0001  0.0083  0.0327 
#> 
#> Coefficients:
#>                     Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  -3.341655   1.870368  -1.787  0.07400 .  
#> alpha:batch1        0.920364   0.031947  28.809  < 2e-16 ***
#> alpha:batch2        0.678803   0.034194  19.851  < 2e-16 ***
#> alpha:batch3        0.782796   0.034142  22.928  < 2e-16 ***
#> alpha:batch4        0.559768   0.031999  17.493  < 2e-16 ***
#> alpha:batch5        0.563184   0.034093  16.519  < 2e-16 ***
#> alpha:batch6        0.542026   0.034183  15.856  < 2e-16 ***
#> alpha:batch7        0.311323   0.032016   9.724  < 2e-16 ***
#> alpha:batch8        0.254797   0.034083   7.476 7.67e-14 ***
#> alpha:batch9        0.199150   0.038088   5.229 1.71e-07 ***
#> alpha:temp          0.005407        NaN     NaN      NaN    
#> beta:(Intercept)    2.660009   0.917202   2.900  0.00373 ** 
#> gamma:(Intercept)  21.091114        NaN     NaN      NaN    
#> delta:(Intercept)  -0.273007   1.541354  -0.177  0.85941    
#> lambda:(Intercept) -8.069855   9.271037  -0.870  0.38406    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                       2.5 %  97.5 %
#> alpha:(Intercept)   -7.0075  0.3242
#> alpha:batch1         0.8577  0.9830
#> alpha:batch2         0.6118  0.7458
#> alpha:batch3         0.7159  0.8497
#> alpha:batch4         0.4971  0.6225
#> alpha:batch5         0.4964  0.6300
#> alpha:batch6         0.4750  0.6090
#> alpha:batch7         0.2486  0.3741
#> alpha:batch8         0.1880  0.3216
#> alpha:batch9         0.1245  0.2738
#> alpha:temp              NaN     NaN
#> beta:(Intercept)     0.8623  4.4577
#> gamma:(Intercept)       NaN     NaN
#> delta:(Intercept)   -3.2940  2.7480
#> lambda:(Intercept) -26.2408 10.1010
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> gamma: log
#> delta: logit
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 0.3747
#> beta: 14.3
#> gamma: 1.445e+09
#> delta: 4.322
#> lambda: 0.0003128
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 15 
#> Residual degrees of freedom: 17 
#> Log-likelihood: 96.51 
#> AIC: -163 
#> BIC: -141 
#> RMSE: 0.01236 
#> Efron's R2: 0.9863 
#> Mean Absolute Error: 0.009966 
#> 
#> Convergence status: Failed 
#> Iterations: 121 
#> 

# Example 1.3: Kumaraswamy model (two-parameter family)
# Default link functions: log for both alpha and beta
fit_kw <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#> alpha:(Intercept)  0.668826   0.028789  23.232  < 2e-16 ***
#> alpha:batch1       0.838096   0.026692  31.399  < 2e-16 ***
#> alpha:batch2       0.591265   0.028551  20.709  < 2e-16 ***
#> alpha:batch3       0.710351   0.028493  24.930  < 2e-16 ***
#> alpha:batch4       0.466707   0.026675  17.496  < 2e-16 ***
#> alpha:batch5       0.520260   0.028401  18.318  < 2e-16 ***
#> alpha:batch6       0.449854   0.028530  15.768  < 2e-16 ***
#> alpha:batch7       0.224756   0.026621   8.443  < 2e-16 ***
#> alpha:batch8       0.203268   0.028290   7.185 6.72e-13 ***
#> alpha:batch9       0.141651   0.031842   4.449 8.65e-06 ***
#> alpha:temp         0.005282        NaN     NaN      NaN    
#> beta:(Intercept)  28.863959   0.431750  66.853  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.6124  0.7253
#> alpha:batch1       0.7858  0.8904
#> alpha:batch2       0.5353  0.6472
#> alpha:batch3       0.6545  0.7662
#> alpha:batch4       0.4144  0.5190
#> alpha:batch5       0.4646  0.5759
#> alpha:batch6       0.3939  0.5058
#> alpha:batch7       0.1726  0.2769
#> alpha:batch8       0.1478  0.2587
#> alpha:batch9       0.0792  0.2041
#> alpha:temp            NaN     NaN
#> beta:(Intercept)  28.0177 29.7102
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 18.45
#> beta: 3.431e+12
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
#> Convergence status: Failed 
#> Iterations: 69 
#> 

par(mfrow = c(2, 2))
plot(fit_kw, ask = FALSE)


# Example 1.4: Beta model for comparison
# Default links: log for gamma and delta
fit_beta <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "beta")
#> using C++ compiler: ‘g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0’

# Compare models using AIC/BIC
AIC(fit_kw, fit_beta)
#>          df        AIC
#> fit_kw   12 -169.93770
#> fit_beta 12  -66.52315
BIC(fit_kw, fit_beta)
#>          df        BIC
#> fit_kw   12 -152.34887
#> fit_beta 12  -48.93432

# SECTION 2: Using gkw_control() for Customization

# Example 2.1: Change optimization method to BFGS
fit_bfgs <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(method = "BFGS")
)
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#> -0.0280 -0.0076  0.0038  0.0002  0.0098  0.0202 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.655134   0.029371  22.306  < 2e-16 ***
#> alpha:batch1       0.837342   0.027271  30.705  < 2e-16 ***
#> alpha:batch2       0.590711   0.029178  20.245  < 2e-16 ***
#> alpha:batch3       0.709493   0.029069  24.407  < 2e-16 ***
#> alpha:batch4       0.466124   0.027262  17.098  < 2e-16 ***
#> alpha:batch5       0.519308   0.029005  17.904  < 2e-16 ***
#> alpha:batch6       0.449504   0.029173  15.408  < 2e-16 ***
#> alpha:batch7       0.223991   0.027201   8.235  < 2e-16 ***
#> alpha:batch8       0.202142   0.028841   7.009 2.40e-12 ***
#> alpha:batch9       0.141122   0.032535   4.338 1.44e-05 ***
#> alpha:temp         0.005282        NaN     NaN      NaN    
#> beta:(Intercept)  28.456317   0.429843  66.202  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.5976  0.7127
#> alpha:batch1       0.7839  0.8908
#> alpha:batch2       0.5335  0.6479
#> alpha:batch3       0.6525  0.7665
#> alpha:batch4       0.4127  0.5196
#> alpha:batch5       0.4625  0.5762
#> alpha:batch6       0.3923  0.5067
#> alpha:batch7       0.1707  0.2773
#> alpha:batch8       0.1456  0.2587
#> alpha:batch9       0.0774  0.2049
#> alpha:temp            NaN     NaN
#> beta:(Intercept)  27.6138 29.2988
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 18.19
#> beta: 2.283e+12
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 12 
#> Residual degrees of freedom: 20 
#> Log-likelihood: 96.96 
#> AIC: -169.9 
#> BIC: -152.3 
#> RMSE: 0.01278 
#> Efron's R2: 0.9853 
#> Mean Absolute Error: 0.01045 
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
#> Using TMB model: kwreg
#> [TMB] Preparing TMB model: kwreg
#> [TMB] Loaded DLL: kwreg.so
#> [TMB] Loaded cached DLL: kwreg
#> Optimizing with nlminb...
#> outer mgc:  7535.888 
#>   0:     0.0000000:  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000
#> outer mgc:  3654.82 
#>   1:    -3.0307640: -1.01602e-05 -5.69383e-07 -1.13518e-06 -9.83810e-07 -1.17956e-06 -5.14868e-07 -7.26886e-07 -2.13876e-06 -1.12997e-06 -5.62022e-07 -0.00296773 9.72850e-06
#> outer mgc:  1146.149 
#>   2:    -5.4628571: -0.000551966 0.000127251 -0.000160606 -0.000116246 -4.97513e-05 0.000118754 3.37192e-05 -0.000384961 -8.37361e-05 2.86072e-05 -0.00199295 0.00271839
#> outer mgc:  310.5317 
#>   3:    -5.7040925: -0.00101705 0.000218963 -0.000301486 -0.000222367 -9.53662e-05 0.000215351 5.96555e-05 -0.000701224 -0.000147532 5.87726e-05 -0.00154251 0.00558750
#> outer mgc:  19413.92 
#>   4:    -20.023426: -0.315534 0.0643166 -0.0947960 -0.0708502 -0.0304656 0.0659145 0.0178749 -0.215508 -0.0442080 0.0196250 0.00317037  1.85244
#> outer mgc:  7512.854 
#>   5:    -25.766584: -0.836589  1.23449 0.251314 0.524279 0.104857 0.138941 0.0164112 -0.366500 -0.648715 -0.557228 0.00381312  2.70241
#> outer mgc:  444.1491 
#>   6:    -36.543736: -1.11949 0.953184 0.298607 0.534918 0.155211 0.176277 0.0802874 -0.207188 -0.485247 -0.537071 0.00489208  2.80512
#> outer mgc:  15359.56 
#>   7:    -43.099362: -1.24051 0.664105 0.475674 0.490448 0.237541 0.171171 0.217887 0.0362678 0.204143 0.0152163 0.00474504  3.19691
#> outer mgc:  18126.94 
#>   8:    -43.857852: -1.12435 0.652972 0.553324 0.603291 0.607767 0.606317 0.564749 0.350142 0.423839 0.547711 0.00490238  3.68772
#> outer mgc:  6989.556 
#>   9:    -45.638318: -1.36759 0.595462 0.578559 0.781266 0.569294 0.837779 0.712029 0.530283 0.313895 0.307210 0.00505098  3.80465
#> outer mgc:  5539.8 
#>  10:    -49.818563: -1.66955 0.813046 0.740389 0.806667 0.508074 0.640835 0.622870 0.450593 0.486064 0.119573 0.00595003  3.82797
#> outer mgc:  157.8644 
#>  11:    -50.114135: -1.66955 0.813046 0.740389 0.806667 0.508074 0.640835 0.622870 0.450593 0.486063 0.119573 0.00606066  3.82797
#> outer mgc:  268.5195 
#>  12:    -50.928803: -1.69574 0.810099 0.760426 0.824230 0.618314 0.543779 0.562705 0.399274 0.427742 0.176274 0.00613828  3.82011
#> outer mgc:  410.4306 
#>  13:    -51.432329: -1.63911 0.848096 0.743950 0.800726 0.536847 0.518372 0.534569 0.390029 0.363636 0.310118 0.00599267  3.80428
#> outer mgc:  45.83484 
#>  14:    -52.174673: -1.47445 0.868920 0.715629 0.765980 0.549599 0.549653 0.542097 0.327914 0.394160 0.308211 0.00553807  3.82332
#> outer mgc:  523.3201 
#>  15:    -52.875248: -1.34954 0.884294 0.703416 0.766101 0.550797 0.497621 0.515599 0.388327 0.376935 0.258030 0.00526809  3.92355
#> outer mgc:  6071.404 
#>  16:    -56.915290: -1.12570 0.874248 0.626114 0.741811 0.461776 0.438664 0.431566 0.202402 0.145910 0.0705524 0.00534639  4.53693
#> outer mgc:  761.3398 
#>  17:    -57.775041: -1.12528 0.916581 0.570451 0.679190 0.491704 0.460304 0.408113 0.218994 0.141550 0.0683182 0.00533111  4.64965
#> outer mgc:  8453.358 
#>  18:    -59.075182: -1.07840 0.933605 0.649366 0.747341 0.506358 0.469604 0.460656 0.223927 0.207102 0.129210 0.00513654  4.91512
#> outer mgc:  1478.303 
#>  19:    -60.964331: -1.03903 0.970593 0.673738 0.754869 0.535714 0.500358 0.465633 0.240978 0.255154 0.172910 0.00522347  5.20670
#> outer mgc:  1611.951 
#>  20:    -62.006128: -0.998214 0.996004 0.649205 0.736476 0.552926 0.467723 0.561339 0.245573 0.269680 0.194281 0.00522030  5.49036
#> outer mgc:  1832.296 
#>  21:    -66.740743: -0.795251  1.04161 0.685084 0.749410 0.596506 0.569058 0.529549 0.281680 0.361745 0.279905 0.00505940  6.69195
#> outer mgc:  26043.74 
#>  22:    -69.342387: -0.558069 0.915432 0.518593 0.782091 0.496022 0.537025 0.446965 0.229428 0.292349 0.197457 0.00514799  7.86906
#> outer mgc:  6738.591 
#>  23:    -74.287947: -0.444477 0.844248 0.603310 0.658471 0.462952 0.542683 0.442825 0.225032 0.197775 0.143861 0.00497662  8.41968
#> outer mgc:  330.8359 
#>  24:    -74.383864: -0.444477 0.844248 0.603310 0.658471 0.462952 0.542683 0.442825 0.225032 0.197775 0.143861 0.00494970  8.41968
#> outer mgc:  9.956228 
#>  25:    -74.384239: -0.444487 0.844252 0.603316 0.658479 0.462957 0.542687 0.442830 0.225038 0.197778 0.143865 0.00494833  8.41970
#> outer mgc:  1275.843 
#>  26:    -75.928138: -0.606323 0.920910 0.697147 0.783274 0.551166 0.615975 0.526937 0.313418 0.246285 0.197734 0.00530620  8.74344
#> outer mgc:  1604.773 
#>  27:    -76.956607: -0.584594 0.891242 0.723697 0.756492 0.543848 0.597003 0.518301 0.308545 0.232054 0.183960 0.00542304  9.18033
#> outer mgc:  4354 
#>  28:    -78.226903: -0.582169 0.872826 0.681596 0.779100 0.532990 0.539077 0.486351 0.281974 0.266313 0.187510 0.00559245  9.61106
#> outer mgc:  44370.99 
#>  29:    -79.963232: -0.366641 0.883787 0.653059 0.784601 0.520277 0.507116 0.506949 0.270000 0.222419 0.172061 0.00558256  11.3608
#> outer mgc:  9854.28 
#>  30:    -81.805130: -0.339664 0.888453 0.570573 0.708096 0.499700 0.552855 0.528719 0.248994 0.223228 0.148888 0.00552326  11.6544
#> outer mgc:  16559.41 
#>  31:    -84.022561: -0.241444 0.876797 0.609254 0.715200 0.500246 0.538723 0.497857 0.252475 0.226626 0.158197 0.00525114  11.9561
#> outer mgc:  554.2327 
#>  32:    -84.986680: -0.208411 0.871271 0.612808 0.721092 0.497307 0.547167 0.485885 0.252784 0.225183 0.164133 0.00526468  12.2758
#> outer mgc:  23694.48 
#>  33:    -86.616755: -0.109678 0.874791 0.624869 0.733453 0.508007 0.517490 0.476585 0.254321 0.217625 0.143674 0.00531268  13.5588
#> outer mgc:  22438.73 
#>  34:    -87.556813: -0.0630485 0.864419 0.631381 0.746785 0.491419 0.528040 0.476924 0.249344 0.209259 0.181002 0.00529149  14.1369
#> outer mgc:  13182.38 
#>  35:    -88.471197: -0.0214908 0.856182 0.639666 0.755253 0.491646 0.553168 0.468680 0.257983 0.234606 0.165334 0.00522275  14.7157
#> outer mgc:  15883.08 
#>  36:    -89.972724: 0.110313 0.877763 0.649358 0.712260 0.536207 0.548252 0.473322 0.250776 0.239643 0.212401 0.00528330  17.0381
#> outer mgc:  29782.63 
#>  37:    -91.201364: 0.147114 0.872392 0.637184 0.709138 0.511917 0.529964 0.474646 0.246332 0.224018 0.187538 0.00532056  17.6621
#> outer mgc:  30558.26 
#>  38:    -91.617945: 0.150918 0.864401 0.618482 0.712032 0.506194 0.513023 0.469807 0.233436 0.197166 0.172004 0.00531378  17.8359
#> outer mgc:  24.88643 
#>  39:    -92.463340: 0.167211 0.859287 0.614711 0.719767 0.506673 0.521333 0.473005 0.233728 0.205100 0.165842 0.00531496  18.0136
#> outer mgc:  304.4852 
#>  40:    -92.846807: 0.169202 0.870134 0.619366 0.724518 0.499250 0.527920 0.473301 0.253987 0.221524 0.170550 0.00531819  18.1901
#> outer mgc:  4365.622 
#>  41:    -93.382016: 0.214072 0.865572 0.616552 0.730622 0.484878 0.539614 0.469453 0.238824 0.227244 0.145600 0.00530871  18.9045
#> outer mgc:  9033.655 
#>  42:    -93.835590: 0.271576 0.848482 0.597714 0.730490 0.479995 0.536621 0.460658 0.239797 0.219225 0.136881 0.00527904  19.6184
#> outer mgc:  31525.55 
#>  43:    -94.020083: 0.297481 0.852561 0.603710 0.734113 0.476492 0.529917 0.473648 0.237353 0.223379 0.146003 0.00531878  20.3344
#> outer mgc:  16782.71 
#>  44:    -94.575709: 0.324091 0.840582 0.607704 0.731618 0.485303 0.533145 0.474164 0.243826 0.221239 0.156194 0.00530493  20.8963
#> outer mgc:  5963.308 
#>  45:    -94.947458: 0.347810 0.843083 0.604717 0.723568 0.482969 0.527931 0.449215 0.238155 0.199438 0.153575 0.00532713  21.4576
#> outer mgc:  8358.625 
#>  46:    -95.263152: 0.399598 0.841868 0.592718 0.716276 0.482228 0.525137 0.452866 0.235323 0.203846 0.154507 0.00524138  21.9658
#> outer mgc:  20260.09 
#>  47:    -95.776493: 0.463323 0.843549 0.592371 0.708482 0.481119 0.519109 0.457632 0.233776 0.205179 0.140449 0.00526472  23.4180
#> outer mgc:  11996.17 
#>  48:    -96.081266: 0.466522 0.847755 0.593906 0.715461 0.477141 0.513120 0.461719 0.230778 0.210902 0.140839 0.00532003  23.9979
#> outer mgc:  21556.64 
#>  49:    -96.154435: 0.514588 0.850319 0.607115 0.719116 0.466574 0.532062 0.469770 0.232666 0.210878 0.149737 0.00531178  25.1566
#> outer mgc:  6505.098 
#>  50:    -96.447654: 0.532205 0.841148 0.604827 0.716814 0.472454 0.522560 0.451122 0.225552 0.213168 0.144485 0.00528293  25.3025
#> outer mgc:  2706.374 
#>  51:    -96.582831: 0.526380 0.844407 0.601453 0.716577 0.477082 0.524157 0.454689 0.229617 0.207909 0.143024 0.00529981  25.3649
#> outer mgc:  2917.788 
#>  52:    -96.602320: 0.529900 0.843846 0.600052 0.715993 0.476547 0.523527 0.454117 0.229206 0.207285 0.142981 0.00530085  25.4282
#> outer mgc:  891.7595 
#>  53:    -96.690173: 0.562707 0.835499 0.588419 0.705665 0.466384 0.515278 0.448085 0.223854 0.199902 0.139163 0.00528457  25.9475
#> outer mgc:  13407.54 
#>  54:    -96.742486: 0.601006 0.842458 0.588655 0.715383 0.471028 0.517874 0.453547 0.229855 0.201910 0.145838 0.00528130  26.9885
#> outer mgc:  17241.46 
#>  55:    -96.830997: 0.614062 0.840856 0.593178 0.708893 0.468982 0.523167 0.453915 0.226689 0.206007 0.142665 0.00528907  27.3970
#> outer mgc:  6491.435 
#>  56:    -96.876155: 0.605857 0.840580 0.594262 0.711458 0.468915 0.523612 0.453240 0.226194 0.206306 0.143949 0.00528547  27.2345
#> outer mgc:  1056.554 
#>  57:    -96.920226: 0.624382 0.838398 0.594104 0.711487 0.467298 0.519164 0.451021 0.225659 0.202664 0.140205 0.00528552  27.6685
#> outer mgc:  5768.349 
#>  58:    -96.942680: 0.641712 0.838405 0.591282 0.711608 0.467916 0.519532 0.449521 0.225049 0.202768 0.142010 0.00528386  28.1026
#> outer mgc:  3950.456 
#>  59:    -96.956236: 0.649164 0.839435 0.592391 0.711287 0.468023 0.520215 0.451018 0.226186 0.204085 0.142845 0.00528331  28.3325
#> outer mgc:  1498.29 
#>  60:    -96.964928: 0.657923 0.838448 0.591532 0.710518 0.467057 0.520489 0.450595 0.224849 0.203403 0.141611 0.00528272  28.5623
#> outer mgc:  327.2598 
#>  61:    -96.967820: 0.667295 0.838117 0.591555 0.710219 0.466753 0.520262 0.449546 0.224952 0.203336 0.141947 0.00528290  28.8286
#> outer mgc:  274.3869 
#>  62:    -96.968143: 0.668259 0.838104 0.591462 0.710250 0.466753 0.520222 0.449684 0.224816 0.203270 0.141875 0.00528246  28.8512
#> outer mgc:  200.571 
#>  63:    -96.968200: 0.668826 0.838096 0.591265 0.710351 0.466707 0.520260 0.449854 0.224756 0.203268 0.141651 0.00528200  28.8640
#> outer mgc:  92.32347 
#>  64:    -96.968322: 0.668826 0.838096 0.591265 0.710351 0.466707 0.520260 0.449854 0.224756 0.203268 0.141651 0.00528210  28.8640
#> outer mgc:  0.1731752 
#>  65:    -96.968840: 0.668826 0.838096 0.591265 0.710351 0.466707 0.520260 0.449854 0.224756 0.203268 0.141651 0.00528207  28.8640
#> outer mgc:  0.1731826 
#>  66:    -96.968844: 0.668826 0.838096 0.591265 0.710351 0.466707 0.520260 0.449854 0.224756 0.203268 0.141651 0.00528207  28.8640
#> outer mgc:  0.1731918 
#>  67:    -96.968848: 0.668826 0.838096 0.591265 0.710351 0.466707 0.520260 0.449854 0.224756 0.203268 0.141651 0.00528207  28.8640
#> outer mgc:  0.1731949 
#>  68:    -96.968850: 0.668826 0.838096 0.591265 0.710351 0.466707 0.520260 0.449854 0.224756 0.203268 0.141651 0.00528207  28.8640
#>  69:    -96.968850: 0.668826 0.838096 0.591265 0.710351 0.466707 0.520260 0.449854 0.224756 0.203268 0.141651 0.00528207  28.8640
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Computing standard errors...
#> outer mgc:  0.1731949 
#> outer mgc:  8534.24 
#> outer mgc:  8754.547 
#> outer mgc:  817.3234 
#> outer mgc:  838.4815 
#> outer mgc:  615.2476 
#> outer mgc:  631.2122 
#> outer mgc:  729.5534 
#> outer mgc:  748.4847 
#> outer mgc:  1002.28 
#> outer mgc:  1028.493 
#> outer mgc:  942.8174 
#> outer mgc:  966.8839 
#> outer mgc:  806.4976 
#> outer mgc:  827.5987 
#> outer mgc:  1122.418 
#> outer mgc:  1151.58 
#> outer mgc:  982.7832 
#> outer mgc:  1008.24 
#> outer mgc:  575.6602 
#> outer mgc:  590.4618 
#> outer mgc:  433519.3 
#> outer mgc:  1590286905 
#> outer mgc:  303.0417 
#> outer mgc:  302.726 
#> outer mgc:  1 
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# Example 2.3: Fast fitting without standard errors
# Useful for model exploration or large datasets
fit_fast <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(hessian = FALSE)
)
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
# Note: Cannot compute confint() without hessian
coef(fit_fast) # Point estimates still available
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>        0.66882593        0.83809582        0.59126520        0.71035074 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>        0.46670669        0.52026005        0.44985444        0.22475573 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>        0.20326765        0.14165117        0.00528207       28.86395937 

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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# SECTION 3: Advanced Formula Specifications

# Example 3.1: Different predictors for different parameters
# alpha depends on batch, beta depends on temp
fit_diff <- gkwreg(
  yield ~ batch | temp,
  data = GasolineYield,
  family = "kw"
)
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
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
#> -0.0783 -0.0131  0.0032 -0.0035  0.0166  0.0284 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.88111    0.16716  11.253  < 2e-16 ***
#> alpha:batch1       0.86164    0.05716  15.074  < 2e-16 ***
#> alpha:batch2       0.60761    0.05803  10.471  < 2e-16 ***
#> alpha:batch3       0.75690    0.05734  13.200  < 2e-16 ***
#> alpha:batch4       0.51400    0.05696   9.024  < 2e-16 ***
#> alpha:batch5       0.51872    0.06029   8.603  < 2e-16 ***
#> alpha:batch6       0.49671    0.05946   8.354  < 2e-16 ***
#> alpha:batch7       0.25214    0.05731   4.400 1.08e-05 ***
#> alpha:batch8       0.20355    0.06025   3.379 0.000729 ***
#> alpha:batch9       0.20651    0.06820   3.028 0.002462 ** 
#> beta:(Intercept)  51.69097    8.32226   6.211 5.26e-10 ***
#> beta:temp         -0.10079    0.01655  -6.089 1.14e-09 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.5535  2.2087
#> alpha:batch1       0.7496  0.9737
#> alpha:batch2       0.4939  0.7213
#> alpha:batch3       0.6445  0.8693
#> alpha:batch4       0.4024  0.6256
#> alpha:batch5       0.4005  0.6369
#> alpha:batch6       0.3802  0.6132
#> alpha:batch7       0.1398  0.3645
#> alpha:batch8       0.0855  0.3216
#> alpha:batch9       0.0728  0.3402
#> beta:(Intercept)  35.3796 68.0023
#> beta:temp         -0.1332 -0.0683
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 10.73
#> beta: 1.747e+12
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 12 
#> Residual degrees of freedom: 20 
#> Log-likelihood: 80.5 
#> AIC: -137 
#> BIC: -119.4 
#> RMSE: 0.02954 
#> Efron's R2: 0.9217 
#> Mean Absolute Error: 0.02193 
#> 
#> Convergence status: Failed 
#> Iterations: 54 
#> 

# Example 3.2: Intercept-only for one parameter
# alpha varies with predictors, beta is constant
fit_partial <- gkwreg(
  yield ~ batch + temp | 1,
  data = GasolineYield,
  family = "kw"
)
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# Example 3.3: Complex model with interactions
fit_interact <- gkwreg(
  yield ~ batch * temp | temp + I(temp^2),
  data = GasolineYield,
  family = "kw"
)
#> Warning: NA/NaN function evaluation
#> Warning: NA/NaN function evaluation
#> Warning: NA/NaN function evaluation
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# SECTION 4: Working with Different Families

# Example 4.1: Fit multiple families and compare
families <- c("beta", "kw", "ekw", "bkw", "gkw")
fits <- lapply(families, function(fam) {
  gkwreg(yield ~ batch + temp, data = GasolineYield, family = fam)
})
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> using C++ compiler: ‘g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0’
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#>      Family   LogLik        AIC        BIC npar
#> beta   beta 45.26157  -66.52315  -48.93432   12
#> kw       kw 96.96885 -169.93770 -152.34887   12
#> ekw     ekw 97.31581 -168.63162 -149.57706   13
#> bkw     bkw 96.58536 -165.17072 -144.65042   14
#> gkw     gkw 96.50623 -163.01246 -141.02642   15

# Example 4.2: Formal nested model testing
fit_kw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
fit_ekw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "ekw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
fit_gkw <- gkwreg(yield ~ batch + temp, GasolineYield, family = "gkw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
anova(fit_kw, fit_ekw, fit_gkw)
#> Warning: negative deviance change detected; models may not be nested
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ batch + temp
#> Model 2: yield ~ batch + temp
#> Model 3: yield ~ batch + temp
#> 
#>         Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#> fit_kw   20.00000 -193.93770                       
#> fit_ekw  19.00000 -194.63162  1  0.69392  0.40483  
#> fit_gkw  17.00000 -193.01246  2 -1.61916           
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# SECTION 5: Link Functions and Scales

# Example 5.1: Custom link functions
fit_links <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  link = list(alpha = "sqrt", beta = "log")
)
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# Example 5.2: Custom link scales
# Smaller scale = steeper response curve
fit_scale <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  link_scale = list(alpha = 5, beta = 15)
)
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# Example 5.3: Uniform link for all parameters
fit_uniform <- gkwreg(
  yield ~ batch + temp,
  data = GasolineYield,
  family = "kw",
  link = "log" # Single string applied to all
)
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# SECTION 6: Prediction and Inference

# Fit model for prediction examples
fit <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# Example 6.1: Confidence intervals at different levels
confint(fit, level = 0.95) # 95% CI
#> Warning: some standard errors are NA or infinite; intervals may be unreliable
#>                         2.5 %     97.5 %
#> alpha:(Intercept)  0.61240033  0.7252515
#> alpha:batch1       0.78578095  0.8904107
#> alpha:batch2       0.53530619  0.6472242
#> alpha:batch3       0.65450457  0.7661969
#> alpha:batch4       0.41442498  0.5189884
#> alpha:batch5       0.46459421  0.5759259
#> alpha:batch6       0.39393700  0.5057719
#> alpha:batch7       0.17258036  0.2769311
#> alpha:batch8       0.14781987  0.2587154
#> alpha:batch9       0.07924133  0.2040610
#> alpha:temp                NaN        NaN
#> beta:(Intercept)  28.01774474 29.7101740
confint(fit, level = 0.90) # 90% CI
#> Warning: some standard errors are NA or infinite; intervals may be unreliable
#>                           5 %       95 %
#> alpha:(Intercept)  0.62147208  0.7161798
#> alpha:batch1       0.79419179  0.8819998
#> alpha:batch2       0.54430292  0.6382275
#> alpha:batch3       0.66348315  0.7572183
#> alpha:batch4       0.42283050  0.5105829
#> alpha:batch5       0.47354381  0.5669763
#> alpha:batch6       0.40292705  0.4967818
#> alpha:batch7       0.18096878  0.2685427
#> alpha:batch8       0.15673440  0.2498009
#> alpha:batch9       0.08927518  0.1940271
#> alpha:temp                NaN        NaN
#> beta:(Intercept)  28.15379367 29.5741251
confint(fit, level = 0.99) # 99% CI
#> Warning: some standard errors are NA or infinite; intervals may be unreliable
#>                         0.5 %     99.5 %
#> alpha:(Intercept)  0.59467013  0.7429817
#> alpha:batch1       0.76934242  0.9068492
#> alpha:batch2       0.51772259  0.6648078
#> alpha:batch3       0.63695643  0.7837450
#> alpha:batch4       0.39799688  0.5354165
#> alpha:batch5       0.44710274  0.5934174
#> alpha:batch6       0.37636647  0.5233424
#> alpha:batch7       0.15618567  0.2933258
#> alpha:batch8       0.13039691  0.2761384
#> alpha:batch9       0.05963074  0.2236716
#> alpha:temp                NaN        NaN
#> beta:(Intercept)  27.75184483 29.9760739

# SECTION 7: Diagnostic Plots and Model Checking

fit <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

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
#> 1     1 0.122 0.11027599  1.2746707 2.589746   1.1839468 0.90412243 1.1735924
#> 2     2 0.223 0.21778872  0.2608517 2.959491   0.1021915 0.03523426 0.1081055
#> 3     3 0.347 0.34869442 -0.2632601 3.329236   0.1413456 0.07251839 0.1518542
#> 4     4 0.457 0.46788168 -0.8210100 3.656724   0.8021251 0.60059098 0.7915917
#> 5     5 0.080 0.07180897  1.1076417 2.411582   0.9752075 0.74701731 0.9604831
#> 6     6 0.131 0.13933383 -0.8053357 2.702096   0.7496121 0.56312543 0.7370646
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
#> alpha:(Intercept)  1.26876    0.14206   8.931  < 2e-16 ***
#> alpha:persons      0.07210    0.01895   3.805 0.000142 ***
#> beta:(Intercept)   3.21312    0.63879   5.030  4.9e-07 ***
#> beta:income        0.03623    0.00922   3.930  8.5e-05 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                    2.5 % 97.5 %
#> alpha:(Intercept) 0.9903 1.5472
#> alpha:persons     0.0350 0.1092
#> beta:(Intercept)  1.9611 4.4651
#> beta:income       0.0182 0.0543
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
#> fit_food_beta  4 -70.28298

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
#> alpha:x1           0.3  0.3011778 0.02418270
#> beta:(Intercept)   1.2  1.1896259 0.07482077
#> beta:x2           -0.2 -0.2419706 0.04607828

# Example 9.2: Complex simulation with all five parameters
set.seed(2203)
n <- 2000
x <- runif(n, -1, 1)

# True parameters
alpha <- exp(0.5 + 0.3 * x)
beta <- exp(1.0 - 0.2 * x)
gamma <- exp(0.7 + 0.4 * x)
delta <- plogis(0.0 + 0.5 * x) # logit scale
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
#> -0.3884 -0.1239 -0.0133 -0.0001  0.1148  0.6299 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)  
#> alpha:(Intercept)    0.7547     0.7475   1.010    0.313  
#> alpha:x              0.7911     0.4622   1.712    0.087 .
#> beta:(Intercept)    -0.3082     0.7182  -0.429    0.668  
#> beta:x              -0.8266     0.4512  -1.832    0.067 .
#> gamma:(Intercept)    1.5688     1.1853   1.324    0.186  
#> gamma:x              1.5881     1.2318   1.289    0.197  
#> delta:(Intercept)   -0.3961     1.3585  -0.292    0.771  
#> delta:x              1.3340     0.6496   2.053    0.040 *
#> lambda:(Intercept)  -1.1499     1.4362  -0.801    0.423  
#> lambda:x            -1.2161     1.2881  -0.944    0.345  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                      2.5 % 97.5 %
#> alpha:(Intercept)  -0.7104 2.2198
#> alpha:x            -0.1148 1.6969
#> beta:(Intercept)   -1.7160 1.0995
#> beta:x             -1.7109 0.0578
#> gamma:(Intercept)  -0.7544 3.8919
#> gamma:x            -0.8263 4.0024
#> delta:(Intercept)  -3.0587 2.2665
#> delta:x             0.0607 2.6073
#> lambda:(Intercept) -3.9648 1.6650
#> lambda:x           -3.7407 1.3085
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> gamma: log
#> delta: logit
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 2.332
#> beta: 0.8261
#> gamma: 6.924
#> delta: 4.111
#> lambda: 0.4036
#> 
#> Model fit statistics:
#> Number of observations: 2000 
#> Number of parameters: 10 
#> Residual degrees of freedom: 1990 
#> Log-likelihood: 861.6 
#> AIC: -1703 
#> BIC: -1647 
#> RMSE: 0.167 
#> Efron's R2: 0.3613 
#> Mean Absolute Error: 0.1359 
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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#>  FALSE   TRUE 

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
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.

# Much smaller object
object.size(fit_minimal)
#> 757440 bytes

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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.

# Compare models via AIC
sapply(fast_fits, AIC)
#> [1]  -42.93436  -74.90259 -169.93770 -179.31387

# Refit best model with full inference
best_formula <- formulas[[which.min(sapply(fast_fits, AIC))]]
fit_final <- gkwreg(best_formula, GasolineYield, family = "kw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#> -0.0410 -0.0013  0.0031  0.0014  0.0062  0.0118 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)
#> alpha:(Intercept)  1.764935        NaN     NaN      NaN
#> alpha:batch1       0.006402        NaN     NaN      NaN
#> alpha:batch2      -0.260321        NaN     NaN      NaN
#> alpha:batch3      -0.447229        NaN     NaN      NaN
#> alpha:batch4      -0.417048        NaN     NaN      NaN
#> alpha:batch5      -0.966750        NaN     NaN      NaN
#> alpha:batch6      -0.432903        NaN     NaN      NaN
#> alpha:batch7      -0.778462        NaN     NaN      NaN
#> alpha:batch8      -1.020152        NaN     NaN      NaN
#> alpha:batch9      -0.393308        NaN     NaN      NaN
#> alpha:temp         0.002906        NaN     NaN      NaN
#> alpha:batch1:temp  0.002057        NaN     NaN      NaN
#> alpha:batch2:temp  0.002130        NaN     NaN      NaN
#> alpha:batch3:temp  0.003215        NaN     NaN      NaN
#> alpha:batch4:temp  0.002265        NaN     NaN      NaN
#> alpha:batch5:temp  0.003875        NaN     NaN      NaN
#> alpha:batch6:temp  0.002271        NaN     NaN      NaN
#> alpha:batch7:temp  0.002629        NaN     NaN      NaN
#> alpha:batch8:temp  0.003172        NaN     NaN      NaN
#> alpha:batch9:temp  0.001331        NaN     NaN      NaN
#> beta:(Intercept)  34.423256        NaN     NaN      NaN
#> 
#> Confidence intervals (95%):
#>                   2.5 % 97.5 %
#> alpha:(Intercept)   NaN    NaN
#> alpha:batch1        NaN    NaN
#> alpha:batch2        NaN    NaN
#> alpha:batch3        NaN    NaN
#> alpha:batch4        NaN    NaN
#> alpha:batch5        NaN    NaN
#> alpha:batch6        NaN    NaN
#> alpha:batch7        NaN    NaN
#> alpha:batch8        NaN    NaN
#> alpha:batch9        NaN    NaN
#> alpha:temp          NaN    NaN
#> alpha:batch1:temp   NaN    NaN
#> alpha:batch2:temp   NaN    NaN
#> alpha:batch3:temp   NaN    NaN
#> alpha:batch4:temp   NaN    NaN
#> alpha:batch5:temp   NaN    NaN
#> alpha:batch6:temp   NaN    NaN
#> alpha:batch7:temp   NaN    NaN
#> alpha:batch8:temp   NaN    NaN
#> alpha:batch9:temp   NaN    NaN
#> beta:(Intercept)    NaN    NaN
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 21.85
#> beta: 8.909e+14
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 21 
#> Residual degrees of freedom: 11 
#> Log-likelihood: 110.7 
#> AIC: -179.3 
#> BIC: -148.5 
#> RMSE: 0.009419 
#> Efron's R2: 0.992 
#> Mean Absolute Error: 0.00634 
#> 
#> Convergence status: Failed 
#> Iterations: 224 
#> 

# SECTION 12: Model Selection and Comparison

# Example 12.1: Nested model testing
fit1 <- gkwreg(yield ~ 1, GasolineYield, family = "kw")
fit2 <- gkwreg(yield ~ batch, GasolineYield, family = "kw")
fit3 <- gkwreg(yield ~ batch + temp, GasolineYield, family = "kw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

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
#> fit3  20.00000 -193.93770  1 129.00334  < 1e-04 ***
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
#> Intercept only Intercept only  2 28.51129  -53.02258  -50.09111  116.9151
#> Batch effect     Batch effect 11 32.46718  -42.93436  -26.81126  127.0033
#> Batch + Temp     Batch + Temp 12 96.96885 -169.93770 -152.34887    0.0000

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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: contrasts dropped from factor batch
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: contrasts dropped from factor batch
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: contrasts dropped from factor batch
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: contrasts dropped from factor batch
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
#> Warning: contrasts dropped from factor batch

cat("Cross-validated RMSE:", mean(cv_rmse), "\n")
#> Cross-validated RMSE: 0.0203245 
# }
```
