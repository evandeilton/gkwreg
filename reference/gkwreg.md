# Fit generalized Kumaraswamy regression models

Fits a regression model for a response in the open interval (0, 1) with
the generalized Kumaraswamy (GKw) distribution or one of its six
sub-families, by maximum likelihood. Each modeled parameter of the
distribution has its own linear predictor and link function.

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
  weights,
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
  `y ~ part_1 | part_2 | ...`. Part \\i\\ is the linear predictor of the
  \\i\\-th modeled parameter of `family`, in the order of the table in
  ‘Details’. Omitted trailing parts are intercept-only. More parts than
  modeled parameters and
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms are errors.
  The response must lie in (0, 1) and may be an expression such as
  `I(a / b)`.

- data:

  An optional data frame with the variables of `formula`. Variables not
  found in `data` are taken from the environment of `formula`.

- family:

  Character string, the distribution family: `"gkw"` (default), `"bkw"`,
  `"kkw"`, `"ekw"`, `"mc"`, `"kw"` or `"beta"`; see ‘Details’.

- link:

  Link functions of the modeled parameters: `NULL` (default), one link
  name for every modeled parameter, or a named list for some of them,
  such as `list(beta = "logit")`; parameters not named keep the default.
  The links are `"log"` (default for every parameter), `"logit"`,
  `"probit"`, `"cauchy"` and `"cloglog"`; see ‘Details’.

- link_scale:

  Upper bound of a parameter with a bounded link (`"logit"`, `"probit"`,
  `"cauchy"`, `"cloglog"`): a single positive number for all such
  parameters or a named list such as `list(beta = 20)`. Default 10.
  Naming a parameter with the log link, or giving a single number when
  no parameter has a bounded link, is an error.

- subset:

  An optional expression, evaluated in `data`, that selects the
  observations used in the fit.

- na.action:

  A function that handles missing values in the variables of any formula
  part. Default `getOption("na.action")`.
  [`na.exclude`](https://rdrr.io/r/stats/na.fail.html) drops the same
  rows as [`na.omit`](https://rdrr.io/r/stats/na.fail.html); fitted
  values and residuals are not padded with `NA`.

- weights:

  An optional vector of non-negative case weights, evaluated in `data`
  like the variables of `formula`. Observation \\i\\ contributes \\w_i
  \log f(y_i)\\ to the log-likelihood. Observations with zero weight are
  not used in the fit but have fitted values and residuals. Without
  `weights`, every observation has weight 1. See ‘Details’.

- contrasts:

  Optional named list of contrasts for the factors of the model, as the
  `contrasts.arg` argument of
  [`model.matrix`](https://rdrr.io/r/stats/model.matrix.html).

- control:

  An object from
  [`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  with the optimizer, the starting values, the iteration limit and
  tolerance, the computation of standard errors and the verbosity.

- model:

  Logical. If `TRUE` (default), the model frame is returned as component
  `model`.

- x:

  Logical. If `TRUE`, the list of design matrices, one per modeled
  parameter, is returned as component `x`. Default `FALSE`.

- y:

  Logical. If `TRUE` (default), the response is returned as component
  `y`.

## Value

An object of class `"gkwreg"`: a list with components

- `call`:

  The matched call.

- `family`:

  The family.

- `formula`:

  The `formula` argument.

- `coefficients`:

  Named numeric vector of estimated coefficients, on the scale of the
  linear predictors, with names of the form `"parameter:term"`, such as
  `"alpha:(Intercept)"`.

- `fitted.values`:

  Means of the fitted distributions, one per observation (see
  [`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md));
  `NA`, with a warning, where the mean cannot be computed.

- `residuals`:

  Response residuals, observed minus fitted mean.

- `fitted_parameters`:

  Named list with the mean over the observations of each of the five
  distribution parameters, weighted and over the observations with
  positive weight when `weights` is given.

- `parameter_vectors`:

  Named list with the per-observation values of the five distribution
  parameters, `alphaVec`, `betaVec`, `gammaVec`, `deltaVec` and
  `lambdaVec`; fixed parameters hold their fixed value.

- `link`:

  Named list with the link of every modeled parameter.

- `link_scale`:

  Named list with the link scale of every modeled parameter; `NA` under
  the log link.

- `param_names`:

  Names of the modeled parameters, in the order of the formula parts.

- `fixed_params`:

  Named list with the values of the parameters the family fixes.

- `loglik`:

  Maximized log-likelihood, weighted when `weights` is given.

- `aic`, `bic`:

  Information criteria, `-2 * loglik + 2 * npar` and
  `-2 * loglik + log(nobs) * npar`.

- `deviance`:

  `-2 * loglik`.

- `df.residual`:

  `nobs - npar`.

- `nobs`:

  Number of observations used in the fit: those with positive weight.

- `npar`:

  Number of estimated coefficients.

- `vcov`:

  Covariance matrix of the coefficients; all `NA` when the Hessian is
  not positive definite; `NULL` with `hessian = FALSE` in `control`.

- `se`:

  Standard errors of the coefficients; `NA` and `NULL` as for `vcov`.

- `convergence`:

  `TRUE` if the optimizer reported convergence and the log-likelihood is
  finite. For `"kw"`, `"beta"`, `"ekw"` and `"mc"` fits with the search
  of ‘Details’, also if the derivatives of the log-likelihood confirm a
  maximum.

- `message`:

  Message of the optimizer, followed by `"; maximum confirmed"` in the
  latter case.

- `boundary`:

  `TRUE` if a fitted value of a modeled parameter is below \\10^{-6}\\;
  above \\10^{6}\\ under the log link (\\10^{30}\\ for \\\beta\\); or
  above `link_scale` \\(1 - 10^{-6})\\ under a bounded link.

- `weak`:

  Named logical, one value per modeled parameter: `TRUE` if the standard
  error of its linear predictor is 20 or more for some observation; `NA`
  when standard errors are not available.

- `iterations`:

  Number of optimizer iterations, in the run that gave the estimates,
  for `method = "nlminb"`; `NA` for `method = "BFGS"`.

- `evaluations`:

  Named integer vector with the numbers of objective function and
  gradient evaluations in that run (`function`, `gradient`).

- `rmse`:

  Root mean squared error of the response residuals. This, `efron_r2`
  and `mean_absolute_error` are `NA` when a fitted mean is `NA`. With
  `weights`, the three are weighted and use the observations with
  positive weight.

- `efron_r2`:

  Efron's pseudo R-squared, one minus the ratio of the residual to the
  total sum of squares of the response.

- `mean_absolute_error`:

  Mean absolute response residual.

- `method`:

  The optimizer, `"nlminb"` or `"BFGS"`.

- `terms`:

  Named list of terms objects: `full`, the terms of the model frame, and
  one per modeled parameter for its formula part.

- `levels`:

  Named list with, per modeled parameter, the levels of the factors in
  its formula part.

- `contrasts`:

  Named list with, per modeled parameter, the contrasts of the factors
  in its formula part.

- `tmb_object`:

  The object returned by
  [`MakeADFun`](https://rdrr.io/pkg/TMB/man/MakeADFun.html). With
  `weights`, its negative log-likelihood is that of the observations
  with positive weight, with the weights divided by their mean.

- `weights`:

  The weights as a double vector, one per observation, if `weights` is
  supplied.

- `na.action`:

  The rows removed because of missing values, if any.

- `y`:

  The response, if `y = TRUE`.

- `model`:

  The model frame, if `model = TRUE`.

- `x`:

  Named list of design matrices, if `x = TRUE`.

The class has methods for
[`print`](https://evandeilton.github.io/gkwreg/reference/print.gkwreg.md),
[`summary`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`coef`](https://evandeilton.github.io/gkwreg/reference/coef.gkwreg.md),
[`vcov`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md),
[`confint`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md),
[`logLik`](https://evandeilton.github.io/gkwreg/reference/logLik.gkwreg.md),
[`AIC`](https://evandeilton.github.io/gkwreg/reference/AIC.gkwreg.md),
[`BIC`](https://evandeilton.github.io/gkwreg/reference/BIC.gkwreg.md),
[`nobs`](https://evandeilton.github.io/gkwreg/reference/nobs.gkwreg.md),
[`fitted`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md),
[`predict`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md),
[`simulate`](https://evandeilton.github.io/gkwreg/reference/simulate.gkwreg.md),
[`residuals`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md),
[`plot`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md),
[`anova`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md),
[`update`](https://evandeilton.github.io/gkwreg/reference/update.gkwreg.md),
[`formula`](https://evandeilton.github.io/gkwreg/reference/formula.gkwreg.md),
[`terms`](https://evandeilton.github.io/gkwreg/reference/terms.gkwreg.md),
[`model.frame`](https://evandeilton.github.io/gkwreg/reference/model.frame.gkwreg.md),
[`model.matrix`](https://evandeilton.github.io/gkwreg/reference/model.matrix.gkwreg.md),
[`family`](https://evandeilton.github.io/gkwreg/reference/family.gkwreg.md),
[`weights`](https://evandeilton.github.io/gkwreg/reference/weights.gkwreg.md)
and
[`getCall`](https://evandeilton.github.io/gkwreg/reference/getCall.gkwreg.md),
and for the generics
[`estfun`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md)
and
[`bread`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md)
of package sandwich and
[`tidy`](https://evandeilton.github.io/gkwreg/reference/tidy.gkwreg.md),
[`glance`](https://evandeilton.github.io/gkwreg/reference/tidy.gkwreg.md)
and
[`augment`](https://evandeilton.github.io/gkwreg/reference/tidy.gkwreg.md)
of package generics.

## Details

### Model

The GKw density on (0, 1), with positive parameters \\\alpha\\,
\\\beta\\, \\\gamma\\, \\\lambda\\ and \\\delta \ge 0\\, is \$\$f(y) =
\frac{\lambda \alpha \beta}{B(\gamma, \delta + 1)}\\ y^{\alpha - 1} (1 -
y^\alpha)^{\beta - 1} \\1 - (1 - y^\alpha)^\beta\\^{\gamma \lambda - 1}
\[1 - \\1 - (1 - y^\alpha)^\beta\\^\lambda\]^\delta,\$\$ where \\B\\ is
the beta function. Each family models some of the parameters, in the
order given below, and fixes the others:

|  |  |  |
|----|----|----|
| **Family** | **Modeled parameters** | **Fixed** |
| `"gkw"` | \\\alpha, \beta, \gamma, \delta, \lambda\\ | none |
| `"bkw"` | \\\alpha, \beta, \gamma, \delta\\ | \\\lambda = 1\\ |
| `"kkw"` | \\\alpha, \beta, \delta, \lambda\\ | \\\gamma = 1\\ |
| `"ekw"` | \\\alpha, \beta, \lambda\\ | \\\gamma = 1, \delta = 0\\ |
| `"mc"` | \\\gamma, \delta, \lambda\\ | \\\alpha = 1, \beta = 1\\ |
| `"kw"` | \\\alpha, \beta\\ | \\\gamma = 1, \delta = 0, \lambda = 1\\ |
| `"beta"` | \\\gamma, \delta\\ | \\\alpha = 1, \beta = 1, \lambda = 1\\ |

The families are generalized Kumaraswamy (gkw), beta-Kumaraswamy (bkw),
Kumaraswamy-Kumaraswamy (kkw), exponentiated Kumaraswamy (ekw), McDonald
(mc), Kumaraswamy (kw) and beta. The `"beta"` family is the beta
distribution with `shape1` \\= \gamma\\ and `shape2` \\= \delta + 1\\.
The linear predictors act on the distribution parameters; the mean and
the variance of the response follow from them (see
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)).

For observation \\i\\ and modeled parameter \\j\\, \\\theta\_{ij} =
g_j^{-1}(x\_{ij}^\top b_j)\\, where \\x\_{ij}\\ is the row of the design
matrix of formula part \\j\\. For example, with `family = "kw"`,
`y ~ x1 | x2` has \\\alpha\\ depend on `x1` and \\\beta\\ on `x2`, and
`y ~ x1` has \\\beta\\ constant. One model frame is built from all
parts, so `subset` and `na.action` select the same observations for
every parameter. The design matrix of every part must have full column
rank.

### Links

With linear predictor \\\eta\\ and upper bound \\s\\ (`link_scale`), the
parameter \\\theta\\ is

|             |                                      |                 |
|-------------|--------------------------------------|-----------------|
| **Link**    | **Parameter**                        | **Range**       |
| `"log"`     | \\\exp(\eta)\\                       | \\(0, \infty)\\ |
| `"logit"`   | \\s / (1 + \exp(-\eta))\\            | \\(0, s)\\      |
| `"probit"`  | \\s \\ \Phi(\eta)\\                  | \\(0, s)\\      |
| `"cauchy"`  | \\s \\ (1/2 + \arctan(\eta) / \pi)\\ | \\(0, s)\\      |
| `"cloglog"` | \\s \\ (1 - \exp(-\exp(\eta)))\\     | \\(0, s)\\      |

A bounded link restricts the model: an estimate close to `link_scale`
indicates that the bound is too small for the data.

### Estimation

The negative log-likelihood is minimized with
[`nlminb`](https://rdrr.io/r/stats/nlminb.html) (default) or with the
BFGS method of [`optim`](https://rdrr.io/r/stats/optim.html), with the
gradient computed by automatic differentiation in TMB; see
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md).
The responses are used as given. Standard errors come from the inverse
of the Hessian of the negative log-likelihood at the estimates.

Without starting values in `control`, the coefficients of the families
`"kw"`, `"beta"`, `"ekw"` and `"mc"` start at zero. With a bounded link,
zero puts the parameter in the middle of its range, so the fit also
starts from the point with the bounded parameters at 1, where the bound
and the design allow it, and, for these four families, from the
estimates under the log link. The solution with the highest
log-likelihood is kept.

The log-likelihood of `"kw"`, `"beta"`, `"ekw"` and `"mc"` can also have
several local maxima, so a search with closed-form derivatives follows.
It starts from zero, from the bounded parameters at 1, from fits with
the covariates of one parameter at a time and, for `"ekw"` and `"mc"`,
from the `"kw"` and `"beta"` estimates. If it finds a maximum with a
log-likelihood higher by more than 0.01, the optimizer starts again from
that point. Solutions with weakly identified parameters (`weak`) are not
used, and a solution without standard errors does not replace one that
has them. There is no search when `maxit` in `control` is below 150.

For `"gkw"`, `"kkw"` and `"bkw"` the log-likelihood can have several
local maxima and nearly flat directions, so the fit starts from several
points and keeps the solution with the highest log-likelihood: zero and,
with bounded links, the bounded parameters at 1; the same points with
\\\delta\\ at 1 and at \\e^2\\; the estimates of the nested families
(`"kw"` and `"ekw"` for `"kkw"`, with \\\delta = 0.01\\ in place of
their \\\delta = 0\\; `"kw"` and `"beta"` for `"bkw"`; `"kkw"` and
`"bkw"` for `"gkw"`); and a nested estimate with \\\delta\\ below 0.001,
moved to \\\delta = 1\\.

Last, the fit is compared with the fits of its nested families. If one
of them has a higher log-likelihood, the optimizer starts again from its
estimates and the solution with the higher log-likelihood is kept, even
without standard errors. The log-likelihood of a fit is then not below
that of a nested family, up to numerical error, when both fits have the
same linear predictors for the shared parameters, links and control
settings, every formula part has an intercept, the links can represent
the values that the nested family fixes, and `control` has no `start`
and a `maxit` of at least 150. The optimizer can still fail next to a
limit of the parameter space, and a solution found this way need not be
the global maximum.

### Weights

The weights are case (frequency) weights: the fit maximizes \\\sum_i w_i
\log f(y_i)\\, so an integer weight \\m\\ gives the estimates,
log-likelihood and standard errors of the data with that observation
repeated \\m\\ times. Non-integer weights are accepted and read the same
way. Multiplying all weights by a constant does not change the
estimates; it multiplies the log-likelihood by the constant and divides
`vcov` by it. Missing weights follow `na.action`; negative or infinite
weights are errors.

Observations with zero weight are left out of the fit, and the design
matrices must have full column rank on the other observations. They keep
fitted values, predictions and residuals, which are then out-of-sample
values. [`nobs()`](https://rdrr.io/r/stats/nobs.html) counts the
observations with positive weight, as in
[`glm`](https://rdrr.io/r/stats/glm.html) and `betareg`; `df.residual`
and [`BIC()`](https://rdrr.io/r/stats/AIC.html) use that count, so they
differ from those of the data with repeated observations. Residuals are
not multiplied by the weights.

The standard errors are those of case weights. They are not valid for
sampling (survey) weights, which need a sandwich estimator; see
[`estfun.gkwreg`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md).

### Warnings

A fit is returned with a warning in each of these cases: the optimizer
did not converge (`convergence` is `FALSE`); the Hessian is not positive
definite (`se` and `vcov` are `NA`); a fitted parameter is at the
boundary of the parameter space (`boundary` is `TRUE`); the standard
error of a linear predictor is 20 or more (`weak`). The last two
indicate that the data do not determine all parameters of the family and
that a nested family may be adequate.

## References

Carrasco, J. M. F., Ferrari, S. L. P., & Cordeiro, G. M. (2010). A new
generalized Kumaraswamy distribution. *arXiv preprint* arXiv:1004.0911.

Cordeiro, G. M., & de Castro, M. (2011). A new family of generalized
distributions. *Journal of Statistical Computation and Simulation*,
**81**(7), 883–898.
[doi:10.1080/00949650903530745](https://doi.org/10.1080/00949650903530745)

Ferrari, S. L. P., & Cribari-Neto, F. (2004). Beta regression for
modelling rates and proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.
[doi:10.1080/0266476042000214501](https://doi.org/10.1080/0266476042000214501)

Jones, M. C. (2009). Kumaraswamy's distribution: A beta-type
distribution with some tractability advantages. *Statistical
Methodology*, **6**(1), 70–81.
[doi:10.1016/j.stamet.2008.04.001](https://doi.org/10.1016/j.stamet.2008.04.001)

Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M.
(2016). TMB: Automatic Differentiation and Laplace Approximation.
*Journal of Statistical Software*, **70**(5), 1–21.
[doi:10.18637/jss.v070.i05](https://doi.org/10.18637/jss.v070.i05)

Kumaraswamy, P. (1980). A generalized probability density function for
double-bounded random processes. *Journal of Hydrology*, **46**(1-2),
79–88.
[doi:10.1016/0022-1694(80)90036-0](https://doi.org/10.1016/0022-1694%2880%2990036-0)

Lopes, J. E., & Bonat, W. H. (2026). gkwreg: An R Package for
Generalized Kumaraswamy Regression Models for Bounded Data. *Journal of
Open Source Software*, **11**(117), 8991.
[doi:10.21105/joss.08991](https://doi.org/10.21105/joss.08991)

Zeileis, A., & Croissant, Y. (2010). Extended Model Formulas in R:
Multiple Parts and Multiple Responses. *Journal of Statistical
Software*, **34**(1), 1–13.
[doi:10.18637/jss.v034.i01](https://doi.org/10.18637/jss.v034.i01)

## See also

[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md),
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md),
[`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md),
[`plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md),
[`anova.gkwreg`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md);
[`dgkw`](https://evandeilton.github.io/gkwdist/reference/dgkw.html) for
the distributions.

## Examples

``` r
data(GasolineYield)

# Kumaraswamy regression: alpha depends on batch and temp, beta is constant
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
#> alpha:(Intercept)  0.668859   0.169275   3.951 7.77e-05 ***
#> alpha:batch1       0.838084   0.031232  26.834  < 2e-16 ***
#> alpha:batch2       0.591329   0.032831  18.011  < 2e-16 ***
#> alpha:batch3       0.710300   0.030420  23.349  < 2e-16 ***
#> alpha:batch4       0.466712   0.028574  16.334  < 2e-16 ***
#> alpha:batch5       0.520231   0.028490  18.260  < 2e-16 ***
#> alpha:batch6       0.449836   0.029642  15.176  < 2e-16 ***
#> alpha:batch7       0.224711   0.027308   8.229  < 2e-16 ***
#> alpha:batch8       0.203218   0.028789   7.059 1.68e-12 ***
#> alpha:batch9       0.141716   0.032193   4.402 1.07e-05 ***
#> alpha:temp         0.005282   0.000124  42.592  < 2e-16 ***
#> beta:(Intercept)  28.865177   4.384378   6.584 4.59e-11 ***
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

# Beta regression with a linear predictor for each parameter
fit_beta <- gkwreg(yield ~ batch + temp | temp,
  data = GasolineYield, family = "beta"
)
AIC(fit_kw, fit_beta)
#>          df       AIC
#> fit_kw   12 -169.9361
#> fit_beta 13 -149.3683

# A bounded link: alpha in (0, 5)
data(StressAnxiety)
fit_logit <- gkwreg(anxiety ~ stress | stress,
  data = StressAnxiety, family = "kw",
  link = list(alpha = "logit"), link_scale = list(alpha = 5)
)
coef(fit_logit)
#> alpha:(Intercept)      alpha:stress  beta:(Intercept)       beta:stress 
#>         -1.576073          0.649168          3.677910         -3.988999 

# \donttest{
# Kumaraswamy-Kumaraswamy regression, compared with its nested kw model
data(MockJurors)
fit_kkw <- gkwreg(confidence ~ verdict * conflict,
  data = MockJurors, family = "kkw"
)
anova(update(fit_kkw, family = "kw"), fit_kkw)
#> Analysis of Deviance Table
#> 
#> Model 1: confidence ~ verdict * conflict, family = "kw"
#> Model 2: confidence ~ verdict * conflict, family = "kkw"
#> 
#>                                Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#> update(fit_kkw, family = "kw")  99.00000  -70.88521                       
#> fit_kkw                         97.00000  -72.40730  2  1.52209  0.46718  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# }
```
