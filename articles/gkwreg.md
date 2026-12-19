# Getting started with gkwreg

gkwreg fits regression models for responses in the open interval (0, 1),
such as proportions, rates and indices, by maximum likelihood. The
response follows a distribution of the Generalized Kumaraswamy (GKw)
family and each distribution parameter may have its own linear
predictor.

## The model

The GKw distribution has five parameters, \alpha, \beta, \gamma, \lambda
\> 0 and \delta \ge 0, and density

f(y) = \frac{\lambda \alpha \beta}{B(\gamma, \delta + 1)}\\ y^{\alpha -
1} (1 - y^{\alpha})^{\beta - 1} \left\[1 - (1 -
y^{\alpha})^{\beta}\right\]^{\gamma \lambda - 1} \left\\1 - \left\[1 -
(1 - y^{\alpha})^{\beta}\right\]^{\lambda} \right\\^{\delta}, \qquad 0
\< y \< 1,

where B is the beta function. Fixing some parameters gives six
sub-families, selected with the argument `family`:

| `family` | Distribution | Modeled parameters | Fixed parameters |
|:---|:---|:---|:---|
| `"gkw"` | Generalized Kumaraswamy | \alpha, \beta, \gamma, \delta, \lambda | none |
| `"bkw"` | Beta-Kumaraswamy | \alpha, \beta, \gamma, \delta | \lambda = 1 |
| `"kkw"` | Kumaraswamy-Kumaraswamy | \alpha, \beta, \delta, \lambda | \gamma = 1 |
| `"ekw"` | Exponentiated Kumaraswamy | \alpha, \beta, \lambda | \gamma = 1, \delta = 0 |
| `"mc"` | McDonald | \gamma, \delta, \lambda | \alpha = \beta = 1 |
| `"kw"` | Kumaraswamy | \alpha, \beta | \gamma = 1, \delta = 0, \lambda = 1 |
| `"beta"` | Beta | \gamma, \delta | \alpha = \beta = \lambda = 1 |

The `"beta"` family is the Beta distribution with shape parameters
\gamma and \delta + 1.

Each modeled parameter \theta has a linear predictor, g(\theta_i) =
x_i^\top b\_\theta. The default link g is the logarithm for every
parameter; the bounded links `"logit"`, `"probit"`, `"cauchy"` and
`"cloglog"` map the linear predictor to (0, s), with s given by
`link_scale`. The formula has one right-hand side part per modeled
parameter, separated by `|` and in the order of the table:
`y ~ x1 + x2 | x1` models the first parameter with `x1` and `x2` and the
second with `x1`; omitted parts are intercept-only.

## Fitting a model

`FoodExpenditure` has the income, the food expenditure and the number of
persons of 38 households. The response is the share of income spent on
food. A Kumaraswamy model with \alpha depending on income and household
size and \beta depending on household size is:

``` r

library(gkwreg)
data(FoodExpenditure)

fit <- gkwreg(I(food / income) ~ income + persons | persons,
  data = FoodExpenditure, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = I(food/income) ~ income + persons | persons, 
#>     data = FoodExpenditure, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2426 -0.0393  0.0169 -0.0021  0.0354  0.1821 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  2.277047   0.206025  11.052  < 2e-16 ***
#> alpha:income      -0.005079   0.001386  -3.664 0.000248 ***
#> alpha:persons     -0.107534   0.046964  -2.290 0.022037 *  
#> beta:(Intercept)   9.900464   1.600602   6.185 6.19e-10 ***
#> beta:persons      -1.098719   0.305446  -3.597 0.000322 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.8732  2.6808
#> alpha:income      -0.0078 -0.0024
#> alpha:persons     -0.1996 -0.0155
#> beta:(Intercept)   6.7633 13.0376
#> beta:persons      -1.6974 -0.5001
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 5.032
#> beta: 1374
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 38 
#> Number of parameters: 5 
#> Residual degrees of freedom: 33 
#> Log-likelihood: 50.01 
#> AIC: -90.01 
#> BIC: -81.82 
#> RMSE: 0.07704 
#> Efron's R2: 0.4068 
#> Mean Absolute Error: 0.057 
#> 
#> Convergence status: Successful 
#> Iterations: 30
```

The coefficients are on the scale of the link, here the logarithm of
each parameter, and are labeled with the parameter they belong to. The
coefficient of `income` in \alpha is -0.0051 (95% Wald interval -0.0078
to -0.0024). The effect of a covariate on the mean share depends on all
parameters and is read from predictions, as shown below. The fit used 38
observations and 5 coefficients, with log-likelihood 50.01.

## Comparing models

Nested models of the same family are compared with a likelihood ratio
test. The model with constant \beta is nested in `fit`:

``` r

fit0 <- gkwreg(I(food / income) ~ income + persons,
  data = FoodExpenditure, family = "kw"
)
lrtest(fit0, fit)
#> 
#>  Likelihood Ratio Test for Nested GKw Models
#> 
#> data:  fit0 vs fit
#> LRT = 8.4733, df = 1, p-value = 0.003604
```

The statistic is 8.47 on 1 degree of freedom (p-value 0.0036), so the
data support a \beta that changes with household size.
`anova(fit0, fit)` gives the same test as an analysis of deviance table.

Families that are not nested, such as Kumaraswamy and beta, are compared
with information criteria:

``` r

fit_beta <- update(fit, family = "beta")
AIC(fit, fit_beta)
#>          df       AIC
#> fit       5 -90.01001
#> fit_beta  5 -87.60498
```

The Kumaraswamy model has the smaller AIC, by 2.41 units. With 38
observations a difference of this size is modest evidence, not a firm
ranking.

## Fitted values and predictions

[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns the
estimated mean of each observation.
[`predict()`](https://rdrr.io/r/stats/predict.html) computes the same
and other quantities, for the data of the fit or for new data:

``` r

new_households <- data.frame(income = c(40, 60, 80), persons = c(2, 4, 6))

# Mean share of income spent on food
predict(fit, newdata = new_households, type = "response")
#> [1] 0.2802846 0.2815312 0.3378308

# Quantiles 10%, 50% and 90% of the share, one row per household
predict(fit,
  newdata = new_households, type = "quantile",
  at = c(0.1, 0.5, 0.9), elementwise = FALSE
)
#>            0.1       0.5       0.9
#> [1,] 0.2119753 0.2843075 0.3427874
#> [2,] 0.1903029 0.2846729 0.3677683
#> [3,] 0.1954350 0.3387195 0.4777482

# Distribution parameters
predict(fit, newdata = new_households, type = "parameter")
#>      alpha       beta gamma delta lambda
#> 1 6.416238 2215.03917     1     0      1
#> 2 4.674818  246.06289     1     0      1
#> 3 3.406034   27.33448     1     0      1
```

A household of 2 persons with income 40 is expected to spend 28.0% of
its income on food, and a household of 6 persons with income 80, 33.8%.

## Residuals and diagnostics

[`residuals()`](https://rdrr.io/r/stats/residuals.html) returns
response, quantile, Cox-Snell or Pearson residuals. Quantile residuals
are standard normal when the model is correct:

``` r

r <- residuals(fit, type = "quantile")
round(c(mean = mean(r), sd = sd(r)), 3)
#>  mean    sd 
#> 0.000 1.017
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws four
panels: residuals against the observation index, residuals against the
linear predictor, a half-normal plot of the absolute residuals with a
simulated envelope, and observed against fitted values. The argument
`seed` makes the envelope reproducible.

``` r

old_par <- par(mfrow = c(2, 2))
plot(fit, seed = 2026)
```

![](gkwreg_files/figure-html/diagnostics-1.png)

``` r

par(old_par)
```

Points outside the envelope, or a pattern in the first two panels,
indicate lack of fit.

## Choosing a family and reading the warnings

Start with a two-parameter family (`"kw"` or `"beta"`) and move to a
larger one only when the diagnostics or the information criteria ask for
it. The three-parameter families (`"ekw"`, `"mc"`) add one shape
parameter. The four- and five-parameter families (`"bkw"`, `"kkw"`,
`"gkw"`) are flexible, but different parameter combinations can give
nearly the same density, so their parameters are often weakly identified
in samples of moderate size, their likelihood may have several local
maxima, and they take longer to fit.

Every fit reports its status in three components: `convergence` (the
optimizer converged), `boundary` (a fitted parameter is at the boundary
of the parameter space) and `weak` (one flag per modeled parameter,
`TRUE` when the standard error of its linear predictor is 20 or more). A
warning is issued when any of them signals a problem. A four-parameter
model for the food expenditure data shows it:

``` r

messages <- character()
fit_bkw <- withCallingHandlers(
  gkwreg(I(food / income) ~ income + persons,
    data = FoodExpenditure, family = "bkw"
  ),
  warning = function(w) {
    # Keep the message and continue
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
cat(messages, sep = "\n")
#> Weakly identified parameters (beta, delta): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.

fit_bkw$convergence
#> [1] TRUE
fit_bkw$boundary
#> [1] FALSE
fit_bkw$weak
#> alpha  beta gamma delta 
#> FALSE  TRUE FALSE  TRUE

fit_kw <- update(fit_bkw, family = "kw")
AIC(fit_kw, fit_bkw)
#>         df       AIC
#> fit_kw   4 -83.53671
#> fit_bkw  6 -80.28778
```

The optimizer converged, and the data do not separate the parameters
beta and delta: their estimates and standard errors are unreliable, and
tests on them are not valid. The fitted means may still be usable, yet
the extra parameters do not pay for themselves: the AIC of the
four-parameter model is -80.29, against -83.54 for the Kumaraswamy model
with the same linear predictor. When a fit warns, prefer a smaller
family, reduce the number of covariates in the flagged parameters, or
try other starting values with `gkw_control(start = )`.

## Where to go next

- [`vignette("advanced", package = "gkwreg")`](https://evandeilton.github.io/gkwreg/articles/advanced.md)
  covers links and their bounds, tests across families, intervals for
  predicted means, optimizer settings and custom diagnostics.
- [`?gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  describes the families, the links and the components of a fitted
  model;
  [`?gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  describes the optimizer settings.
- [`?predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md),
  [`?residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md)
  and
  [`?plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)
  describe all prediction types, residual types and plot options.
- The article “gkwreg and betareg: simulated and real data” on the
  [package website](https://evandeilton.github.io/gkwreg/) compares the
  families with beta regression on simulated data and on the data sets
  of the package.
- The package [gkwdist](https://CRAN.R-project.org/package=gkwdist)
  provides the density, distribution, quantile and random generation
  functions of all seven families.
