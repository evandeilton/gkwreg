# Summary of a generalized Kumaraswamy regression model

Computes the coefficient table, Wald confidence intervals and fit
statistics of a fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
summary(object, conf.level = 0.95, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- conf.level:

  Confidence level of the intervals. Default `0.95`.

- ...:

  Not used.

## Value

An object of class `"summary.gkwreg"`: a list with components

- call:

  The call of the fit.

- family:

  The family.

- coefficients:

  A data frame with the columns `Estimate`, `Std. Error`, `z value` and
  `Pr(>|z|)`.

- conf.int:

  A matrix with the limits of the confidence intervals, with column
  names such as `"2.5 %"` and `"97.5 %"`, or `NULL`.

- link:

  Named list with the link of every modeled parameter.

- fitted_parameters:

  Named list with the mean over the observations of each distribution
  parameter.

- residuals:

  Named numeric vector with `Min`, `1Q`, `Median`, `Mean`, `3Q` and
  `Max` of the response residuals.

- nobs, npar, df.residual:

  Number of observations, number of coefficients and their difference.

- loglik, aic, bic:

  Log-likelihood and information criteria.

- rmse, efron_r2, mean_absolute_error:

  Root mean squared error, Efron's pseudo R-squared and mean absolute
  error of the response residuals.

- convergence:

  `TRUE` if the fit converged; see
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- iterations:

  Number of optimizer iterations; `NA` for `method = "BFGS"`.

- conf.level:

  The confidence level.

## Details

The z values are the estimates divided by their standard errors and the
p-values are two-sided, from the standard normal distribution. The
confidence intervals are estimate \\\pm\\ normal quantile times standard
error. For a model fitted with `hessian = FALSE` in
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md),
the coefficient table has the estimates only and `conf.int` is `NULL`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`print.summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/print.summary.gkwreg.md),
[`confint.gkwreg`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
s <- summary(fit)
s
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
s$coefficients
#>                       Estimate   Std. Error   z value      Pr(>|z|)
#> alpha:(Intercept)  0.668858515 0.1692753075  3.951306  7.772591e-05
#> alpha:batch1       0.838083840 0.0312324779 26.833729 1.306187e-158
#> alpha:batch2       0.591329506 0.0328315328 18.011023  1.596493e-72
#> alpha:batch3       0.710299681 0.0304204440 23.349419 1.397028e-120
#> alpha:batch4       0.466711983 0.0285736974 16.333622  5.690311e-60
#> alpha:batch5       0.520230966 0.0284905135 18.259796  1.729359e-74
#> alpha:batch6       0.449836013 0.0296414610 15.175906  5.106803e-52
#> alpha:batch7       0.224710940 0.0273084247  8.228631  1.893657e-16
#> alpha:batch8       0.203217819 0.0287886140  7.058965  1.677473e-12
#> alpha:batch9       0.141716007 0.0321927323  4.402112  1.072023e-05
#> alpha:temp         0.005282135 0.0001240177 42.591797  0.000000e+00
#> beta:(Intercept)  28.865177105 4.3843778521  6.583643  4.590597e-11
```
