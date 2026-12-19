# Print a generalized Kumaraswamy regression model

Prints the call, the coefficients and the main fit statistics of a
fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
print(x, digits = max(3, getOption("digits") - 3), ...)
```

## Arguments

- x:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- digits:

  Number of significant digits. Default
  `max(3, getOption("digits") - 3)`.

- ...:

  Not used.

## Value

The object `x`, invisibly.

## Details

The output shows the call, the quartiles of the response residuals
(observed minus fitted mean), the coefficients, the link functions, the
number of observations and residual degrees of freedom, the deviance
(\\-2\\ times the log-likelihood), AIC, log-likelihood, BIC, Efron's
pseudo R-squared and the root mean squared error.

The last lines give the number of optimizer iterations (`nlminb`) or of
objective function evaluations (`BFGS`). A fit that did not converge is
marked with `"Warning: Algorithm did not converge"` and the optimizer
message.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
print(fit, digits = 4)
#> 
#> Call:  gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Response Residuals: 
#>       Min        1Q    Median        3Q       Max 
#> -0.027950 -0.007818  0.003724  0.009788  0.019992 
#> 
#> Coefficients:
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>          0.668859          0.838084          0.591330          0.710300 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>          0.466712          0.520231          0.449836          0.224711 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>          0.203218          0.141716          0.005282         28.865177 
#> 
#> Link functions:  alpha = log, beta = log
#> 
#> Number of observations: 32;  Residual degrees of freedom: 20
#> Residual Deviance: -193.9    AIC: -169.9
#> Log-Lik: 96.97,  BIC: -152.3 
#> R-squared: 0.9854,  RMSE: 0.01275 
#> 
#> Number of optimizer iterations: 69
#> 
```
