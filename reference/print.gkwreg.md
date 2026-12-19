# Print Method for Generalized Kumaraswamy Regression Models

Print method for objects of class `"gkwreg"`. Provides a concise summary
of the fitted model.

## Usage

``` r
# S3 method for class 'gkwreg'
print(x, digits = max(3, getOption("digits") - 3), ...)
```

## Arguments

- x:

  An object of class `"gkwreg"`, typically obtained from
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- digits:

  Minimum number of significant digits to print. Default is
  `max(3, getOption("digits") - 3)`.

- ...:

  Additional arguments passed to or from other methods.

## Value

The object `x`, invisibly.

## Details

The print method shows the call, the quartiles of the response residuals
(observed minus fitted mean), the coefficient estimates, the link
functions, the number of observations and residual degrees of freedom,
the deviance (\\-2\\ times the log-likelihood), AIC, log-likelihood,
BIC, Efron's pseudo R-squared and the RMSE.

The last lines report the optimizer: the number of iterations when the
optimizer counts them (`nlminb`) and the number of objective function
evaluations otherwise. A fit that did not converge is flagged with
`"Warning: Algorithm did not converge"` followed by the optimizer
message. For standard errors and significance tests, use
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md).

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md)

## Author

Lopes, J. E.

## Examples

``` r
# \donttest{
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
print(fit)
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
#>          0.203218          0.141716          0.005282         28.865181 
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

# With more digits
print(fit, digits = 5)
#> 
#> Call:  gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Response Residuals: 
#>        Min         1Q     Median         3Q        Max 
#> -0.0279498 -0.0078183  0.0037239  0.0097885  0.0199917 
#> 
#> Coefficients:
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>         0.6688587         0.8380839         0.5913296         0.7102996 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>         0.4667119         0.5202309         0.4498360         0.2247109 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>         0.2032177         0.1417159         0.0052821        28.8651811 
#> 
#> Link functions:  alpha = log, beta = log
#> 
#> Number of observations: 32;  Residual degrees of freedom: 20
#> Residual Deviance: -193.94   AIC: -169.94
#> Log-Lik: 96.968,  BIC: -152.35 
#> R-squared: 0.98539,  RMSE: 0.012755 
#> 
#> Number of optimizer iterations: 69
#> 
# }
```
