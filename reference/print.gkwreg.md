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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
print(fit)
#> 
#> Call:  gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Response Residuals: 
#>       Min        1Q    Median        3Q       Max 
#> -0.030575 -0.007526  0.003631  0.009396  0.015936 
#> 
#> Coefficients:
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>          0.668826          0.838096          0.591265          0.710351 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>          0.466707          0.520260          0.449854          0.224756 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>          0.203268          0.141651          0.005282         28.863959 
#> 
#> Link functions:  alpha = log, beta = log
#> 
#> Number of observations: 32;  Residual degrees of freedom: 20
#> Residual Deviance: -193.9    AIC: -169.9
#> Log-Lik: 96.97,  BIC: -152.3 
#> R-squared: 0.9852,  RMSE: 0.01282 
#> 
#> Warning: Algorithm did not converge
#> Number of optimizer iterations: 69
#> Message: false convergence (8)
#> 

# With more digits
print(fit, digits = 5)
#> 
#> Call:  gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Response Residuals: 
#>        Min         1Q     Median         3Q        Max 
#> -0.0305745 -0.0075257  0.0036307  0.0093963  0.0159358 
#> 
#> Coefficients:
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>         0.6688259         0.8380958         0.5912652         0.7103507 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>         0.4667067         0.5202601         0.4498544         0.2247557 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>         0.2032676         0.1416512         0.0052821        28.8639594 
#> 
#> Link functions:  alpha = log, beta = log
#> 
#> Number of observations: 32;  Residual degrees of freedom: 20
#> Residual Deviance: -193.94   AIC: -169.94
#> Log-Lik: 96.969,  BIC: -152.35 
#> R-squared: 0.98524,  RMSE: 0.012823 
#> 
#> Warning: Algorithm did not converge
#> Number of optimizer iterations: 69
#> Message: false convergence (8)
#> 
# }
```
