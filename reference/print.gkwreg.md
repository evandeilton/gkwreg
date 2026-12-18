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
#> -0.029980 -0.009194  0.003392  0.007891  0.016676 
#> 
#> Coefficients:
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>          0.669891          0.838120          0.591222          0.710176 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>          0.466629          0.520248          0.449796          0.224739 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>          0.203245          0.141747          0.005282         28.892380 
#> 
#> Link functions:  alpha = log, beta = log
#> 
#> Number of observations: 32;  Residual degrees of freedom: 20
#> Residual Deviance: -193.9    AIC: -169.9
#> Log-Lik: 96.97,  BIC: -152.4 
#> R-squared: 0.9853,  RMSE: 0.0128 
#> 
#> Warning: Algorithm did not converge
#> Number of optimizer iterations: 72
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
#> -0.0299795 -0.0091944  0.0033916  0.0078912  0.0166762 
#> 
#> Coefficients:
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>          0.669891          0.838120          0.591222          0.710176 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>          0.466629          0.520248          0.449796          0.224739 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>          0.203245          0.141747          0.005282         28.892380 
#> 
#> Link functions:  alpha = log, beta = log
#> 
#> Number of observations: 32;  Residual degrees of freedom: 20
#> Residual Deviance: -193.94   AIC: -169.94
#> Log-Lik: 96.969,  BIC: -152.35 
#> R-squared: 0.9853,  RMSE: 0.012795 
#> 
#> Warning: Algorithm did not converge
#> Number of optimizer iterations: 72
#> Message: false convergence (8)
#> 
# }
```
