# Number of Observations for GKw Regression Models

Extracts the number of observations from a fitted Generalized
Kumaraswamy regression model.

## Usage

``` r
# S3 method for class 'gkwreg'
nobs(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, typically obtained from
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Currently not used.

## Value

Integer representing the number of observations used in model fitting.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)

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
nobs(fit)
#> [1] 32
# }
```
