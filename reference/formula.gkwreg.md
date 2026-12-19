# Extract Formula from GKw Regression Model

Extracts the model formula from a fitted Generalized Kumaraswamy
regression model object. Properly handles formulas with up to 5 parts.

## Usage

``` r
# S3 method for class 'gkwreg'
formula(x, ...)
```

## Arguments

- x:

  An object of class `"gkwreg"`.

- ...:

  Currently not used.

## Value

The formula used to fit the model. For multi-part formulas, returns an
object of class `"Formula"`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`update.gkwreg`](https://evandeilton.github.io/gkwreg/reference/update.gkwreg.md)

## Author

Lopes, J. E.

## Examples

``` r
# \donttest{
data(GasolineYield)

# Simple formula
fit1 <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
formula(fit1)
#> yield ~ batch + temp
#> <environment: 0x5624ba7ad778>

# Two-part formula
fit2 <- gkwreg(yield ~ temp | batch, data = GasolineYield, family = "kw")
formula(fit2)
#> yield ~ temp | batch
#> <environment: 0x5624ba7ad778>

# Five-part formula
fit3 <- gkwreg(yield ~ temp | batch | temp | 1 | 1,
  data = GasolineYield, family = "gkw"
)
#> Warning: Optimizer did not converge: iteration limit reached without convergence (10).
#>   Estimates and inference may be unreliable.
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, gamma, delta, lambda).
#>   Estimates and inference may be unreliable.
formula(fit3)
#> yield ~ temp | batch | temp | 1 | 1
#> <environment: 0x5624ba7ad778>
# }
```
