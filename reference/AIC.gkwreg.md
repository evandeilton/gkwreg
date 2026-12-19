# Akaike information criterion of generalized Kumaraswamy regression models

Computes \\-2\ell + k p\\ for one or more fitted models, with \\\ell\\
the maximized log-likelihood and \\p\\ the number of estimated
coefficients.

## Usage

``` r
# S3 method for class 'gkwreg'
AIC(object, ..., k = 2)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Optionally more fitted model objects.

- k:

  Penalty per coefficient. Default `2`.

## Value

For one model, a number. For several models, a data frame with one row
per model, named after the arguments of the call, and the columns `df`
and `AIC`.

## References

Akaike, H. (1974). A new look at the statistical model identification.
*IEEE Transactions on Automatic Control*, **19**(6), 716–723.
[doi:10.1109/TAC.1974.1100705](https://doi.org/10.1109/TAC.1974.1100705)

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`logLik.gkwreg`](https://evandeilton.github.io/gkwreg/reference/logLik.gkwreg.md),
[`BIC.gkwreg`](https://evandeilton.github.io/gkwreg/reference/BIC.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit1 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
fit2 <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
AIC(fit1)
#> [1] -74.90259
AIC(fit1, fit2)
#>      df        AIC
#> fit1  3  -74.90259
#> fit2 12 -169.93605
```
