# Bayesian information criterion of generalized Kumaraswamy regression models

Computes \\-2\ell + p \log n\\ for one or more fitted models, with
\\\ell\\ the maximized log-likelihood, \\p\\ the number of estimated
coefficients and \\n\\ the number of observations. With case weights,
\\n\\ is the number of observations with positive weight, as in
`betareg`, so the value differs from that of the data with repeated
observations.

## Usage

``` r
# S3 method for class 'gkwreg'
BIC(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Optionally more fitted model objects.

## Value

For one model, a number. For several models, a data frame with one row
per model, named after the arguments of the call, and the columns `df`
and `BIC`.

## References

Schwarz, G. (1978). Estimating the dimension of a model. *The Annals of
Statistics*, **6**(2), 461–464.
[doi:10.1214/aos/1176344136](https://doi.org/10.1214/aos/1176344136)

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`logLik.gkwreg`](https://evandeilton.github.io/gkwreg/reference/logLik.gkwreg.md),
[`AIC.gkwreg`](https://evandeilton.github.io/gkwreg/reference/AIC.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit1 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
fit2 <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
BIC(fit1)
#> [1] -70.50538
BIC(fit1, fit2)
#>      df        BIC
#> fit1  3  -70.50538
#> fit2 12 -152.34722
```
