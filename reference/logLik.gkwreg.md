# Log-likelihood of a generalized Kumaraswamy regression model

Returns the maximized log-likelihood of a fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
logLik(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

An object of class `"logLik"`: the log-likelihood with the attributes
`df`, the number of estimated coefficients, and `nobs`, the number of
observations with positive weight.

## Details

The log-likelihood is \\\ell = \sum\_{i=1}^n \log f(y_i; \alpha_i,
\beta_i, \gamma_i, \delta_i, \lambda_i)\\, with \\f\\ the density given
in [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
at the estimated coefficients. With case weights \\w_i\\, each term is
multiplied by \\w_i\\.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`AIC.gkwreg`](https://evandeilton.github.io/gkwreg/reference/AIC.gkwreg.md),
[`BIC.gkwreg`](https://evandeilton.github.io/gkwreg/reference/BIC.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
logLik(fit)
#> 'log Lik.' 96.96803 (df=12)
```
