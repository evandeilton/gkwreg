# Number of observations of a generalized Kumaraswamy regression model

Returns the number of observations used in the fit of a `"gkwreg"`
model: with case weights, those with positive weight.

## Usage

``` r
# S3 method for class 'gkwreg'
nobs(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

An integer.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
nobs(fit)
#> [1] 32
```
