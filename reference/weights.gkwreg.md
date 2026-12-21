# Case weights of a generalized Kumaraswamy regression model

Returns the case weights of a fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
weights(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

The `weights` of the fit as a double vector, one value per observation,
zeros included; `NULL` for a fit without weights.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`nobs.gkwreg`](https://evandeilton.github.io/gkwreg/reference/nobs.gkwreg.md)

## Examples

``` r
data(GasolineYield)
w <- rep(1:2, length.out = nrow(GasolineYield))
fit <- gkwreg(yield ~ batch + temp,
  data = GasolineYield, family = "kw",
  weights = w
)
head(weights(fit))
#> [1] 1 2 1 2 1 2
```
