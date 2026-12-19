# Family of a generalized Kumaraswamy regression model

Returns the name of the distribution family of a fitted `"gkwreg"`
model.

## Usage

``` r
# S3 method for class 'gkwreg'
family(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

A character string: `"gkw"`, `"bkw"`, `"kkw"`, `"ekw"`, `"mc"`, `"kw"`
or `"beta"`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
family(fit)
#> [1] "kw"
```
