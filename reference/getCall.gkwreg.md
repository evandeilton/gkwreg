# Call of a generalized Kumaraswamy regression model

Returns the call that fitted a `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
getCall(x, ...)
```

## Arguments

- x:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

The matched call.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`update.gkwreg`](https://evandeilton.github.io/gkwreg/reference/update.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
getCall(fit)
#> gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw")
```
