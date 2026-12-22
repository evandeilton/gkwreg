# Formula of a generalized Kumaraswamy regression model

Returns the formula of a fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
formula(x, ...)
```

## Arguments

- x:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

The formula of the fit. A formula with more than one right-hand side
part is returned with class `"Formula"`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`update.gkwreg`](https://evandeilton.github.io/gkwreg/reference/update.gkwreg.md),
[`terms.gkwreg`](https://evandeilton.github.io/gkwreg/reference/terms.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp | temp, data = GasolineYield, family = "kw")
formula(fit)
#> yield ~ batch + temp | temp
#> <environment: 0x55970c15c028>
```
