# Coefficients of a generalized Kumaraswamy regression model

Returns the estimated regression coefficients of a fitted `"gkwreg"`
model.

## Usage

``` r
# S3 method for class 'gkwreg'
coef(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

A named numeric vector with the coefficients of all modeled parameters,
on the scale of the linear predictors. The names have the form
`"parameter:term"`, such as `"alpha:(Intercept)"` and `"beta:temp"`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`vcov.gkwreg`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md),
[`confint.gkwreg`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
coef(fit)
#> alpha:(Intercept)        alpha:temp  beta:(Intercept)         beta:temp 
#>       0.185265256       0.002552853       6.285629130      -0.005848497 
```
