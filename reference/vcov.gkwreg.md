# Covariance matrix of the coefficients of a generalized Kumaraswamy regression model

Returns the estimated covariance matrix of the regression coefficients
of a fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
vcov(object, complete = TRUE, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- complete:

  Not used.

- ...:

  Not used.

## Value

A symmetric matrix with rows and columns named as the coefficients. All
entries are `NA` when the Hessian is not positive definite. For a model
fitted with `hessian = FALSE` in
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
the value is `NULL`, with a warning.

## Details

The matrix is the inverse of the Hessian of the negative log-likelihood
at the estimates, computed by automatic differentiation when the model
is fitted.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`confint.gkwreg`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md),
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
vcov(fit)
#>                   alpha:(Intercept)    alpha:temp beta:(Intercept)
#> alpha:(Intercept)       0.465758449 -1.339481e-03      2.042731443
#> alpha:temp             -0.001339481  4.031173e-06     -0.005777579
#> beta:(Intercept)        2.042731443 -5.777579e-03      9.821269221
#> beta:temp              -0.005794495  1.706989e-05     -0.027536937
#>                       beta:temp
#> alpha:(Intercept) -5.794495e-03
#> alpha:temp         1.706989e-05
#> beta:(Intercept)  -2.753694e-02
#> beta:temp          8.006433e-05
```
