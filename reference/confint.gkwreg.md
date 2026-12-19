# Confidence intervals for the coefficients of a generalized Kumaraswamy regression model

Computes Wald confidence intervals for the regression coefficients of a
fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
confint(object, parm, level = 0.95, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- parm:

  Coefficients for which intervals are computed, as a vector of names or
  of positions. If missing, all coefficients.

- level:

  Confidence level, in (0, 1). Default `0.95`.

- ...:

  Not used.

## Value

A matrix with one row per coefficient and the columns of the lower and
upper limits, labeled with their percentages (`"2.5 %"` and `"97.5 %"`
by default).

## Details

The limits are \\\hat{\theta} \pm z\_{1 - (1 - level)/2}\\
SE(\hat{\theta})\\, with the standard errors of the fit. A model fitted
with `hessian = FALSE` in
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
has no standard errors and gives an error; standard errors that are `NA`
give `NA` limits with a warning.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`vcov.gkwreg`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
confint(fit)
#>                         2.5 %       97.5 %
#> alpha:(Intercept) -1.15234153  1.522872038
#> alpha:temp        -0.00138232  0.006488026
#> beta:(Intercept)   0.14331676 12.427941502
#> beta:temp         -0.02338599  0.011689001
confint(fit, parm = "alpha:temp", level = 0.9)
#>                      5 %        95 %
#> alpha:temp -0.0007496487 0.005855354
```
