# Update and refit a generalized Kumaraswamy regression model

Changes the formula, the data or other arguments of the call of a fitted
`"gkwreg"` model and, by default, fits the new model.

## Usage

``` r
# S3 method for class 'gkwreg'
update(object, formula., ..., data. = NULL, evaluate = TRUE)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- formula.:

  Changes to the formula, with `.` standing for the corresponding part
  of the current formula. Parts are separated by `|`, as in
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md);
  parts omitted at the end are kept.

- ...:

  Arguments of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  to add or to change, such as `family` or `link`.

- data.:

  Optional data frame that replaces the data of the fit.

- evaluate:

  Logical. If `TRUE` (default), the new model is fitted; if `FALSE`, the
  new call is returned.

## Value

A fitted object of class `"gkwreg"`, or the call if `evaluate = FALSE`.

## Details

Each formula part is updated on its own, as by
[`update.formula`](https://rdrr.io/r/stats/update.formula.html):
`. ~ . + x` adds `x` to the first part, `. ~ . | . + x` to the second,
and `. ~ . - x | .` removes `x` from the first. The formula parts belong
to the modeled parameters of the family in their order, so a change of
`family` can change the parameter a part refers to.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`update`](https://rdrr.io/r/stats/update.html)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")

# Add a term to the first part (alpha) and to the second part (beta)
fit2 <- update(fit, . ~ . + batch)
fit3 <- update(fit2, . ~ . | . + temp)
formula(fit3)
#> yield ~ temp + batch | temp
#> <environment: 0x560f94657a68>

# Another family, and the call without fitting
update(fit2, family = "ekw", evaluate = FALSE)
#> gkwreg(formula = yield ~ temp + batch, data = GasolineYield, 
#>     family = "ekw")
```
