# Design matrix of a generalized Kumaraswamy regression model

Returns the design matrix of one modeled parameter of a fitted
`"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
model.matrix(object, part = 1L, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
  fitted with `model = TRUE` (the default) or `x = TRUE`.

- part:

  The modeled parameter: a name (e.g. `"beta"`) or an index into
  `object$param_names`. Default `1`, the first modeled parameter of the
  family.

- ...:

  Not used.

## Value

The design matrix of the parameter, with one row per observation used in
the fit.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`model.frame.gkwreg`](https://evandeilton.github.io/gkwreg/reference/model.frame.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
head(model.matrix(fit))
#>   (Intercept) batch1 batch2 batch3 batch4 batch5 batch6 batch7 batch8 batch9
#> 1           1      1      0      0      0      0      0      0      0      0
#> 2           1      1      0      0      0      0      0      0      0      0
#> 3           1      1      0      0      0      0      0      0      0      0
#> 4           1      1      0      0      0      0      0      0      0      0
#> 5           1      0      1      0      0      0      0      0      0      0
#> 6           1      0      1      0      0      0      0      0      0      0
head(model.matrix(fit, part = "beta"))
#>   (Intercept) temp
#> 1           1  205
#> 2           1  275
#> 3           1  345
#> 4           1  407
#> 5           1  218
#> 6           1  273
```
