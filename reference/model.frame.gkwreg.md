# Model frame of a generalized Kumaraswamy regression model

Returns the model frame of a fitted `"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
model.frame(formula, ...)
```

## Arguments

- formula:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

A data frame with the response and the variables of all formula parts,
for the observations used in the fit. An error if the model was fitted
with `model = FALSE`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`model.matrix.gkwreg`](https://evandeilton.github.io/gkwreg/reference/model.matrix.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
head(model.frame(fit))
#>   yield batch temp
#> 1 0.122     1  205
#> 2 0.223     1  275
#> 3 0.347     1  345
#> 4 0.457     1  407
#> 5 0.080     2  218
#> 6 0.131     2  273
```
