# Extract Model Matrix from GKw Regression Model

Extracts the design matrix of one modeled parameter from a fitted
Generalized Kumaraswamy regression model object.

## Usage

``` r
# S3 method for class 'gkwreg'
model.matrix(object, part = 1L, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`.

- part:

  The modeled parameter whose design matrix is returned: a name (e.g.
  `"beta"`) or an index into `object$param_names`. Default is the first
  modeled parameter of the family.

- ...:

  Currently not used.

## Value

The design matrix of the chosen parameter, with one row per observation
used in the fit.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`model.frame.gkwreg`](https://evandeilton.github.io/gkwreg/reference/model.frame.gkwreg.md)

## Author

Lopes, J. E.

## Examples

``` r
# \donttest{
data(GasolineYield)
fit <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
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
# }
```
