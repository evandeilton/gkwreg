# Predictions from a generalized Kumaraswamy regression model

Computes means, variances, distribution parameters, linear predictors,
densities, probabilities and quantiles of the response from a fitted
`"gkwreg"` model, for the data of the fit or for new data.

## Usage

``` r
# S3 method for class 'gkwreg'
predict(
  object,
  newdata = NULL,
  type = c("response", "link", "parameter", "alpha", "beta", "gamma", "delta", "lambda",
    "variance", "density", "pdf", "probability", "cdf", "quantile"),
  na.action = stats::na.pass,
  at = 0.5,
  elementwise = NULL,
  ...
)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- newdata:

  Optional data frame with the variables of the model formula. If
  omitted, predictions are made for the data of the fit; `type = "link"`
  then requires a model fitted with `model = TRUE` (the default) or
  `x = TRUE`.

- type:

  Character string, the quantity to predict:

  `"response"`

  :   Mean of the response (default).

  `"variance"`

  :   Variance of the response.

  `"link"`

  :   Linear predictors of the modeled parameters.

  `"parameter"`

  :   The five distribution parameters.

  `"alpha"`, `"beta"`, `"gamma"`, `"delta"`, `"lambda"`

  :   One distribution parameter.

  `"density"` or `"pdf"`

  :   Density at `at`.

  `"probability"` or `"cdf"`

  :   Distribution function at `at`.

  `"quantile"`

  :   Quantiles for the probabilities in `at`.

- na.action:

  Function that handles missing values in `newdata`. With
  [`na.pass`](https://rdrr.io/r/stats/na.fail.html) (default) rows with
  missing values give `NA`; with
  [`na.omit`](https://rdrr.io/r/stats/na.fail.html) they are dropped;
  with [`na.exclude`](https://rdrr.io/r/stats/na.fail.html) they are
  dropped for the computation and returned as `NA`.

- at:

  Numeric vector of evaluation points for `type = "density"` and
  `"probability"`, or of probabilities for `type = "quantile"`. Default
  `0.5`.

- elementwise:

  Logical. If `TRUE`, `at` must have one value per row and value `i` is
  used for row `i`. If `FALSE`, every value of `at` is used for every
  row. The default `NULL` means `TRUE` when `length(at)` equals the
  number of rows and `FALSE` otherwise. Rows are counted in `newdata` as
  supplied; a value of `at` is dropped with its row when `na.action`
  removes the row.

- ...:

  Not used; any argument passed here is an error.

## Value

- `"response"`, `"variance"` and the single-parameter types: a numeric
  vector with one value per row.

- `"parameter"`: a data frame with columns `alpha`, `beta`, `gamma`,
  `delta` and `lambda`.

- `"link"`: a data frame with one column per modeled parameter.

- `"density"`, `"probability"` and `"quantile"`: a numeric vector if
  `elementwise` is `TRUE`, otherwise a matrix with one row per
  observation and one column per value of `at`.

## Details

Each modeled parameter is the inverse link of its linear predictor,
\\\theta\_{ij} = g_j^{-1}(x\_{ij}^\top b_j)\\; parameters not modeled by
the family are fixed (\\\gamma = 1\\, \\\delta = 0\\, \\\lambda = 1\\
for `"kw"`, for example). New data are processed with the terms, factor
levels and contrasts of the fit, so that terms such as
[`poly()`](https://rdrr.io/r/stats/poly.html) use the basis of the fit.
A factor level absent from the fit is an error. A row whose parameters
are outside the parameter space (a value that is not finite or not
positive, as after overflow of an inverse link) gives `NA` with a
warning for every type that depends on the distribution.

The mean and the variance have closed forms for three families: \\E(Y^r)
= \beta B(1 + r/\alpha, \beta)\\ for `"kw"`, \\E(Y^r) = B(\gamma +
r/\lambda, \delta + 1) / B(\gamma, \delta + 1)\\ for `"mc"`, and the
moments of the Beta(\\\gamma\\, \\\delta + 1\\) distribution for
`"beta"`. For the other families they are integrals over \\W \sim
Beta(\gamma, \delta + 1)\\, \$\$E(Y^r) = E\left\[\left\\1 - (1 -
W^{1/\lambda})^{1/\beta} \right\\^{r/\alpha}\right\],\$\$ computed on
the logit of \\W\\ by the trapezoidal rule or, where it does not
converge, by adaptive Gauss-Kronrod quadrature. The same integrals give
the variance for `"kw"` and `"mc"` when it is at most \\10^{-3}\\ times
the squared mean, where the difference \\E(Y^2) - E(Y)^2\\ loses digits.
An integral whose estimated relative error is above \\10^{-8}\\ gives
`NA` with a warning.

Densities, probabilities and quantiles are those of
[`dgkw`](https://evandeilton.github.io/gkwdist/reference/dgkw.html),
[`pgkw`](https://evandeilton.github.io/gkwdist/reference/pgkw.html) and
[`qgkw`](https://evandeilton.github.io/gkwdist/reference/qgkw.html) at
the predicted parameters.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`fitted.gkwreg`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md),
[`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md)

## Examples

``` r
data(FoodExpenditure)
fit <- gkwreg(I(food / income) ~ income + persons | persons,
  data = FoodExpenditure, family = "kw"
)

# Means and variances for the data of the fit
head(predict(fit))
#> [1] 0.2339555 0.2781549 0.2335333 0.2956992 0.3091532 0.2999577
head(predict(fit, type = "variance"))
#> [1] 0.001837984 0.006774688 0.003042663 0.003505447 0.007123870 0.003528294

# New data: parameters, mean, quartiles and P(Y <= 0.3)
new <- data.frame(income = c(40, 70), persons = c(2, 5))
predict(fit, new, type = "parameter")
#>      alpha      beta gamma delta lambda
#> 1 6.416238 2215.0392     1     0      1
#> 2 3.990312   82.0122     1     0      1
predict(fit, new)
#> [1] 0.2802846 0.2997800
predict(fit, new, type = "quantile", at = c(0.25, 0.5, 0.75))
#>           0.25       0.5     0.75
#> [1,] 0.2478973 0.2843075 0.316734
#> [2,] 0.2424251 0.3020083 0.358922
predict(fit, new, type = "probability", at = 0.3)
#>            0.3
#> [1,] 0.6241271
#> [2,] 0.4907733
```
