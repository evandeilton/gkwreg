# Residuals of a generalized Kumaraswamy regression model

Computes response, quantile, Cox-Snell or Pearson residuals of a fitted
`"gkwreg"` model.

## Usage

``` r
# S3 method for class 'gkwreg'
residuals(
  object,
  type = c("response", "quantile", "cox-snell", "pearson"),
  ...
)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
  fitted with `y = TRUE` or `model = TRUE` (the defaults).

- type:

  Character string, the type of residual: `"response"` (default),
  `"quantile"`, `"cox-snell"` or `"pearson"`.

- ...:

  Not used; any argument passed here is an error.

## Value

A numeric vector with one residual per observation of the fit; `NA`,
with a warning, where the residual cannot be computed.

## Details

With \\y_i\\ the response, \\F_i\\ the fitted distribution function of
observation \\i\\, and \\\mu_i\\ and \\v_i\\ its mean and variance (see
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)),
the residuals are

- `"response"`:

  \\y_i - \mu_i\\.

- `"quantile"`:

  \\\Phi^{-1}\\F_i(y_i)\\\\ (Dunn and Smyth, 1996), standard normal
  under the model. Both tails are evaluated on the log scale, so that
  responses close to 0 or 1 give finite, distinct values.

- `"cox-snell"`:

  \\-\log\\1 - F_i(y_i)\\\\ (Cox and Snell, 1968), standard exponential
  under the model.

- `"pearson"`:

  \\(y_i - \mu_i) / \sqrt{v_i}\\.

Residuals are not multiplied by the case weights of the fit, so quantile
residuals stay standard normal; observations with zero weight get
out-of-sample residuals.

## References

Cox, D. R., & Snell, E. J. (1968). A General Definition of Residuals.
*Journal of the Royal Statistical Society, Series B (Methodological)*,
**30**(2), 248-275.

Dunn, P. K., & Smyth, G. K. (1996). Randomized Quantile Residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236-244.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`fitted.gkwreg`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md),
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md),
[`plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)

## Examples

``` r
data(FoodExpenditure)
fit <- gkwreg(I(food / income) ~ income + persons | persons,
  data = FoodExpenditure, family = "kw"
)

head(residuals(fit))
#> [1]  0.02211086 -0.07583180  0.05759268 -0.10589564 -0.14721941  0.06833457
r <- residuals(fit, type = "quantile")
qqnorm(r)
qqline(r)

```
