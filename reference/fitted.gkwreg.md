# Fitted means of a generalized Kumaraswamy regression model

Returns the fitted means \\E(Y_i)\\ of the response for the observations
used in the fit.

## Usage

``` r
# S3 method for class 'gkwreg'
fitted(object, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used; any argument passed here is an error.

## Value

A numeric vector with one value in (0, 1) per observation of the fit;
`NA` where the mean cannot be computed.

## Details

The values are the means of the fitted distributions, computed at the
estimated coefficients when the model is fitted and stored in
`object$fitted.values`. They equal `predict(object, type = "response")`;
see
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)
for the definition of the mean.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md),
[`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md)

## Examples

``` r
data(FoodExpenditure)
fit <- gkwreg(I(food / income) ~ income + persons | persons,
  data = FoodExpenditure, family = "kw"
)
head(fitted(fit))
#> [1] 0.2339555 0.2781549 0.2335333 0.2956992 0.3091532 0.2999577
```
