# Tidy data frames of a fitted model

Methods for the generics
[`tidy`](https://generics.r-lib.org/reference/tidy.html),
[`glance`](https://generics.r-lib.org/reference/glance.html) and
[`augment`](https://generics.r-lib.org/reference/augment.html), which
package broom also exports. `tidy()` gives one row per coefficient,
`glance()` one row per model and `augment()` one row per observation.
Packages such as modelsummary and gtsummary use them to build tables.

## Usage

``` r
# S3 method for class 'gkwreg'
tidy(x, conf.int = FALSE, conf.level = 0.95, vcov = NULL, ...)

# S3 method for class 'gkwreg'
glance(x, ...)

# S3 method for class 'gkwreg'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("response", "variance", "alpha", "beta", "gamma", "delta", "lambda"),
  type.residuals = c("response", "quantile", "cox-snell", "pearson"),
  ...
)
```

## Arguments

- x:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- conf.int:

  Logical; add confidence intervals? Default `FALSE`.

- conf.level:

  Confidence level, between 0 and 1.

- vcov:

  Covariance matrix of the coefficients, or a function that computes it
  from `x`, such as
  [`sandwich::sandwich`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html).
  The default, `NULL`, is `vcov(x)`.

- ...:

  For `tidy()` and `glance()`, ignored, except that
  `exponentiate = TRUE` is an error. For `augment()`, any further
  argument is an error.

- data:

  Data frame with the variables of the model, the response included, to
  which the columns are added. The default is the model frame of the
  fit.

- newdata:

  Data frame with new covariate values. Its fitted values are added,
  without residuals.

- type.predict:

  Type of the fitted values, as in
  [`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md):
  `"response"` (the mean), `"variance"` or the name of a parameter.

- type.residuals:

  Type of the residuals, as in
  [`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md).

## Value

A data frame with the class of a tibble.

- `tidy`:

  Columns `component` (the parameter), `term`, `estimate`, `std.error`,
  `statistic` and `p.value`, and with `conf.int = TRUE` also `conf.low`
  and `conf.high`. All but the first three are `NA` when the fit has no
  covariance matrix.

- `glance`:

  Columns `logLik`, `AIC`, `BIC`, `df.residual`, `nobs` (observations
  with positive weight) and `converged`.

- `augment`:

  The data with the columns `.fitted` and, without `newdata`, `.resid`.
  The names of the rows, if any, are in the column `.rownames`.

## Details

`tidy()` keeps the full names of the coefficients, such as
`"alpha:temp"`, because the same covariate can be in the linear
predictor of several parameters. The tests and intervals are the Wald
ones of
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md)
and
[`confint.gkwreg`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md).

`augment()` computes the fitted values and residuals of `data` from its
own rows, so they are right in any row order and for rows that the fit
left out, by `subset` for example. The results are missing in a row with
a missing covariate, and the residual also when the response is missing.

modelsummary shows the colon of a name as a multiplication sign, as in
an interaction, unless `coef_rename` or `coef_map` is given.

`tbl_regression()` of gtsummary groups the coefficients by parameter; an
argument `vcov` is passed to `tidy()`. It needs the model frame of the
fit. Do not combine these tables with `tbl_merge()`, which mixes the
rows of the parameters that share a covariate. Other functions of
broom.helpers do not recognize the full names of the coefficients.

## See also

[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md),
[`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md),
[`estfun.gkwreg`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md)
for robust covariance matrices.

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")

generics::tidy(fit, conf.int = TRUE)
#> # A tibble: 4 × 8
#>   component term         estimate std.error statistic p.value conf.low conf.high
#>   <chr>     <chr>           <dbl>     <dbl>     <dbl>   <dbl>    <dbl>     <dbl>
#> 1 alpha     alpha:(Inte…  0.185     0.682       0.271  0.786  -1.15      1.52   
#> 2 alpha     alpha:temp    0.00255   0.00201     1.27   0.204  -0.00138   0.00649
#> 3 beta      beta:(Inter…  6.29      3.13        2.01   0.0449  0.143    12.4    
#> 4 beta      beta:temp    -0.00585   0.00895    -0.654  0.513  -0.0234    0.0117 
generics::glance(fit)
#> # A tibble: 1 × 6
#>   logLik   AIC   BIC df.residual  nobs converged
#>    <dbl> <dbl> <dbl>       <int> <int> <lgl>    
#> 1   40.7 -73.3 -67.5          28    32 TRUE     
head(generics::augment(fit, data = GasolineYield))
#> # A tibble: 6 × 9
#>   .rownames yield gravity pressure temp10  temp batch .fitted   .resid
#>   <chr>     <dbl>   <dbl>    <dbl>  <dbl> <dbl> <fct>   <dbl>    <dbl>
#> 1 1         0.122    50.8      8.6    190   205 1      0.0722  0.0498 
#> 2 2         0.223    50.8      8.6    190   275 1      0.129   0.0941 
#> 3 3         0.347    50.8      8.6    190   345 1      0.204   0.143  
#> 4 4         0.457    50.8      8.6    190   407 1      0.284   0.173  
#> 5 5         0.08     40.8      3.5    210   218 2      0.0813 -0.00126
#> 6 6         0.131    40.8      3.5    210   273 2      0.127   0.00402

# Clustered standard errors
if (requireNamespace("sandwich", quietly = TRUE)) {
  by_batch <- sandwich::vcovCL(fit, cluster = GasolineYield$batch)
  generics::tidy(fit, vcov = by_batch)
}
#> # A tibble: 4 × 6
#>   component term              estimate std.error statistic p.value
#>   <chr>     <chr>                <dbl>     <dbl>     <dbl>   <dbl>
#> 1 alpha     alpha:(Intercept)  0.185     0.678       0.273  0.785 
#> 2 alpha     alpha:temp         0.00255   0.00203     1.26   0.208 
#> 3 beta      beta:(Intercept)   6.29      2.67        2.36   0.0185
#> 4 beta      beta:temp         -0.00585   0.00767    -0.763  0.446 
```
