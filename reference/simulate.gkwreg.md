# Simulate responses from a generalized Kumaraswamy regression model

Draws new responses from the fitted distribution of each observation.

## Usage

``` r
# S3 method for class 'gkwreg'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- nsim:

  Number of response vectors to simulate, a positive integer.

- seed:

  `NULL` (default), to continue the random number stream of the session,
  or an integer for [`set.seed`](https://rdrr.io/r/base/Random.html).
  With an integer, the state of the random number generator is put back
  afterwards.

- ...:

  Not used; any further argument is an error.

## Value

A data frame with one row per observation of the fit and the columns
`sim_1`, `sim_2`, ..., one per simulation. The row names are those of
the data, if the fit stores the response, the model frame or the design
matrices, and the row numbers otherwise. As in
[`simulate`](https://rdrr.io/r/stats/simulate.html), the attribute
`"seed"` holds the `seed` and the kind of generator or, if `seed` is
`NULL`, the state of the generator before the draws.

## Details

Each value is the quantile of the fitted distribution of its observation
at a uniform random number. The same seed gives the same uniform numbers
for every family.

There is one value per observation of the fit. Observations with zero
weight are included, and weights do not change the draws. Rows removed
by `subset` or `na.action` are not included. The estimates are taken as
the true parameters: their uncertainty is not part of the draws.

When the fitted distribution puts mass closer to 0 or 1 than double
precision can represent, some values are exactly 0 or 1. They are
returned with a warning;
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
does not accept them as a response.

To simulate at new covariate values, use
`predict(object, newdata, type = "quantile", at = runif(m), elementwise = TRUE)`,
with `m` the number of rows of `newdata`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`predict.gkwreg`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md),
[`update.gkwreg`](https://evandeilton.github.io/gkwreg/reference/update.gkwreg.md),
[`plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)
for a half-normal plot with a simulated envelope.

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
sims <- simulate(fit, nsim = 100, seed = 1)
sims[1:3, 1:4]
#>       sim_1     sim_2     sim_3     sim_4
#> 1 0.1049606 0.1113755 0.1150812 0.1104331
#> 2 0.2152150 0.2063138 0.2103134 0.2166226
#> 3 0.3535556 0.3628595 0.3501872 0.3621664

# Is the smallest observed yield compatible with the model?
mean(sapply(sims, min) <= min(GasolineYield$yield))
#> [1] 0.27

# One replicate of a parametric bootstrap
boot_data <- transform(GasolineYield, yield = sims$sim_1)
coef(update(fit, data = boot_data))
#> alpha:(Intercept)      alpha:batch1      alpha:batch2      alpha:batch3 
#>       0.945371248       0.854619918       0.627812143       0.714182405 
#>      alpha:batch4      alpha:batch5      alpha:batch6      alpha:batch7 
#>       0.459902884       0.538928604       0.495548862       0.243710239 
#>      alpha:batch8      alpha:batch9        alpha:temp  beta:(Intercept) 
#>       0.174446930       0.165308440       0.005281831      38.554768665 
```
