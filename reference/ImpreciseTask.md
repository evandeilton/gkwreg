# Imprecise probability judgments for two tasks

Lower and upper probability judgments of 242 participants for one of two
events, summarized by their location and their difference.

## Usage

``` r
ImpreciseTask
```

## Format

A data frame with 242 observations on 3 variables:

- task:

  factor with levels `Boeing stock` and `Sunday weather`. The task of
  the participant.

- location:

  numeric. Average of the lower estimate for the event not to occur and
  the upper estimate for the event to occur, from 0.02 to 0.93.

- difference:

  numeric. Difference between the lower and the upper estimate for the
  event to occur, from 0 to 1; 13 values are 0 or 1.

## Source

Smithson et al. (2011), supplementary material. The data frame is a copy
of `ImpreciseTask` in package betareg (Cribari-Neto and Zeileis, 2010),
which is distributed under GPL-2 \| GPL-3.

## Details

The participants were first- or second-year psychology undergraduates.
They gave lower and upper probabilities for an event to occur and not to
occur: that Sunday is the hottest day of the coming week (see
[`WeatherTask`](https://evandeilton.github.io/gkwreg/reference/WeatherTask.md))
or that the Boeing stock rises more than those of a list of 30
companies. Only `location` lies in the open interval (0, 1) for all
observations.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Smithson, M., Merkle, E.C., and Verkuilen, J. (2011). Beta Regression
Finite Mixture Models of Polarization and Priming. *Journal of
Educational and Behavioral Statistics*, **36**(6), 804–831.
[doi:10.3102/1076998610396893](https://doi.org/10.3102/1076998610396893)

Smithson, M., and Segale, C. (2009). Partition Priming in Judgments of
Imprecise Probabilities. *Journal of Statistical Theory and Practice*,
**3**(1), 169–181.

## Examples

``` r
data(ImpreciseTask)

# Location of the judgment by task and imprecision
fit <- gkwreg(location ~ task * difference | task,
  data = ImpreciseTask, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = location ~ task * difference | task, data = ImpreciseTask, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3559 -0.0784  0.0287  0.0014  0.0943  0.3525 
#> 
#> Coefficients:
#>                                     Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)                     1.5894     0.1287  12.345  < 2e-16 ***
#> alpha:taskSunday weather             -0.5160     0.1481  -3.484 0.000494 ***
#> alpha:difference                      0.2338     0.1609   1.453 0.146089    
#> alpha:taskSunday weather:difference   0.4843     0.2214   2.188 0.028682 *  
#> beta:(Intercept)                      3.8586     0.3852  10.018  < 2e-16 ***
#> beta:taskSunday weather              -1.3655     0.4221  -3.235 0.001215 ** 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                       2.5 %  97.5 %
#> alpha:(Intercept)                    1.3370  1.8417
#> alpha:taskSunday weather            -0.8063 -0.2257
#> alpha:difference                    -0.0815  0.5491
#> alpha:taskSunday weather:difference  0.0504  0.9183
#> beta:(Intercept)                     3.1037  4.6135
#> beta:taskSunday weather             -2.1928 -0.5383
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 4.023
#> beta: 22.46
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 242 
#> Number of parameters: 6 
#> Residual degrees of freedom: 236 
#> Log-likelihood: 167.7 
#> AIC: -323.4 
#> BIC: -302.5 
#> RMSE: 0.1198 
#> Efron's R2: 0.101 
#> Mean Absolute Error: 0.09773 
#> 
#> Convergence status: Successful 
#> Iterations: 26 
#> 
```
