# Probability judgments in a weather task with priming

Judged probability that Sunday is the hottest day of the coming week,
for 345 participants under two priming and two elicitation conditions.

## Usage

``` r
WeatherTask
```

## Format

A data frame with 345 observations on 3 variables:

- priming:

  factor with levels `two-fold` and `seven-fold`. Partition suggested by
  the wording of the question.

- eliciting:

  factor with levels `precise` (one probability) and `imprecise` (a
  lower and an upper probability).

- agreement:

  numeric. Judged probability, or the average of the lower and the upper
  probability, from 0.011 to 0.949.

## Source

Smithson et al. (2011), supplementary material. The data frame is a copy
of `WeatherTask` in package betareg (Cribari-Neto and Zeileis, 2010),
which is distributed under GPL-2 \| GPL-3.

## Details

The participants were first- or second-year psychology undergraduates.
The `two-fold` question asked for the probability that the temperature
at Canberra airport on Sunday is higher than on every other day of the
next week; the `seven-fold` question asked for the probability that the
highest temperature of the week occurs on Sunday.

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
data(WeatherTask)

# Priming and elicitation effects in both parameters
fit <- gkwreg(agreement ~ priming + eliciting | priming + eliciting,
  data = WeatherTask, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = agreement ~ priming + eliciting | priming + 
#>     eliciting, data = WeatherTask, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3000 -0.1120 -0.0363 -0.0051  0.0840  0.6960 
#> 
#> Coefficients:
#>                          Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)         0.23010    0.08295   2.774  0.00554 ** 
#> alpha:primingseven-fold   0.14773    0.09472   1.560  0.11886    
#> alpha:elicitingimprecise  0.27299    0.09112   2.996  0.00274 ** 
#> beta:(Intercept)          1.44653    0.15577   9.286  < 2e-16 ***
#> beta:primingseven-fold    0.85168    0.20312   4.193 2.75e-05 ***
#> beta:elicitingimprecise   0.11765    0.19692   0.597  0.55019    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                            2.5 % 97.5 %
#> alpha:(Intercept)         0.0675 0.3927
#> alpha:primingseven-fold  -0.0379 0.3334
#> alpha:elicitingimprecise  0.0944 0.4516
#> beta:(Intercept)          1.1412 1.7518
#> beta:primingseven-fold    0.4536 1.2498
#> beta:elicitingimprecise  -0.2683 0.5036
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.566
#> beta: 7.427
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 345 
#> Number of parameters: 6 
#> Residual degrees of freedom: 339 
#> Log-likelihood: 210.6 
#> AIC: -409.2 
#> BIC: -386.1 
#> RMSE: 0.1538 
#> Efron's R2: 0.09115 
#> Mean Absolute Error: 0.124 
#> 
#> Convergence status: Successful 
#> Iterations: 26 
#> 
```
