# Probability judgments in a car dealership task

Judged probabilities of 155 participants for one of two questions about
a car dealership, with a need-for-closure score.

## Usage

``` r
CarTask
```

## Format

A data frame with 155 observations on 3 variables:

- task:

  factor with levels `Car` and `Salesperson`. The question asked.

- probability:

  numeric. Judged probability, from 0.1 to 0.999.

- NFCCscale:

  numeric. Combined score of the Need for Closure and Need for Certainty
  scales, from 1.75 to 4.57.

## Source

Smithson et al. (2011), supplementary material. The data frame is a copy
of `CarTask` in package betareg (Cribari-Neto and Zeileis, 2010), which
is distributed under GPL-2 \| GPL-3.

## Details

The participants were undergraduates at The Australian National
University. The `Car` question asked for the probability that a customer
trades in a coupe; the `Salesperson` question for the probability that a
customer buys a car from one named salesperson out of four.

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
data(CarTask)

# Task and need for closure in alpha; task in beta
fit <- gkwreg(probability ~ task + NFCCscale | task,
  data = CarTask, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = probability ~ task + NFCCscale | task, data = CarTask, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3363 -0.1612 -0.0147 -0.0181  0.0862  0.5880 
#> 
#> Coefficients:
#>                       Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)      0.31229    0.33769   0.925  0.35508    
#> alpha:taskSalesperson -0.41400    0.15614  -2.651  0.00801 ** 
#> alpha:NFCCscale        0.13582    0.09867   1.377  0.16866    
#> beta:(Intercept)       1.46440    0.18696   7.833 4.77e-15 ***
#> beta:taskSalesperson  -0.60369    0.25034  -2.411  0.01589 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                         2.5 %  97.5 %
#> alpha:(Intercept)     -0.3496  0.9742
#> alpha:taskSalesperson -0.7200 -0.1080
#> alpha:NFCCscale       -0.0576  0.3292
#> beta:(Intercept)       1.0980  1.8308
#> beta:taskSalesperson  -1.0944 -0.1130
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.805
#> beta: 3.351
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 155 
#> Number of parameters: 5 
#> Residual degrees of freedom: 150 
#> Log-likelihood: 38.24 
#> AIC: -66.48 
#> BIC: -51.27 
#> RMSE: 0.1799 
#> Efron's R2: 0.01225 
#> Mean Absolute Error: 0.149 
#> 
#> Convergence status: Successful 
#> Iterations: 19 
#> 
```
