# Weather Task with Priming and Precise and Imprecise Probabilities

Data from a cognitive psychology experiment in which participants judged
how likely Sunday is to be the hottest day of the week, under different
priming and elicitation conditions.

## Usage

``` r
WeatherTask
```

## Format

A data frame with 345 observations on 3 variables:

- priming:

  factor with levels `two-fold` (case prime) and `seven-fold` (class
  prime). Indicates the partition priming condition.

- eliciting:

  factor with levels `precise` and `imprecise` (lower and upper limit).
  Indicates whether participants gave point estimates or interval
  estimates.

- agreement:

  numeric. Probability indicated by participants, or the average between
  minimum and maximum estimates in the imprecise condition (response
  variable), from 0.011 to 0.949.

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
original source is the supplements of Smithson et al. (2011).

## Details

All participants in the study were either first- or second-year
undergraduate students in psychology, none of whom had a strong
background in probability or were familiar with imprecise probability
theories.

**Priming:** the question was either "What is the probability that the
temperature at Canberra airport on Sunday will be higher than every
other day next week?" (two-fold) or "What is the probability that the
highest temperature of the week at Canberra airport will occur on
Sunday?" (seven-fold).

**Eliciting:** participants assigned either a single probability
estimate (precise) or a lower and an upper probability estimate
(imprecise).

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
# \donttest{
require(gkwreg)
require(gkwdist)

data(WeatherTask)

# Example 1: Main effects model
# Probability judgments affected by priming and elicitation format
fit_kw <- gkwreg(
  agreement ~ priming + eliciting,
  data = WeatherTask,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = agreement ~ priming + eliciting, data = WeatherTask, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2939 -0.1052 -0.0493 -0.0061  0.0901  0.7055 
#> 
#> Coefficients:
#>                          Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)         0.39534    0.06067   6.516 7.24e-11 ***
#> alpha:primingseven-fold  -0.18903    0.05241  -3.606  0.00031 ***
#> alpha:elicitingimprecise  0.21471    0.05233   4.103 4.07e-05 ***
#> beta:(Intercept)          1.81969    0.09799  18.571  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                            2.5 %  97.5 %
#> alpha:(Intercept)         0.2764  0.5143
#> alpha:primingseven-fold  -0.2918 -0.0863
#> alpha:elicitingimprecise  0.1122  0.3173
#> beta:(Intercept)          1.6276  2.0117
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.524
#> beta: 6.17
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 345 
#> Number of parameters: 4 
#> Residual degrees of freedom: 341 
#> Log-likelihood: 201.6 
#> AIC: -395.2 
#> BIC: -379.9 
#> RMSE: 0.1541 
#> Efron's R2: 0.08759 
#> Mean Absolute Error: 0.1253 
#> 
#> Convergence status: Successful 
#> Iterations: 23 
#> 

# Interpretation:
# - Alpha: Seven-fold priming may shift probability estimates
#   Imprecise elicitation may produce different mean estimates

# Example 2: Interaction model with heteroscedasticity
# Priming effects may differ by elicitation format
# Variability may also depend on conditions
fit_kw_interact <- gkwreg(
  agreement ~ priming * eliciting |
    priming + eliciting,
  data = WeatherTask,
  family = "kw"
)
summary(fit_kw_interact)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = agreement ~ priming * eliciting | priming + 
#>     eliciting, data = WeatherTask, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2928 -0.1159 -0.0320 -0.0051  0.0912  0.6891 
#> 
#> Coefficients:
#>                                            Estimate Std. Error z value Pr(>|z|)
#> alpha:(Intercept)                           0.26198    0.08991   2.914  0.00357
#> alpha:primingseven-fold                     0.10564    0.10814   0.977  0.32862
#> alpha:elicitingimprecise                    0.21201    0.11980   1.770  0.07677
#> alpha:primingseven-fold:elicitingimprecise  0.08180    0.10438   0.784  0.43321
#> beta:(Intercept)                            1.46020    0.15558   9.385  < 2e-16
#> beta:primingseven-fold                      0.85225    0.20297   4.199 2.68e-05
#> beta:elicitingimprecise                     0.09179    0.19953   0.460  0.64550
#>                                               
#> alpha:(Intercept)                          ** 
#> alpha:primingseven-fold                       
#> alpha:elicitingimprecise                   .  
#> alpha:primingseven-fold:elicitingimprecise    
#> beta:(Intercept)                           ***
#> beta:primingseven-fold                     ***
#> beta:elicitingimprecise                       
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                              2.5 % 97.5 %
#> alpha:(Intercept)                           0.0858 0.4382
#> alpha:primingseven-fold                    -0.1063 0.3176
#> alpha:elicitingimprecise                   -0.0228 0.4468
#> alpha:primingseven-fold:elicitingimprecise -0.1228 0.2864
#> beta:(Intercept)                            1.1553 1.7651
#> beta:primingseven-fold                      0.4544 1.2501
#> beta:elicitingimprecise                    -0.2993 0.4829
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.566
#> beta: 7.431
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 345 
#> Number of parameters: 7 
#> Residual degrees of freedom: 338 
#> Log-likelihood: 210.9 
#> AIC: -407.8 
#> BIC: -380.9 
#> RMSE: 0.1537 
#> Efron's R2: 0.09165 
#> Mean Absolute Error: 0.124 
#> 
#> Convergence status: Successful 
#> Iterations: 32 
#> 

# Interpretation:
# - Alpha: Interaction tests if partition priming works differently
#   for precise vs. imprecise probability judgments
# - Beta: Precision varies by experimental condition

# Test interaction
anova(fit_kw, fit_kw_interact)
#> Analysis of Deviance Table
#> 
#> Model 1: agreement ~ priming + eliciting
#> Model 2: agreement ~ priming * eliciting | priming + eliciting
#> 
#>                 Resid. Df Resid. Dev Df Deviance   Pr(>Chi)    
#> fit_kw          341.00000 -403.23406                           
#> fit_kw_interact 338.00000 -421.81480  3 18.58074 0.00033376 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 3: McDonald distribution for polarized responses
# Probability judgments often show polarization (clustering at extremes)
# particularly under certain priming conditions
fit_mc <- gkwreg(
  agreement ~ priming * eliciting | # gamma
    priming * eliciting | # delta
    priming, # lambda: priming affects polarization
  data = WeatherTask,
  family = "mc",
  control = gkw_control(method = "BFGS", maxit = 1500)
)
#> Warning: Weakly identified parameters (gamma, lambda): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.
summary(fit_mc)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: mc 
#> 
#> Call:
#> gkwreg(formula = agreement ~ priming * eliciting | priming * 
#>     eliciting | priming, data = WeatherTask, family = "mc", control = gkw_control(method = "BFGS", 
#>     maxit = 1500))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2898 -0.1133 -0.0293 -0.0026  0.0942  0.6917 
#> 
#> Coefficients:
#>                                             Estimate Std. Error z value
#> gamma:(Intercept)                            6.09747   62.02666   0.098
#> gamma:primingseven-fold                      0.75569  115.98720   0.007
#> gamma:elicitingimprecise                     0.16951    0.21851   0.776
#> gamma:primingseven-fold:elicitingimprecise   0.03921    0.32130   0.122
#> delta:(Intercept)                            1.07055    0.19225   5.568
#> delta:primingseven-fold                      0.82319    0.25917   3.176
#> delta:elicitingimprecise                     0.01112    0.27231   0.041
#> delta:primingseven-fold:elicitingimprecise  -0.06492    0.36836  -0.176
#> lambda:(Intercept)                          -5.21948   61.82479  -0.084
#> lambda:primingseven-fold                    -0.29245  115.59116  -0.003
#>                                            Pr(>|z|)    
#> gamma:(Intercept)                           0.92169    
#> gamma:primingseven-fold                     0.99480    
#> gamma:elicitingimprecise                    0.43788    
#> gamma:primingseven-fold:elicitingimprecise  0.90288    
#> delta:(Intercept)                          2.57e-08 ***
#> delta:primingseven-fold                     0.00149 ** 
#> delta:elicitingimprecise                    0.96743    
#> delta:primingseven-fold:elicitingimprecise  0.86009    
#> lambda:(Intercept)                          0.93272    
#> lambda:primingseven-fold                    0.99798    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                                2.5 %   97.5 %
#> gamma:(Intercept)                          -115.4725 127.6675
#> gamma:primingseven-fold                    -226.5751 228.0864
#> gamma:elicitingimprecise                     -0.2588   0.5978
#> gamma:primingseven-fold:elicitingimprecise   -0.5905   0.6689
#> delta:(Intercept)                             0.6937   1.4474
#> delta:primingseven-fold                       0.3152   1.3311
#> delta:elicitingimprecise                     -0.5226   0.5448
#> delta:primingseven-fold:elicitingimprecise   -0.7869   0.6570
#> lambda:(Intercept)                         -126.3938 115.9549
#> lambda:primingseven-fold                   -226.8470 226.2621
#> 
#> Link functions:
#> gamma: log
#> delta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 759.8
#> delta: 4.636
#> lambda: 0.00475
#> 
#> Model fit statistics:
#> Number of observations: 345 
#> Number of parameters: 10 
#> Residual degrees of freedom: 335 
#> Log-likelihood: 220.9 
#> AIC: -421.8 
#> BIC: -383.3 
#> RMSE: 0.1537 
#> Efron's R2: 0.09242 
#> Mean Absolute Error: 0.1232 
#> 
#> Convergence status: Successful 
#> 

# Interpretation:
# - Lambda varies by priming: Seven-fold priming may produce more
#   extreme/polarized probability judgments
# }
```
