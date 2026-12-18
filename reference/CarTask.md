# Partition-Primed Probability Judgment Task for Car Dealership

Data from a cognitive experiment examining how partition priming affects
probability judgments in a car dealership context. Participants judged
probabilities under different framing conditions.

## Usage

``` r
CarTask
```

## Format

A data frame with 155 observations on 3 variables:

- task:

  factor with levels `Car` and `Salesperson` indicating the
  condition/question type.

- probability:

  numeric. Estimated probability (response variable), from 0.1 to 0.999.

- NFCCscale:

  numeric. Combined score from the Need for Closure and Need for
  Certainty scales, which are strongly correlated; from 1.75 to 4.57.

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
original source is the supplements of Smithson et al. (2011).

## Details

All participants in the study were undergraduate students at The
Australian National University, some of whom obtained course credit in
first-year Psychology for their participation.

**Task questions:**

- **Car condition:** "What is the probability that a customer trades in
  a coupe?"

- **Salesperson condition:** "What is the probability that a customer
  buys a car from Carlos?" (out of four possible salespersons)

The key manipulation is the implicit partition: In the Car condition,
there are multiple car types (binary: coupe vs. not coupe), while in the
Salesperson condition, there are four specific salespersons. Classical
findings suggest that different partition structures lead to different
probability estimates even when the actual probabilities are equivalent.

The NFCC scale (Need for Closure and Certainty) measures individual
differences in tolerance for ambiguity. Higher scores indicate greater
need for definitive answers and discomfort with uncertainty.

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
#> Loading required package: gkwdist

data(CarTask)

# Example 1: Task effects on probability judgments
# Do people judge probabilities differently for car vs. salesperson?
fit_kw <- gkwreg(
  probability ~ task,
  data = CarTask,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = probability ~ task, data = CarTask, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3273 -0.1602 -0.0231 -0.0180  0.0727  0.6059 
#> 
#> Coefficients:
#>                       Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)      0.59548    0.09165   6.498 8.16e-11 ***
#> alpha:taskSalesperson -0.11015    0.10146  -1.086    0.278    
#> beta:(Intercept)       1.09659    0.12178   9.004  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                         2.5 % 97.5 %
#> alpha:(Intercept)      0.4159 0.7751
#> alpha:taskSalesperson -0.3090 0.0887
#> beta:(Intercept)       0.8579 1.3353
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.72
#> beta: 2.994
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 155 
#> Number of parameters: 3 
#> Residual degrees of freedom: 152 
#> Log-likelihood: 34.76 
#> AIC: -63.52 
#> BIC: -54.39 
#> RMSE: 0.1812 
#> Efron's R2: -0.002651 
#> Mean Absolute Error: 0.1485 
#> 
#> Convergence status: Successful 
#> Iterations: 18 
#> 

# Interpretation:
# - Alpha: Task type affects mean probability estimate
#   Salesperson condition (1/4 = 0.25) vs. car type (unclear baseline)

# Example 2: Individual differences model
# Need for Closure/Certainty may moderate probability judgments
fit_kw_nfcc <- gkwreg(
  probability ~ task * NFCCscale |
    task,
  data = CarTask,
  family = "kw"
)
summary(fit_kw_nfcc)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = probability ~ task * NFCCscale | task, data = CarTask, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3057 -0.1551 -0.0092 -0.0182  0.0917  0.5957 
#> 
#> Coefficients:
#>                                 Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)                 0.0106     0.4239   0.025   0.9801    
#> alpha:taskSalesperson             0.4263     0.7016   0.608   0.5435    
#> alpha:NFCCscale                   0.2272     0.1232   1.845   0.0651 .  
#> alpha:taskSalesperson:NFCCscale  -0.2456     0.2011  -1.221   0.2220    
#> beta:(Intercept)                  1.4714     0.1864   7.892 2.97e-15 ***
#> beta:taskSalesperson             -0.6039     0.2487  -2.428   0.0152 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                   2.5 %  97.5 %
#> alpha:(Intercept)               -0.8202  0.8414
#> alpha:taskSalesperson           -0.9489  1.8015
#> alpha:NFCCscale                 -0.0142  0.4687
#> alpha:taskSalesperson:NFCCscale -0.6397  0.1486
#> beta:(Intercept)                 1.1060  1.8368
#> beta:taskSalesperson            -1.0915 -0.1164
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.815
#> beta: 3.374
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 155 
#> Number of parameters: 6 
#> Residual degrees of freedom: 149 
#> Log-likelihood: 38.98 
#> AIC: -65.96 
#> BIC: -47.7 
#> RMSE: 0.1795 
#> Efron's R2: 0.01656 
#> Mean Absolute Error: 0.1467 
#> 
#> Convergence status: Successful 
#> Iterations: 19 
#> 

# Interpretation:
# - Interaction: NFCC may have different effects depending on task
#   People high in need for certainty may respond differently to
#   explicit partitions (4 salespersons) vs. implicit partitions (car types)
# - Beta: Precision varies by task type

# Example 3: Exponentiated Kumaraswamy for extreme estimates
# Some participants may give very extreme probability estimates
fit_ekw <- gkwreg(
  probability ~ task * NFCCscale | # alpha
    task | # beta
    task, # lambda: extremity differs by task
  data = CarTask,
  family = "ekw"
)
#> using C++ compiler: ‘g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0’
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
summary(fit_ekw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: ekw 
#> 
#> Call:
#> gkwreg(formula = probability ~ task * NFCCscale | task | task, 
#>     data = CarTask, family = "ekw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2677 -0.1043  0.0323  0.0379  0.1323  0.6580 
#> 
#> Coefficients:
#>                                 Estimate Std. Error z value Pr(>|z|)  
#> alpha:(Intercept)               -8.24237        NaN     NaN      NaN  
#> alpha:taskSalesperson           -6.01042        NaN     NaN      NaN  
#> alpha:NFCCscale                  0.21950    0.09682   2.267   0.0234 *
#> alpha:taskSalesperson:NFCCscale -0.31412    0.17471  -1.798   0.0722 .
#> beta:(Intercept)                 0.86276        NaN     NaN      NaN  
#> beta:taskSalesperson            -0.13796    0.10093  -1.367   0.1717  
#> lambda:(Intercept)              17.57113        NaN     NaN      NaN  
#> lambda:taskSalesperson          12.11201        NaN     NaN      NaN  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                   2.5 % 97.5 %
#> alpha:(Intercept)                   NaN    NaN
#> alpha:taskSalesperson               NaN    NaN
#> alpha:NFCCscale                  0.0297 0.4093
#> alpha:taskSalesperson:NFCCscale -0.6565 0.0283
#> beta:(Intercept)                    NaN    NaN
#> beta:taskSalesperson            -0.3358 0.0599
#> lambda:(Intercept)                  NaN    NaN
#> lambda:taskSalesperson              NaN    NaN
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 0.0002777
#> beta: 2.218
#> gamma: 1
#> delta: 0
#> lambda: 3.867e+12
#> 
#> Model fit statistics:
#> Number of observations: 155 
#> Number of parameters: 8 
#> Residual degrees of freedom: 147 
#> Log-likelihood: 55.62 
#> AIC: -95.24 
#> BIC: -70.89 
#> RMSE: 0.1843 
#> Efron's R2: -0.03669 
#> Mean Absolute Error: 0.1508 
#> 
#> Convergence status: Failed 
#> Iterations: 65 
#> 

# Interpretation:
# - Lambda varies by task: Salesperson condition (explicit partition)
#   may produce more extreme estimates (closer to 0 or 1)

# Visualization: Probability by task and NFCC
plot(probability ~ NFCCscale,
  data = CarTask,
  col = c("blue", "red")[task], pch = 19,
  xlab = "Need for Closure/Certainty", ylab = "Probability Estimate",
  main = "Car Task: Individual Differences in Probability Judgment"
)
legend("topright",
  legend = levels(CarTask$task),
  col = c("blue", "red"), pch = 19
)


# Distribution comparison
boxplot(probability ~ task,
  data = CarTask,
  xlab = "Task Condition", ylab = "Probability Estimate",
  main = "Partition Priming Effects",
  col = c("lightblue", "lightcoral")
)
abline(h = 0.25, lty = 2, col = "gray")
text(1.5, 0.27, "Uniform (1/4)", col = "gray")

# }
```
