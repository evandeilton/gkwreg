# Imprecise Probabilities for Sunday Weather and Boeing Stock Task

Data from a cognitive psychology experiment where participants estimated
upper and lower probabilities for events to occur and not to occur. The
study examines judgment under uncertainty with imprecise probability
assessments.

## Usage

``` r
ImpreciseTask
```

## Format

A data frame with 242 observations on 3 variables:

- task:

  factor with levels `Boeing stock` and `Sunday weather`. Indicates
  which task the participant performed.

- location:

  numeric. Average of the lower estimate for the event not to occur and
  the upper estimate for the event to occur, from 0.02 to 0.93.

- difference:

  numeric. Difference between the lower and upper estimates for the
  event to occur, from 0 to 1 (both boundary values occur).

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
original source is the supplements of Smithson et al. (2011).

## Details

All participants in the study were either first- or second-year
undergraduate students in psychology, none of whom had a strong
background in probability or were familiar with imprecise probability
theories.

The Sunday weather task is described in
[`WeatherTask`](https://evandeilton.github.io/gkwreg/reference/WeatherTask.md).

For the Boeing stock task, participants were asked to estimate the
probability that Boeing's stock would rise more than those in a list of
30 companies.

For each task, participants were asked to provide lower and upper
estimates for the event to occur and not to occur.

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

data(ImpreciseTask)

# Example 1: Basic model with task effects
# Probability location varies by task type and uncertainty level
fit_kw <- gkwreg(location ~ task * difference,
  data = ImpreciseTask,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = location ~ task * difference, data = ImpreciseTask, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3555 -0.0787  0.0275  0.0020  0.0945  0.3500 
#> 
#> Coefficients:
#>                                     Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)                    1.25137    0.11593  10.794   <2e-16 ***
#> alpha:taskSunday weather            -0.09542    0.11108  -0.859   0.3903    
#> alpha:difference                     0.28621    0.21709   1.318   0.1874    
#> alpha:taskSunday weather:difference  0.43789    0.25964   1.687   0.0917 .  
#> beta:(Intercept)                     2.74024    0.15339  17.865   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                       2.5 % 97.5 %
#> alpha:(Intercept)                    1.0242 1.4786
#> alpha:taskSunday weather            -0.3131 0.1223
#> alpha:difference                    -0.1393 0.7117
#> alpha:taskSunday weather:difference -0.0710 0.9468
#> beta:(Intercept)                     2.4396 3.0409
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 3.805
#> beta: 15.49
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 242 
#> Number of parameters: 5 
#> Residual degrees of freedom: 237 
#> Log-likelihood: 162.2 
#> AIC: -314.3 
#> BIC: -296.9 
#> RMSE: 0.1198 
#> Efron's R2: 0.101 
#> Mean Absolute Error: 0.09811 
#> 
#> Convergence status: Successful 
#> Iterations: 25 
#> 

# Interpretation:
# - Alpha: Task type and uncertainty (difference) interact to affect
#   probability estimates
# - Different tasks may have different baseline probability assessments

# Example 2: Heteroscedastic model
# Precision of estimates may vary by task and uncertainty
fit_kw_hetero <- gkwreg(
  location ~ task * difference |
    task + difference,
  data = ImpreciseTask,
  family = "kw"
)
summary(fit_kw_hetero)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = location ~ task * difference | task + difference, 
#>     data = ImpreciseTask, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3607 -0.0787  0.0333  0.0011  0.0907  0.3575 
#> 
#> Coefficients:
#>                                     Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)                     1.7403     0.1329  13.092  < 2e-16 ***
#> alpha:taskSunday weather             -0.4913     0.1365  -3.598 0.000320 ***
#> alpha:difference                     -0.1068     0.2145  -0.498 0.618558    
#> alpha:taskSunday weather:difference   0.3001     0.2410   1.245 0.213145    
#> beta:(Intercept)                      4.4688     0.4707   9.493  < 2e-16 ***
#> beta:taskSunday weather              -1.4832     0.4354  -3.407 0.000658 ***
#> beta:difference                      -1.3788     0.5970  -2.309 0.020925 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                       2.5 %  97.5 %
#> alpha:(Intercept)                    1.4798  2.0009
#> alpha:taskSunday weather            -0.7589 -0.2237
#> alpha:difference                    -0.5272  0.3136
#> alpha:taskSunday weather:difference -0.1723  0.7725
#> beta:(Intercept)                     3.5462  5.3914
#> beta:taskSunday weather             -2.3366 -0.6299
#> beta:difference                     -2.5489 -0.2086
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 4.164
#> beta: 25.38
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 242 
#> Number of parameters: 7 
#> Residual degrees of freedom: 235 
#> Log-likelihood: 170.6 
#> AIC: -327.3 
#> BIC: -302.9 
#> RMSE: 0.1197 
#> Efron's R2: 0.102 
#> Mean Absolute Error: 0.09725 
#> 
#> Convergence status: Successful 
#> Iterations: 32 
#> 

# Interpretation:
# - Beta: Variability in estimates differs between tasks
#   Higher uncertainty (difference) may lead to less precise estimates

# Example 3: McDonald distribution for extreme uncertainty
# Some participants may show very extreme probability assessments
fit_mc <- gkwreg(
  location ~ task * difference | # gamma: full interaction
    task * difference | # delta: full interaction
    task, # lambda: task affects extremity
  data = ImpreciseTask,
  family = "mc",
  control = gkw_control(
    method = "BFGS",
    maxit = 1500
  )
)
#> using C++ compiler: ‘g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0’
summary(fit_mc)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: mc 
#> 
#> Call:
#> gkwreg(formula = location ~ task * difference | task * difference | 
#>     task, data = ImpreciseTask, family = "mc", control = gkw_control(method = "BFGS", 
#>     maxit = 1500))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3714 -0.0796  0.0345  0.0006  0.0975  0.2832 
#> 
#> Coefficients:
#>                                     Estimate Std. Error z value Pr(>|z|)  
#> gamma:(Intercept)                     1.3125     1.1811   1.111   0.2665  
#> gamma:taskSunday weather             -1.4529     1.2055  -1.205   0.2281  
#> gamma:difference                      0.8282     0.3678   2.252   0.0243 *
#> gamma:taskSunday weather:difference  -0.1056     0.5230  -0.202   0.8400  
#> delta:(Intercept)                    -1.7630     5.4984  -0.321   0.7485  
#> delta:taskSunday weather              7.1363     6.0854   1.173   0.2409  
#> delta:difference                     46.9677   116.7224   0.402   0.6874  
#> delta:taskSunday weather:difference -54.2550   116.7752  -0.465   0.6422  
#> lambda:(Intercept)                    0.3466     0.7147   0.485   0.6276  
#> lambda:taskSunday weather             0.8074     0.7242   1.115   0.2649  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                         2.5 %   97.5 %
#> gamma:(Intercept)                     -1.0025   3.6275
#> gamma:taskSunday weather              -3.8157   0.9098
#> gamma:difference                       0.1074   1.5491
#> gamma:taskSunday weather:difference   -1.1307   0.9195
#> delta:(Intercept)                    -12.5396   9.0136
#> delta:taskSunday weather              -4.7908  19.0634
#> delta:difference                    -181.8041 275.7394
#> delta:taskSunday weather:difference -283.1302 174.6202
#> lambda:(Intercept)                    -1.0541   1.7474
#> lambda:taskSunday weather             -0.6119   2.2267
#> 
#> Link functions:
#> gamma: log
#> delta: logit
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 2.307
#> delta: 9.505
#> lambda: 2.656
#> 
#> Model fit statistics:
#> Number of observations: 242 
#> Number of parameters: 10 
#> Residual degrees of freedom: 232 
#> Log-likelihood: 168.8 
#> AIC: -317.6 
#> BIC: -282.7 
#> RMSE: 0.1203 
#> Efron's R2: 0.09339 
#> Mean Absolute Error: 0.09867 
#> 
#> Convergence status: Successful 
#> 

# Interpretation:
# - Lambda varies by task: Weather vs. stock may produce
#   different patterns of extreme probability assessments
# }
```
