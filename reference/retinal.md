# Intraocular Gas Decay in Retinal Surgery

Longitudinal data on the recorded decay of intraocular gas
(perfluoropropane) in complex retinal surgeries. The dataset tracks the
proportion of gas remaining over time following vitrectomy procedures.

## Usage

``` r
retinal
```

## Format

A data frame with 181 observations on 6 variables:

- Gas:

  numeric. Proportion of intraocular gas remaining (response variable),
  from 0.001 to 0.999.

- Time:

  integer. Time of measurement after surgery, from 1 to 78.

- LogT:

  numeric. Logarithm of time, `log(Time)`.

- LogT2:

  numeric. Squared logarithm of time, `log(Time)^2`.

- Level:

  numeric. Gas concentration level coded -1, 0 or 1; constant within
  patient.

- ID:

  factor with levels `1` to `31`. Patient identifier; each patient has
  between 3 and 15 measurements.

## Source

Based on clinical data from vitreoretinal surgery patients. Originally
analyzed in Song and Tan (2000).

## Details

This longitudinal dataset comes from a study of gas decay following
vitreoretinal surgery. Perfluoropropane (C3F8) is commonly used as a
temporary tamponade agent in retinal detachment repair and other complex
vitreoretinal procedures.

**Clinical background:** During vitrectomy for retinal detachment, gas
bubbles are injected into the vitreous cavity to help reattach the
retina by providing internal tamponade. The gas gradually absorbs and
dissipates over time. Understanding the decay rate is important for:

- Predicting when patients can resume normal activities (esp. air
  travel)

- Assessing treatment efficacy

- Planning follow-up examinations

**Decay kinetics:** Gas decay typically follows a nonlinear pattern that
can be approximated by exponential or power-law functions. The log
transformation (LogT, LogT2) helps linearize these relationships for
regression modeling.

**Data structure:** This is a longitudinal/panel dataset with repeated
measurements on the same patients over time. Correlation structures
(exchangeable, AR(1), etc.) should be considered when modeling.

The proportional nature of the gas variable (bounded between 0 and 1)
makes this dataset ideal for:

- Simplex marginal models (original application by Song & Tan 2000)

- Beta regression with longitudinal correlation structures

- Kumaraswamy regression with heteroscedastic errors

## References

Meyers, S.M., Ambler, J.S., Tan, M., Werner, J.C., and Huang, S.S.
(1992). Variation of Perfluoropropane Disappearance After Vitrectomy.
*Retina*, **12**, 359–363.

Song, P.X.-K., and Tan, M. (2000). Marginal Models for Longitudinal
Continuous Proportional Data. *Biometrics*, **56**, 496–502.
[doi:10.1111/j.0006-341x.2000.00496.x](https://doi.org/10.1111/j.0006-341x.2000.00496.x)

Song, P.X.-K., Qiu, Z., and Tan, M. (2004). Modelling Heterogeneous
Dispersion in Marginal Models for Longitudinal Proportional Data.
*Biometrical Journal*, **46**, 540–553.

Qiu, Z., Song, P.X.-K., and Tan, M. (2008). Simplex Mixed-Effects Models
for Longitudinal Proportional Data. *Scandinavian Journal of
Statistics*, **35**, 577–596.
[doi:10.1111/j.1467-9469.2008.00603.x](https://doi.org/10.1111/j.1467-9469.2008.00603.x)

Zhang, P., Qiu, Z., and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(retinal)

# Example 1: Nonlinear time decay with level effects
# Model gas decay as quadratic function of log-time
# Allow precision to vary by initial gas concentration
fit_kw <- gkwreg(
  Gas ~ LogT + LogT2 + Level |
    Level,
  data = retinal,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = Gas ~ LogT + LogT2 + Level | Level, data = retinal, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.5665 -0.2076  0.0087 -0.0436  0.0973  0.4070 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.69138    0.22256   7.600 2.97e-14 ***
#> alpha:LogT        -0.25597    0.25054  -1.022  0.30694    
#> alpha:LogT2       -0.12019    0.06061  -1.983  0.04737 *  
#> alpha:Level        0.51892    0.15828   3.279  0.00104 ** 
#> beta:(Intercept)  -0.40918    0.09481  -4.316 1.59e-05 ***
#> beta:Level         0.08475    0.13199   0.642  0.52083    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.2552  2.1276
#> alpha:LogT        -0.7470  0.2351
#> alpha:LogT2       -0.2390 -0.0014
#> alpha:Level        0.2087  0.8291
#> beta:(Intercept)  -0.5950 -0.2233
#> beta:Level        -0.1740  0.3434
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 2.672
#> beta: 0.6777
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 181 
#> Number of parameters: 6 
#> Residual degrees of freedom: 175 
#> Log-likelihood: 103.7 
#> AIC: -195.4 
#> BIC: -176.2 
#> RMSE: 0.2194 
#> Efron's R2: 0.4995 
#> Mean Absolute Error: 0.177 
#> 
#> Convergence status: Successful 
#> Iterations: 25 
#> 

# Interpretation:
# - Alpha: Decay curve shape varies by initial gas concentration
#   LogT + LogT2 capture nonlinear exponential-like decay
# - Beta: Precision differs by concentration level
#   Higher concentration may produce more/less variable decay

# Example 2: Heteroscedastic model
# Variability in gas proportion may change over time
fit_kw_hetero <- gkwreg(
  Gas ~ LogT + LogT2 + Level |
    Level + LogT,
  data = retinal,
  family = "kw"
)
summary(fit_kw_hetero)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = Gas ~ LogT + LogT2 + Level | Level + LogT, data = retinal, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.5255 -0.1218  0.0192 -0.0077  0.1092  0.5330 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.90708    0.34706   2.614  0.00896 ** 
#> alpha:LogT         0.40384    0.29920   1.350  0.17711    
#> alpha:LogT2       -0.19493    0.05992  -3.253  0.00114 ** 
#> alpha:Level        0.41066    0.13956   2.943  0.00326 ** 
#> beta:(Intercept)  -1.25839    0.18008  -6.988 2.79e-12 ***
#> beta:Level         0.10830    0.13838   0.783  0.43384    
#> beta:LogT          0.51739    0.08071   6.410 1.45e-10 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.2269  1.5873
#> alpha:LogT        -0.1826  0.9903
#> alpha:LogT2       -0.3124 -0.0775
#> alpha:Level        0.1371  0.6842
#> beta:(Intercept)  -1.6113 -0.9054
#> beta:Level        -0.1629  0.3795
#> beta:LogT          0.3592  0.6756
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 2.25
#> beta: 1.063
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 181 
#> Number of parameters: 7 
#> Residual degrees of freedom: 174 
#> Log-likelihood: 125.4 
#> AIC: -236.8 
#> BIC: -214.4 
#> RMSE: 0.2059 
#> Efron's R2: 0.5593 
#> Mean Absolute Error: 0.1565 
#> 
#> Convergence status: Successful 
#> Iterations: 29 
#> 

# Interpretation:
# - Beta: Precision varies with both level and time
#   Early measurements may be more variable than late measurements

# Test heteroscedasticity
anova(fit_kw, fit_kw_hetero)
#> Analysis of Deviance Table
#> 
#> Model 1: Gas ~ LogT + LogT2 + Level | Level
#> Model 2: Gas ~ LogT + LogT2 + Level | Level + LogT
#> 
#>               Resid. Df Resid. Dev Df Deviance Pr(>Chi)    
#> fit_kw        175.00000 -207.36034                         
#> fit_kw_hetero 174.00000 -250.75874  1 43.39840  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 3: Exponentiated Kumaraswamy for decay tails
# Gas decay may show different tail behavior at extreme time points
# (very fast initial decay or very slow residual decay)
fit_ekw <- gkwreg(
  Gas ~ LogT + LogT2 + Level | # alpha: decay curve
    Level + LogT | # beta: heteroscedasticity
    Level, # lambda: tail heaviness by level
  data = retinal,
  family = "ekw"
)
summary(fit_ekw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: ekw 
#> 
#> Call:
#> gkwreg(formula = Gas ~ LogT + LogT2 + Level | Level + LogT | 
#>     Level, data = retinal, family = "ekw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.5458 -0.1193  0.0229 -0.0057  0.1129  0.4863 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)   1.36717    1.11959   1.221  0.22203    
#> alpha:LogT          0.27551    0.32921   0.837  0.40267    
#> alpha:LogT2        -0.16545    0.05963  -2.775  0.00552 ** 
#> alpha:Level        -0.38902    0.39384  -0.988  0.32328    
#> beta:(Intercept)   -1.36471    0.34797  -3.922 8.78e-05 ***
#> beta:Level          0.25159    0.19004   1.324  0.18555    
#> beta:LogT           0.54369    0.12922   4.207 2.58e-05 ***
#> lambda:(Intercept) -0.32759    0.76218  -0.430  0.66734    
#> lambda:Level        0.92337    0.39316   2.349  0.01884 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                      2.5 %  97.5 %
#> alpha:(Intercept)  -0.8272  3.5615
#> alpha:LogT         -0.3697  0.9208
#> alpha:LogT2        -0.2823 -0.0486
#> alpha:Level        -1.1609  0.3829
#> beta:(Intercept)   -2.0467 -0.6827
#> beta:Level         -0.1209  0.6241
#> beta:LogT           0.2904  0.7970
#> lambda:(Intercept) -1.8214  1.1663
#> lambda:Level        0.1528  1.6940
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 2.771
#> beta: 1.082
#> gamma: 1
#> delta: 0
#> lambda: 1.08
#> 
#> Model fit statistics:
#> Number of observations: 181 
#> Number of parameters: 9 
#> Residual degrees of freedom: 172 
#> Log-likelihood: 129.2 
#> AIC: -240.3 
#> BIC: -211.5 
#> RMSE: 0.2016 
#> Efron's R2: 0.5774 
#> Mean Absolute Error: 0.1544 
#> 
#> Convergence status: Successful 
#> Iterations: 40 
#> 

# Interpretation:
# - Lambda varies by level: Different initial concentrations may have
#   different rates of extreme decay (very fast or very slow residual gas)
# - Important for predicting complete absorption time

# Example 4: McDonald distribution for asymmetric decay
# Alternative parameterization for skewed decay patterns
fit_mc <- gkwreg(
  Gas ~ LogT + LogT2 + Level | # gamma
    LogT + Level | # delta
    Level, # lambda
  data = retinal,
  family = "mc",
  control = gkw_control(
    method = "BFGS",
    maxit = 1500,
    reltol = 1e-8
  )
)
summary(fit_mc)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: mc 
#> 
#> Call:
#> gkwreg(formula = Gas ~ LogT + LogT2 + Level | LogT + Level | 
#>     Level, data = retinal, family = "mc", control = gkw_control(method = "BFGS", 
#>     maxit = 1500, reltol = 1e-08))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.5799 -0.1088  0.0191  0.0030  0.1117  0.5799 
#> 
#> Coefficients:
#>                     Estimate Std. Error z value Pr(>|z|)    
#> gamma:(Intercept)    5.48864    7.35064   0.747 0.455251    
#> gamma:LogT          -0.70081    0.23127  -3.030 0.002443 ** 
#> gamma:LogT2          0.05442    0.06731   0.809 0.418733    
#> gamma:Level         -1.94946    7.03022  -0.277 0.781552    
#> delta:(Intercept)  -14.91314    4.11273  -3.626 0.000288 ***
#> delta:LogT           3.45756    0.92538   3.736 0.000187 ***
#> delta:Level          1.99698    1.37267   1.455 0.145721    
#> lambda:(Intercept)  -3.42532    7.32739  -0.467 0.640165    
#> lambda:Level         2.65449    7.05144   0.376 0.706585    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                       2.5 %  97.5 %
#> gamma:(Intercept)   -8.9184 19.8956
#> gamma:LogT          -1.1541 -0.2475
#> gamma:LogT2         -0.0775  0.1863
#> gamma:Level        -15.7284 11.8295
#> delta:(Intercept)  -22.9739 -6.8523
#> delta:LogT           1.6438  5.2713
#> delta:Level         -0.6934  4.6874
#> lambda:(Intercept) -17.7867 10.9361
#> lambda:Level       -11.1661 16.4750
#> 
#> Link functions:
#> gamma: log
#> delta: logit
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 181.5
#> delta: 0.7051
#> lambda: 0.2003
#> 
#> Model fit statistics:
#> Number of observations: 181 
#> Number of parameters: 9 
#> Residual degrees of freedom: 172 
#> Log-likelihood: 111.7 
#> AIC: -205.3 
#> BIC: -176.5 
#> RMSE: 0.2025 
#> Efron's R2: 0.5735 
#> Mean Absolute Error: 0.1545 
#> 
#> Convergence status: Successful 
#> 

# Model comparison
AIC(fit_kw, fit_kw_hetero, fit_ekw, fit_mc)
#>               df       AIC
#> fit_kw         6 -195.3603
#> fit_kw_hetero  7 -236.7587
#> fit_ekw        9 -240.3186
#> fit_mc         9 -205.3252
# }
```
