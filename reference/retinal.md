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
#> alpha:LogT        -0.25597    0.25055  -1.022  0.30695    
#> alpha:LogT2       -0.12019    0.06061  -1.983  0.04738 *  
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
#> alpha:(Intercept)   1.36717    1.11947   1.221  0.22198    
#> alpha:LogT          0.27551    0.32918   0.837  0.40262    
#> alpha:LogT2        -0.16545    0.05962  -2.775  0.00552 ** 
#> alpha:Level        -0.38902    0.39384  -0.988  0.32327    
#> beta:(Intercept)   -1.36471    0.34795  -3.922 8.78e-05 ***
#> beta:Level          0.25159    0.19004   1.324  0.18554    
#> beta:LogT           0.54369    0.12922   4.208 2.58e-05 ***
#> lambda:(Intercept) -0.32759    0.76213  -0.430  0.66732    
#> lambda:Level        0.92337    0.39316   2.349  0.01884 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                      2.5 %  97.5 %
#> alpha:(Intercept)  -0.8269  3.5613
#> alpha:LogT         -0.3697  0.9207
#> alpha:LogT2        -0.2823 -0.0486
#> alpha:Level        -1.1609  0.3829
#> beta:(Intercept)   -2.0467 -0.6827
#> beta:Level         -0.1209  0.6241
#> beta:LogT           0.2904  0.7970
#> lambda:(Intercept) -1.8213  1.1662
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
#> Warning: Estimates at the boundary of the parameter space (delta).
#>   Estimates and inference may be unreliable.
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
#> -0.5783 -0.0969  0.0249 -0.0016  0.1098  0.5081 
#> 
#> Coefficients:
#>                     Estimate Std. Error z value Pr(>|z|)   
#> gamma:(Intercept)    3.47852    1.35718   2.563  0.01038 * 
#> gamma:LogT          -0.71762    0.22672  -3.165  0.00155 **
#> gamma:LogT2          0.04323    0.06053   0.714  0.47517   
#> gamma:Level         -1.92305    1.14002  -1.687  0.09163 . 
#> delta:(Intercept)  -27.63152   13.41257  -2.060  0.03939 * 
#> delta:LogT           6.91718    3.24294   2.133  0.03293 * 
#> delta:Level          6.25524    3.04990   2.051  0.04027 * 
#> lambda:(Intercept)  -1.39568    1.34176  -1.040  0.29825   
#> lambda:Level         2.61912    1.14616   2.285  0.02231 * 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                       2.5 %  97.5 %
#> gamma:(Intercept)    0.8185  6.1385
#> gamma:LogT          -1.1620 -0.2733
#> gamma:LogT2         -0.0754  0.1619
#> gamma:Level         -4.1575  0.3114
#> delta:(Intercept)  -53.9197 -1.3434
#> delta:LogT           0.5611 13.2732
#> delta:Level          0.2775 12.2329
#> lambda:(Intercept)  -4.0255  1.2341
#> lambda:Level         0.3727  4.8655
#> 
#> Link functions:
#> gamma: log
#> delta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 22.74
#> delta: 37.22
#> lambda: 1.475
#> 
#> Model fit statistics:
#> Number of observations: 181 
#> Number of parameters: 9 
#> Residual degrees of freedom: 172 
#> Log-likelihood: 115.6 
#> AIC: -213.1 
#> BIC: -184.3 
#> RMSE: 0.2063 
#> Efron's R2: 0.5576 
#> Mean Absolute Error: 0.1587 
#> 
#> Convergence status: Successful 
#> 

# Model comparison
AIC(fit_kw, fit_kw_hetero, fit_ekw, fit_mc)
#>               df       AIC
#> fit_kw         6 -195.3603
#> fit_kw_hetero  7 -236.7587
#> fit_ekw        9 -240.3186
#> fit_mc         9 -213.1184
# }
```
