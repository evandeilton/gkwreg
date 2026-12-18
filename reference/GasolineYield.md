# Gasoline Yield from Crude Oil

Operational data on the proportion of crude oil converted to gasoline
after distillation and fractionation processes.

## Usage

``` r
GasolineYield
```

## Format

A data frame with 32 observations on 6 variables:

- yield:

  numeric. Proportion of crude oil converted to gasoline after
  distillation and fractionation (response variable), from 0.028 to
  0.457.

- gravity:

  numeric. Crude oil gravity in degrees API (American Petroleum
  Institute scale).

- pressure:

  numeric. Vapor pressure of crude oil in pounds per square inch (psi).

- temp10:

  numeric. Temperature in degrees Fahrenheit at which 10\\ crude oil has
  vaporized.

- temp:

  numeric. Temperature in degrees Fahrenheit at which all gasoline has
  vaporized (end point).

- batch:

  factor with levels `1` to `10`. Batch indicator distinguishing the 10
  different crude oils used in the experiment.

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
original source is Prater (1956).

## Details

This dataset was collected by Prater (1956) to study gasoline yield from
crude oil. The dependent variable is the proportion of crude oil after
distillation and fractionation. Atkinson (1985) analyzed this dataset
using linear regression and noted that there is "indication that the
error distribution is not quite symmetrical, giving rise to some unduly
large and small residuals".

The dataset contains 32 observations. It has been noted (Daniel and
Wood, 1971, Chapter 8) that there are only ten sets of values of the
first three explanatory variables which correspond to ten different
crudes subjected to experimentally controlled distillation conditions.
These conditions are captured in variable `batch` and the data were
ordered according to the ascending order of `temp10`.

## References

Atkinson, A.C. (1985). *Plots, Transformations and Regression: An
Introduction to Graphical Methods of Diagnostic Regression Analysis*.
New York: Oxford University Press.

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Daniel, C., and Wood, F.S. (1971). *Fitting Equations to Data*. New
York: John Wiley and Sons.

Ferrari, S.L.P., and Cribari-Neto, F. (2004). Beta Regression for
Modeling Rates and Proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.

Prater, N.H. (1956). Estimate Gasoline Yields from Crudes. *Petroleum
Refiner*, **35**(5), 236–238.

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(GasolineYield)

# Example 1: Kumaraswamy regression with batch effects
# Model mean yield as function of batch and temperature
# Allow precision to vary with temperature (heteroscedasticity)
fit_kw <- gkwreg(yield ~ batch + temp | temp,
  data = GasolineYield,
  family = "kw"
)
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = yield ~ batch + temp | temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.1701 -0.0087  0.0058  0.0053  0.0102  0.2546 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.289626   0.029079   9.960  < 2e-16 ***
#> alpha:batch1       0.826939   0.029282  28.241  < 2e-16 ***
#> alpha:batch2       0.582631   0.031266  18.635  < 2e-16 ***
#> alpha:batch3       0.710490   0.029125  24.395  < 2e-16 ***
#> alpha:batch4       0.463181   0.026278  17.626  < 2e-16 ***
#> alpha:batch5       0.520866   0.026341  19.774  < 2e-16 ***
#> alpha:batch6       0.447345   0.027324  16.372  < 2e-16 ***
#> alpha:batch7       0.223504   0.025108   8.902  < 2e-16 ***
#> alpha:batch8       0.201423   0.026259   7.671 1.71e-14 ***
#> alpha:batch9       0.139537   0.029765   4.688 2.76e-06 ***
#> alpha:temp         0.006478        NaN     NaN      NaN    
#> beta:(Intercept)  17.783893   1.437320  12.373  < 2e-16 ***
#> beta:temp          0.034918   0.002937  11.888  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.2326  0.3466
#> alpha:batch1       0.7695  0.8843
#> alpha:batch2       0.5214  0.6439
#> alpha:batch3       0.6534  0.7676
#> alpha:batch4       0.4117  0.5147
#> alpha:batch5       0.4692  0.5725
#> alpha:batch6       0.3938  0.5009
#> alpha:batch7       0.1743  0.2727
#> alpha:batch8       0.1500  0.2529
#> alpha:batch9       0.0812  0.1979
#> alpha:temp            NaN     NaN
#> beta:(Intercept)  14.9668 20.6010
#> beta:temp          0.0292  0.0407
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 19.16
#> beta: 3.634e+13
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 13 
#> Residual degrees of freedom: 19 
#> Log-likelihood: 96.79 
#> AIC: -167.6 
#> BIC: -148.5 
#> RMSE: 0.06399 
#> Efron's R2: 0.6323 
#> Mean Absolute Error: 0.03356 
#> 
#> Convergence status: Failed 
#> Iterations: 84 
#> 

# Interpretation:
# - Alpha (mean): Different batches have different baseline yields
#   Temperature affects yield transformation
# - Beta (precision): Higher temperatures may produce more variable yields

# Example 2: Full model with all physical-chemical properties
fit_kw_full <- gkwreg(
  yield ~ gravity + pressure + temp10 + temp |
    temp10 + temp,
  data = GasolineYield,
  family = "kw"
)
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
summary(fit_kw_full)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = yield ~ gravity + pressure + temp10 + temp | 
#>     temp10 + temp, data = GasolineYield, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0416 -0.0127  0.0028  0.0011  0.0099  0.0526 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.457566   0.166034   2.756  0.00585 ** 
#> alpha:gravity      0.001540   0.003912   0.394  0.69381    
#> alpha:pressure     0.024646   0.012935   1.905  0.05673 .  
#> alpha:temp10      -0.001364        NaN     NaN      NaN    
#> alpha:temp         0.005833        NaN     NaN      NaN    
#> beta:(Intercept)  -1.764033   3.730994  -0.473  0.63635    
#> beta:temp10        0.059915   0.013137   4.561 5.10e-06 ***
#> beta:temp          0.008332   0.001735   4.802 1.57e-06 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 % 97.5 %
#> alpha:(Intercept)  0.1321 0.7830
#> alpha:gravity     -0.0061 0.0092
#> alpha:pressure    -0.0007 0.0500
#> alpha:temp10          NaN    NaN
#> alpha:temp            NaN    NaN
#> beta:(Intercept)  -9.0766 5.5486
#> beta:temp10        0.0342 0.0857
#> beta:temp          0.0049 0.0117
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 9.934
#> beta: 87905088
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 8 
#> Residual degrees of freedom: 24 
#> Log-likelihood: 80.45 
#> AIC: -144.9 
#> BIC: -133.2 
#> RMSE: 0.01997 
#> Efron's R2: 0.9642 
#> Mean Absolute Error: 0.0152 
#> 
#> Convergence status: Failed 
#> Iterations: 72 
#> 

# Interpretation:
# - Mean model captures effects of crude oil properties
# - Precision varies with vaporization temperatures

# Example 3: Exponentiated Kumaraswamy for extreme yields
# Some batches may produce unusually high/low yields
fit_ekw <- gkwreg(
  yield ~ batch + temp | # alpha: batch effects
    temp | # beta: temperature precision
    batch, # lambda: batch-specific tail behavior
  data = GasolineYield,
  family = "ekw"
)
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
#> gkwreg(formula = yield ~ batch + temp | temp | batch, data = GasolineYield, 
#>     family = "ekw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0274 -0.0110 -0.0015  0.0059  0.0084  0.2229 
#> 
#> Coefficients:
#>                     Estimate Std. Error z value Pr(>|z|)
#> alpha:(Intercept)  -0.244020        NaN     NaN      NaN
#> alpha:batch1        0.548519        NaN     NaN      NaN
#> alpha:batch2        0.497610        NaN     NaN      NaN
#> alpha:batch3        0.678336        NaN     NaN      NaN
#> alpha:batch4        0.326126        NaN     NaN      NaN
#> alpha:batch5        0.505008        NaN     NaN      NaN
#> alpha:batch6        0.318588        NaN     NaN      NaN
#> alpha:batch7        0.168312        NaN     NaN      NaN
#> alpha:batch8        0.193601        NaN     NaN      NaN
#> alpha:batch9        0.099338        NaN     NaN      NaN
#> alpha:temp          0.006053        NaN     NaN      NaN
#> beta:(Intercept)   10.787426        NaN     NaN      NaN
#> beta:temp           0.012879        NaN     NaN      NaN
#> lambda:(Intercept) -0.267109        NaN     NaN      NaN
#> lambda:batch1      35.923662        NaN     NaN      NaN
#> lambda:batch2       2.957974        NaN     NaN      NaN
#> lambda:batch3       1.027891        NaN     NaN      NaN
#> lambda:batch4       7.134283        NaN     NaN      NaN
#> lambda:batch5       0.521798        NaN     NaN      NaN
#> lambda:batch6       6.642727        NaN     NaN      NaN
#> lambda:batch7       2.044108        NaN     NaN      NaN
#> lambda:batch8       0.649515        NaN     NaN      NaN
#> lambda:batch9       1.355796        NaN     NaN      NaN
#> 
#> Confidence intervals (95%):
#>                    2.5 % 97.5 %
#> alpha:(Intercept)    NaN    NaN
#> alpha:batch1         NaN    NaN
#> alpha:batch2         NaN    NaN
#> alpha:batch3         NaN    NaN
#> alpha:batch4         NaN    NaN
#> alpha:batch5         NaN    NaN
#> alpha:batch6         NaN    NaN
#> alpha:batch7         NaN    NaN
#> alpha:batch8         NaN    NaN
#> alpha:batch9         NaN    NaN
#> alpha:temp           NaN    NaN
#> beta:(Intercept)     NaN    NaN
#> beta:temp            NaN    NaN
#> lambda:(Intercept)   NaN    NaN
#> lambda:batch1        NaN    NaN
#> lambda:batch2        NaN    NaN
#> lambda:batch3        NaN    NaN
#> lambda:batch4        NaN    NaN
#> lambda:batch5        NaN    NaN
#> lambda:batch6        NaN    NaN
#> lambda:batch7        NaN    NaN
#> lambda:batch8        NaN    NaN
#> lambda:batch9        NaN    NaN
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 8.824
#> beta: 4901957
#> gamma: 1
#> delta: 0
#> lambda: 3.823e+14
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 23 
#> Residual degrees of freedom: 9 
#> Log-likelihood: 114.2 
#> AIC: -182.4 
#> BIC: -148.7 
#> RMSE: 0.04197 
#> Efron's R2: 0.8418 
#> Mean Absolute Error: 0.01837 
#> 
#> Convergence status: Failed 
#> Iterations: 96 
#> 

# Interpretation:
# - Lambda varies by batch: Some crude oils have more extreme
#   yield distributions (heavy tails for very high/low yields)

# Model comparison: Does tail flexibility improve fit?
anova(fit_kw, fit_ekw)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ batch + temp | temp
#> Model 2: yield ~ batch + temp | temp | batch
#> 
#>         Resid. Df Resid. Dev Df Deviance   Pr(>Chi)    
#> fit_kw   19.00000 -193.58291                           
#> fit_ekw   9.00000 -228.38056 10 34.79765 0.00013519 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Diagnostic plots
par(mfrow = c(2, 2))
plot(fit_kw, which = c(1, 2, 4, 5))
#> Simulating envelope ( 100 iterations): .......... Done!

par(mfrow = c(1, 1))
# }
```
