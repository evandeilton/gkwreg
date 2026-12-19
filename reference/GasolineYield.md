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
#> -0.0300 -0.0056  0.0035  0.0001  0.0097  0.0218 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.152903   0.400579   2.878 0.004001 ** 
#> alpha:batch1       0.841775   0.031801  26.470  < 2e-16 ***
#> alpha:batch2       0.593896   0.032769  18.124  < 2e-16 ***
#> alpha:batch3       0.713408   0.030672  23.259  < 2e-16 ***
#> alpha:batch4       0.470057   0.029646  15.856  < 2e-16 ***
#> alpha:batch5       0.515341   0.030466  16.915  < 2e-16 ***
#> alpha:batch6       0.452813   0.030816  14.694  < 2e-16 ***
#> alpha:batch7       0.221680   0.028631   7.743 9.74e-15 ***
#> alpha:batch8       0.195347   0.031389   6.224 4.86e-10 ***
#> alpha:batch9       0.147387   0.034353   4.290 1.78e-05 ***
#> alpha:temp         0.003867   0.001074   3.599 0.000319 ***
#> beta:(Intercept)  43.603780  13.333657   3.270 0.001075 ** 
#> beta:temp         -0.042669   0.034061  -1.253 0.210309    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.3678  1.9380
#> alpha:batch1       0.7794  0.9041
#> alpha:batch2       0.5297  0.6581
#> alpha:batch3       0.6533  0.7735
#> alpha:batch4       0.4120  0.5282
#> alpha:batch5       0.4556  0.5751
#> alpha:batch6       0.3924  0.5132
#> alpha:batch7       0.1656  0.2778
#> alpha:batch8       0.1338  0.2569
#> alpha:batch9       0.0801  0.2147
#> alpha:temp         0.0018  0.0060
#> beta:(Intercept)  17.4703 69.7373
#> beta:temp         -0.1094  0.0241
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 18.36
#> beta: 1.391e+14
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 13 
#> Residual degrees of freedom: 19 
#> Log-likelihood: 97.26 
#> AIC: -168.5 
#> BIC: -149.5 
#> RMSE: 0.01297 
#> Efron's R2: 0.9849 
#> Mean Absolute Error: 0.01054 
#> 
#> Convergence status: Successful 
#> Iterations: 101 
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
#> alpha:(Intercept)  0.457512   0.681311   0.672    0.502    
#> alpha:gravity      0.001539   0.003902   0.394    0.693    
#> alpha:pressure     0.024644   0.013982   1.763    0.078 .  
#> alpha:temp10      -0.001364   0.002835  -0.481    0.630    
#> alpha:temp         0.005833   0.001004   5.809 6.27e-09 ***
#> beta:(Intercept)  -1.767062  12.495542  -0.141    0.888    
#> beta:temp10        0.059929   0.055884   1.072    0.284    
#> beta:temp          0.008334   0.015023   0.555    0.579    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                      2.5 %  97.5 %
#> alpha:(Intercept)  -0.8778  1.7929
#> alpha:gravity      -0.0061  0.0092
#> alpha:pressure     -0.0028  0.0520
#> alpha:temp10       -0.0069  0.0042
#> alpha:temp          0.0039  0.0078
#> beta:(Intercept)  -26.2579 22.7237
#> beta:temp10        -0.0496  0.1695
#> beta:temp          -0.0211  0.0378
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 9.935
#> beta: 88059380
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
#> Convergence status: Successful 
#> Iterations: 74 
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
#> Warning: Estimates at the boundary of the parameter space (lambda).
#>   Estimates and inference may be unreliable.
#> Warning: Weakly identified parameters (lambda): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.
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
#> -0.0209 -0.0044 -0.0003  0.0007  0.0076  0.0283 
#> 
#> Coefficients:
#>                      Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  -7.561e-01  3.364e-01  -2.247   0.0246 *  
#> alpha:batch1        1.453e-01  2.976e-01   0.488   0.6254    
#> alpha:batch2        4.775e-01  1.203e-01   3.971 7.16e-05 ***
#> alpha:batch3        6.899e-01  1.141e-01   6.048 1.47e-09 ***
#> alpha:batch4        1.343e-01  2.270e-01   0.592   0.5541    
#> alpha:batch5        5.027e-01  1.176e-01   4.274 1.92e-05 ***
#> alpha:batch6        1.396e-01  2.058e-01   0.678   0.4976    
#> alpha:batch7        1.244e-01  1.150e-01   1.082   0.2792    
#> alpha:batch8        2.008e-01  1.139e-01   1.764   0.0778 .  
#> alpha:batch9        8.948e-02  1.314e-01   0.681   0.4959    
#> alpha:temp          5.733e-03  2.133e-04  26.881  < 2e-16 ***
#> beta:(Intercept)    7.901e+00  1.667e+00   4.741 2.13e-06 ***
#> beta:temp           3.401e-03  2.711e-03   1.254   0.2097    
#> lambda:(Intercept)  1.004e+00  1.487e+00   0.675   0.4997    
#> lambda:batch1       1.344e+02  5.823e+01   2.308   0.0210 *  
#> lambda:batch2       4.177e+00  3.131e+00   1.334   0.1822    
#> lambda:batch3       1.241e+00  1.772e+00   0.701   0.4836    
#> lambda:batch4       2.327e+01  2.072e+01   1.123   0.2613    
#> lambda:batch5       8.065e-01  1.750e+00   0.461   0.6448    
#> lambda:batch6       2.069e+01  1.719e+01   1.203   0.2289    
#> lambda:batch7       3.848e+00  2.823e+00   1.363   0.1729    
#> lambda:batch8       7.231e-01  1.651e+00   0.438   0.6615    
#> lambda:batch9       1.810e+00  2.497e+00   0.725   0.4685    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                       2.5 %   97.5 %
#> alpha:(Intercept)   -1.4155  -0.0967
#> alpha:batch1        -0.4380   0.7286
#> alpha:batch2         0.2418   0.7132
#> alpha:batch3         0.4663   0.9134
#> alpha:batch4        -0.3106   0.5792
#> alpha:batch5         0.2721   0.7332
#> alpha:batch6        -0.2638   0.5429
#> alpha:batch7        -0.1009   0.3498
#> alpha:batch8        -0.0224   0.4240
#> alpha:batch9        -0.1681   0.3470
#> alpha:temp           0.0053   0.0062
#> beta:(Intercept)     4.6346  11.1672
#> beta:temp           -0.0019   0.0087
#> lambda:(Intercept)  -1.9107   3.9182
#> lambda:batch1       20.2892 248.5624
#> lambda:batch2       -1.9598  10.3144
#> lambda:batch3       -2.2317   4.7145
#> lambda:batch4      -17.3321  63.8703
#> lambda:batch5       -2.6226   4.2357
#> lambda:batch6      -13.0093  54.3855
#> lambda:batch7       -1.6856   9.3818
#> lambda:batch8       -2.5132   3.9593
#> lambda:batch9       -3.0835   6.7036
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 4.311
#> beta: 8577
#> gamma: 1
#> delta: 0
#> lambda: 8.189e+57
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 23 
#> Residual degrees of freedom: 9 
#> Log-likelihood: 117.3 
#> AIC: -188.7 
#> BIC: -155 
#> RMSE: 0.01132 
#> Efron's R2: 0.9885 
#> Mean Absolute Error: 0.00855 
#> 
#> Convergence status: Successful 
#> Iterations: 395 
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
#>         Resid. Df Resid. Dev Df Deviance Pr(>Chi)    
#> fit_kw   19.00000 -194.52289                         
#> fit_ekw   9.00000 -234.69675 10 40.17386  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Diagnostic plots
par(mfrow = c(2, 2))
plot(fit_kw)

par(mfrow = c(1, 1))
# }
```
