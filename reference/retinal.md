# Decay of intraocular gas after retinal surgery

Repeated measurements of the proportion of intraocular gas
(perfluoropropane, C3F8) remaining in the eyes of 31 patients after
vitrectomy. The gas was injected at one of three concentrations, and the
volume left was measured at follow-up visits over about three months.

## Usage

``` r
retinal
```

## Format

A data frame with 181 observations on 6 variables:

- Gas:

  numeric. Volume of gas left, as a proportion of the injected volume,
  from 0.001 to 0.999.

- Time:

  integer. Days after the injection, from 1 to 78.

- LogT:

  numeric. `log(Time)`.

- LogT2:

  numeric. `log(Time)^2`.

- Level:

  numeric. Gas concentration: -1 for 15 percent, 0 for 20 percent and 1
  for 25 percent; constant within patient.

- ID:

  factor with levels `1` to `31`. Patient, with 3 to 15 measurements
  each.

## Source

Meyers et al. (1992). The data frame is a copy of `retinal` in package
simplexreg (Zhang, Qiu and Shi, 2016), which is distributed under GPL-2.

## Details

The measurements of one patient are not independent;
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
treats all observations as independent. See
[`estfun.gkwreg`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md)
for standard errors clustered by patient.

## References

Meyers, S.M., Ambler, J.S., Tan, M., Werner, J.C., and Huang, S.S.
(1992). Variation of Perfluoropropane Disappearance After Vitrectomy.
*Retina*, **12**(4), 359–363.
[doi:10.1097/00006982-199212040-00012](https://doi.org/10.1097/00006982-199212040-00012)

Song, P.X.-K., and Tan, M. (2000). Marginal Models for Longitudinal
Continuous Proportional Data. *Biometrics*, **56**(2), 496–502.
[doi:10.1111/j.0006-341x.2000.00496.x](https://doi.org/10.1111/j.0006-341x.2000.00496.x)

Song, P.X.-K., Qiu, Z., and Tan, M. (2004). Modelling Heterogeneous
Dispersion in Marginal Models for Longitudinal Proportional Data.
*Biometrical Journal*, **46**(5), 540–553.
[doi:10.1002/bimj.200110052](https://doi.org/10.1002/bimj.200110052)

Zhang, P., Qiu, Z., and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## Examples

``` r
data(retinal)

# Quadratic trend in log time and concentration level
fit <- gkwreg(Gas ~ LogT + LogT2 + Level | LogT,
  data = retinal, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = Gas ~ LogT + LogT2 + Level | LogT, data = retinal, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.5258 -0.1208  0.0211 -0.0069  0.1109  0.5306 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.90411    0.34555   2.616  0.00889 ** 
#> alpha:LogT         0.40707    0.29830   1.365  0.17237    
#> alpha:LogT2       -0.19411    0.05994  -3.238  0.00120 ** 
#> alpha:Level        0.33966    0.10459   3.248  0.00116 ** 
#> beta:(Intercept)  -1.23189    0.17571  -7.011 2.36e-12 ***
#> beta:LogT          0.51366    0.08015   6.409 1.47e-10 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.2268  1.5814
#> alpha:LogT        -0.1776  0.9917
#> alpha:LogT2       -0.3116 -0.0766
#> alpha:Level        0.1347  0.5446
#> beta:(Intercept)  -1.5763 -0.8875
#> beta:LogT          0.3566  0.6708
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 2.2
#> beta: 1.048
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 181 
#> Number of parameters: 6 
#> Residual degrees of freedom: 175 
#> Log-likelihood: 125.1 
#> AIC: -238.1 
#> BIC: -219 
#> RMSE: 0.206 
#> Efron's R2: 0.5589 
#> Mean Absolute Error: 0.157 
#> 
#> Convergence status: Successful 
#> Iterations: 27 
#> 
```
