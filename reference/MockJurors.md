# Confidence of Mock Jurors in Their Verdicts

Data from a study examining factors that influence mock juror confidence
in verdicts for criminal trials. The experiment manipulates verdict
options (two-option vs. three-option) and presence of conflicting
testimonial evidence.

## Usage

``` r
MockJurors
```

## Format

A data frame with 104 observations on 3 variables:

- verdict:

  factor with levels `two-option` and `three-option`, indicating whether
  a two-option verdict (guilty vs. acquittal) or a three-option verdict
  (with the Scottish 'not proven' alternative) was requested. Sum
  contrast coding is employed.

- conflict:

  factor with levels `no` and `yes`. Is there conflicting testimonial
  evidence? Sum contrast coding is employed.

- confidence:

  numeric. Juror confidence in their verdict, scaled to the open unit
  interval (0, 1), from 0.005 to 0.995. Original scale was 0-100.

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
data were collected by Deady (2004) and analyzed by Smithson and
Verkuilen (2006).

## Details

The data were collected by Deady (2004) among first-year psychology
students at Australian National University. The experiment examined how
the availability of a third verdict option ('not proven') and
conflicting evidence affect juror confidence.

Smithson and Verkuilen (2006) employed the data, scaling the original
confidence (on a scale 0-100) to the open unit interval using the
transformation: `((original_confidence/100) * 103 - 0.5) / 104`.

**Important note:** The original coding of `conflict` in the data
provided from Smithson's homepage is -1/1 which Smithson and Verkuilen
(2006) describe to mean no/yes. However, all their results (sample
statistics, histograms, etc.) suggest that it actually means yes/no,
which was employed in the corrected `MockJurors` dataset.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Deady, S. (2004). *The Psychological Third Verdict: 'Not Proven' or 'Not
Willing to Make a Decision'?* Unpublished honors thesis, The Australian
National University, Canberra.

Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
*Psychological Methods*, **11**(1), 54–71.

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(MockJurors)

# Example 1: Main effects model with heteroscedasticity
# Confidence depends on verdict options and conflicting evidence
# Variability may also depend on these factors
fit_kw <- gkwreg(
  confidence ~ verdict + conflict |
    verdict * conflict,
  data = MockJurors,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = confidence ~ verdict + conflict | verdict * 
#>     conflict, data = MockJurors, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.6486 -0.1145  0.0517  0.0152  0.1825  0.3414 
#> 
#> Coefficients:
#>                       Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)      0.70572    0.13722   5.143 2.71e-07 ***
#> alpha:verdict         -0.31539    0.15835  -1.992  0.04640 *  
#> alpha:conflict         0.21806    0.15492   1.408  0.15926    
#> beta:(Intercept)      -0.14784    0.12674  -1.167  0.24339    
#> beta:verdict          -0.35401    0.13337  -2.654  0.00794 ** 
#> beta:conflict          0.10938    0.13351   0.819  0.41263    
#> beta:verdict:conflict -0.12933    0.09992  -1.294  0.19556    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                         2.5 %  97.5 %
#> alpha:(Intercept)      0.4368  0.9747
#> alpha:verdict         -0.6258 -0.0050
#> alpha:conflict        -0.0856  0.5217
#> beta:(Intercept)      -0.3962  0.1006
#> beta:verdict          -0.6154 -0.0926
#> beta:conflict         -0.1523  0.3711
#> beta:verdict:conflict -0.3252  0.0665
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 2.184
#> beta: 0.9346
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 104 
#> Number of parameters: 7 
#> Residual degrees of freedom: 97 
#> Log-likelihood: 35.56 
#> AIC: -57.12 
#> BIC: -38.61 
#> RMSE: 0.2084 
#> Efron's R2: 0.03034 
#> Mean Absolute Error: 0.1658 
#> 
#> Convergence status: Successful 
#> Iterations: 23 
#> 

# Interpretation:
# - Alpha (mean): Additive effects of verdict type and conflict
#   Three-option verdicts may reduce confidence
#   Conflicting evidence reduces confidence
# - Beta (precision): Interaction suggests confidence variability
#   depends on combination of verdict options and evidence type

# Example 2: Full interaction in mean model
fit_kw_interact <- gkwreg(
  confidence ~ verdict * conflict |
    verdict * conflict,
  data = MockJurors,
  family = "kw"
)
summary(fit_kw_interact)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = confidence ~ verdict * conflict | verdict * 
#>     conflict, data = MockJurors, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.6080 -0.1026  0.0132  0.0075  0.1654  0.3820 
#> 
#> Coefficients:
#>                        Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)       0.78603    0.13396   5.868 4.42e-09 ***
#> alpha:verdict          -0.31171    0.13396  -2.327  0.01997 *  
#> alpha:conflict          0.30524    0.13396   2.279  0.02269 *  
#> alpha:verdict:conflict  0.41032    0.13396   3.063  0.00219 ** 
#> beta:(Intercept)       -0.09853    0.12599  -0.782  0.43417    
#> beta:verdict           -0.34600    0.12599  -2.746  0.00603 ** 
#> beta:conflict           0.11004    0.12599   0.873  0.38246    
#> beta:verdict:conflict   0.10701    0.12599   0.849  0.39570    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                          2.5 %  97.5 %
#> alpha:(Intercept)       0.5235  1.0486
#> alpha:verdict          -0.5743 -0.0491
#> alpha:conflict          0.0427  0.5678
#> alpha:verdict:conflict  0.1478  0.6729
#> beta:(Intercept)       -0.3455  0.1484
#> beta:verdict           -0.5929 -0.0991
#> beta:conflict          -0.1369  0.3570
#> beta:verdict:conflict  -0.1399  0.3539
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 2.549
#> beta: 0.9712
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 104 
#> Number of parameters: 8 
#> Residual degrees of freedom: 96 
#> Log-likelihood: 40.12 
#> AIC: -64.24 
#> BIC: -43.09 
#> RMSE: 0.2078 
#> Efron's R2: 0.0359 
#> Mean Absolute Error: 0.1631 
#> 
#> Convergence status: Successful 
#> Iterations: 24 
#> 

# Interpretation:
# - Full interaction: Third verdict option may have different effects
#   depending on whether evidence is conflicting

# Test interaction significance
anova(fit_kw, fit_kw_interact)
#> Analysis of Deviance Table
#> 
#> Model 1: confidence ~ verdict + conflict | verdict * conflict
#> Model 2: confidence ~ verdict * conflict | verdict * conflict
#> 
#>                 Resid. Df Resid. Dev Df Deviance  Pr(>Chi)   
#> fit_kw           97.00000  -71.12225                         
#> fit_kw_interact  96.00000  -80.24264  1  9.12039 0.0025278 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 3: McDonald distribution for extreme confidence patterns
# Jurors may show very high confidence (ceiling effects) or very low
# confidence depending on conditions
fit_mc <- gkwreg(
  confidence ~ verdict * conflict | # gamma: full interaction
    verdict * conflict | # delta: full interaction
    verdict + conflict, # lambda: additive extremity effects
  data = MockJurors,
  family = "mc",
  control = gkw_control(
    method = "BFGS",
    maxit = 1500,
    reltol = 1e-8
  )
)
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (delta).
#>   Estimates and inference may be unreliable.
summary(fit_mc)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: mc 
#> 
#> Call:
#> gkwreg(formula = confidence ~ verdict * conflict | verdict * 
#>     conflict | verdict + conflict, data = MockJurors, family = "mc", 
#>     control = gkw_control(method = "BFGS", maxit = 1500, reltol = 1e-08))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.5566 -0.0942  0.0374  0.0213  0.1864  0.4334 
#> 
#> Coefficients:
#>                        Estimate Std. Error z value Pr(>|z|)
#> gamma:(Intercept)        2.5012         NA      NA       NA
#> gamma:verdict           -3.3934         NA      NA       NA
#> gamma:conflict          -1.9388         NA      NA       NA
#> gamma:verdict:conflict   0.3383         NA      NA       NA
#> delta:(Intercept)      -10.2538         NA      NA       NA
#> delta:verdict           -9.0155         NA      NA       NA
#> delta:conflict          -1.7695         NA      NA       NA
#> delta:verdict:conflict  -1.6821         NA      NA       NA
#> lambda:(Intercept)      -1.5046         NA      NA       NA
#> lambda:verdict           3.1897         NA      NA       NA
#> lambda:conflict          2.1457         NA      NA       NA
#> 
#> Confidence intervals (95%):
#>                        2.5 % 97.5 %
#> gamma:(Intercept)         NA     NA
#> gamma:verdict             NA     NA
#> gamma:conflict            NA     NA
#> gamma:verdict:conflict    NA     NA
#> delta:(Intercept)         NA     NA
#> delta:verdict             NA     NA
#> delta:conflict            NA     NA
#> delta:verdict:conflict    NA     NA
#> lambda:(Intercept)        NA     NA
#> lambda:verdict            NA     NA
#> lambda:conflict           NA     NA
#> 
#> Link functions:
#> gamma: log
#> delta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 894.7
#> delta: 0.1455
#> lambda: 12.14
#> 
#> Model fit statistics:
#> Number of observations: 104 
#> Number of parameters: 11 
#> Residual degrees of freedom: 93 
#> Log-likelihood: 35.43 
#> AIC: -48.87 
#> BIC: -19.78 
#> RMSE: 0.2123 
#> Efron's R2: -0.006408 
#> Mean Absolute Error: 0.1682 
#> 
#> Convergence status: Successful 
#> 

# Interpretation:
# - Lambda: Models asymmetry and extreme confidence
#   Some conditions produce more polarized confidence (very high or very low)

# Example 4: Exponentiated Kumaraswamy alternative
fit_ekw <- gkwreg(
  confidence ~ verdict * conflict | # alpha
    verdict + conflict | # beta
    conflict, # lambda: conflict affects extremity
  data = MockJurors,
  family = "ekw",
  control = gkw_control(
    method = "BFGS",
    maxit = 1500
  )
)
#> Warning: Estimates at the boundary of the parameter space (alpha, beta, lambda).
#>   Estimates and inference may be unreliable.
#> Warning: Weakly identified parameters (alpha, beta, lambda): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.
summary(fit_ekw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: ekw 
#> 
#> Call:
#> gkwreg(formula = confidence ~ verdict * conflict | verdict + 
#>     conflict | conflict, data = MockJurors, family = "ekw", control = gkw_control(method = "BFGS", 
#>     maxit = 1500))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.6391 -0.1083  0.0119  0.0003  0.1583  0.3509 
#> 
#> Coefficients:
#>                         Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)        -5.4838   610.8979  -0.009 0.992838    
#> alpha:verdict            -4.0855   218.1144  -0.019 0.985056    
#> alpha:conflict           16.7405   610.8979   0.027 0.978138    
#> alpha:verdict:conflict    4.3245   218.1144   0.020 0.984182    
#> beta:(Intercept)        149.7781  1023.4118   0.146 0.883644    
#> beta:verdict             -0.3735     0.1127  -3.313 0.000924 ***
#> beta:conflict           149.8399  1023.4118   0.146 0.883596    
#> lambda:(Intercept)        5.0268   536.4155   0.009 0.992523    
#> lambda:conflict         -15.1843   536.4155  -0.028 0.977417    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                             2.5 %    97.5 %
#> alpha:(Intercept)      -1202.8217 1191.8541
#> alpha:verdict           -431.5820  423.4109
#> alpha:conflict         -1180.5974 1214.0785
#> alpha:verdict:conflict  -423.1720  431.8209
#> beta:(Intercept)       -1856.0723 2155.6284
#> beta:verdict              -0.5945   -0.1525
#> beta:conflict          -1856.0104 2155.6902
#> lambda:(Intercept)     -1046.3283 1056.3819
#> lambda:conflict        -1066.5394 1036.1708
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 40754
#> beta: 7.184e+129
#> gamma: 1
#> delta: 0
#> lambda: 293827538
#> 
#> Model fit statistics:
#> Number of observations: 104 
#> Number of parameters: 9 
#> Residual degrees of freedom: 95 
#> Log-likelihood: 42 
#> AIC: -66 
#> BIC: -42.2 
#> RMSE: 0.2065 
#> Efron's R2: 0.04783 
#> Mean Absolute Error: 0.1621 
#> 
#> Convergence status: Successful 
#> 

# Compare 3-parameter models
AIC(fit_ekw, fit_mc)
#>         df       AIC
#> fit_ekw  9 -65.99951
#> fit_mc  11 -48.86700
# }
```
