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
#> alpha:(Intercept)      0.70572    0.13722   5.143  2.7e-07 ***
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
#> gamma:(Intercept)        8.0964   514.8171   0.016    0.987
#> gamma:verdict            3.0480   460.9871   0.007    0.995
#> gamma:conflict           0.3834   411.7253   0.001    0.999
#> gamma:verdict:conflict   0.3374     0.2112   1.597    0.110
#> delta:(Intercept)       -9.9484   148.8653  -0.067    0.947
#> delta:verdict           -6.4371   148.8648  -0.043    0.966
#> delta:conflict           0.2842   153.2970   0.002    0.999
#> delta:verdict:conflict   0.3744   153.2966   0.002    0.998
#> lambda:(Intercept)      -7.0993   514.7275  -0.014    0.989
#> lambda:verdict          -3.2521   460.9325  -0.007    0.994
#> lambda:conflict         -0.1755   411.5574   0.000    1.000
#> 
#> Confidence intervals (95%):
#>                             2.5 %    97.5 %
#> gamma:(Intercept)      -1000.9267 1017.1194
#> gamma:verdict           -900.4700  906.5660
#> gamma:conflict          -806.5834  807.3501
#> gamma:verdict:conflict    -0.0766    0.7513
#> delta:(Intercept)       -301.7191  281.8223
#> delta:verdict           -298.2067  285.3325
#> delta:conflict          -300.1725  300.7408
#> delta:verdict:conflict  -300.0815  300.8303
#> lambda:(Intercept)     -1015.9466 1001.7480
#> lambda:verdict          -906.6632  900.1590
#> lambda:conflict         -806.8131  806.4621
#> 
#> Link functions:
#> gamma: log
#> delta: logit
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 45086
#> delta: 0.1455
#> lambda: 0.01085
#> 
#> Model fit statistics:
#> Number of observations: 104 
#> Number of parameters: 11 
#> Residual degrees of freedom: 93 
#> Log-likelihood: 35.43 
#> AIC: -48.87 
#> BIC: -19.78 
#> RMSE: 0.2123 
#> Efron's R2: -0.006405 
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
#> -0.6428 -0.1153  0.0098 -0.0048  0.1535  0.3472 
#> 
#> Coefficients:
#>                        Estimate Std. Error z value Pr(>|z|)   
#> alpha:(Intercept)        0.9472     0.9284   1.020  0.30764   
#> alpha:verdict           -0.3585     0.2235  -1.604  0.10873   
#> alpha:conflict           2.4351     0.9284   2.623  0.00872 **
#> alpha:verdict:conflict   0.6209     0.2233   2.780  0.00544 **
#> beta:(Intercept)        -0.3802     0.2118  -1.795  0.07267 . 
#> beta:verdict            -0.3287     0.1332  -2.467  0.01361 * 
#> beta:conflict           -0.3220     0.2119  -1.520  0.12858   
#> lambda:(Intercept)      -0.1440     0.9229  -0.156  0.87605   
#> lambda:conflict         -2.1822     0.9228  -2.365  0.01804 * 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                          2.5 %  97.5 %
#> alpha:(Intercept)      -0.8725  2.7668
#> alpha:verdict          -0.7966  0.0796
#> alpha:conflict          0.6154  4.2548
#> alpha:verdict:conflict  0.1832  1.0587
#> beta:(Intercept)       -0.7955  0.0350
#> beta:verdict           -0.5899 -0.0676
#> beta:conflict          -0.7373  0.0933
#> lambda:(Intercept)     -1.9528  1.6649
#> lambda:conflict        -3.9908 -0.3735
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 15.77
#> beta: 0.7556
#> gamma: 1
#> delta: 0
#> lambda: 3.814
#> 
#> Model fit statistics:
#> Number of observations: 104 
#> Number of parameters: 9 
#> Residual degrees of freedom: 95 
#> Log-likelihood: 41.02 
#> AIC: -64.03 
#> BIC: -40.24 
#> RMSE: 0.2066 
#> Efron's R2: 0.04701 
#> Mean Absolute Error: 0.1616 
#> 
#> Convergence status: Successful 
#> 

# Compare 3-parameter models
AIC(fit_ekw, fit_mc)
#>         df       AIC
#> fit_ekw  9 -64.03457
#> fit_mc  11 -48.86695
# }
```
