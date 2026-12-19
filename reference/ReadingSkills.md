# Dyslexia and IQ Predicting Reading Accuracy

Data for assessing the contribution of non-verbal IQ to children's
reading skills in dyslexic and non-dyslexic children. This is a classic
dataset demonstrating beta regression with interaction effects and
heteroscedasticity.

## Usage

``` r
ReadingSkills
```

## Format

A data frame with 44 observations on 4 variables:

- accuracy:

  numeric. Reading accuracy score with the maximum restricted to 0.99
  rather than 1, from 0.459 to 0.99.

- dyslexia:

  factor with levels `no` (control group) and `yes` (dyslexic group). Is
  the child dyslexic? Sum contrast coding is employed.

- iq:

  numeric. Non-verbal intelligence quotient transformed to z-scores.

- accuracy1:

  numeric. Unrestricted reading accuracy score with a maximum of 1 (13
  observations equal 1).

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
data were collected by Pammer and Kevan (2004).

## Details

The data were collected by Pammer and Kevan (2004) and employed by
Smithson and Verkuilen (2006) in their seminal beta regression paper.
The sample includes 19 dyslexic children and 25 controls recruited from
primary schools in the Australian Capital Territory. Children's ages
ranged from 8 years 5 months to 12 years 3 months.

Mean reading accuracy was 0.606 for dyslexic readers and 0.900 for
controls. The study investigates whether dyslexia contributes to reading
accuracy even when controlling for IQ (which is on average lower for
dyslexics).

**Transformation details:** The original reading accuracy score was
transformed by Smithson and Verkuilen (2006) to fit beta regression
requirements:

1.  First, the original accuracy was scaled using the minimal and
    maximal scores (a and b) that can be obtained in the test:
    `accuracy1 = (original - a)/(b - a)` (a and b values are not
    provided).

2.  Subsequently, `accuracy` was obtained from `accuracy1` by replacing
    all observations with a value of 1 with 0.99 to fit the open
    interval (0, 1).

The data clearly show asymmetry and heteroscedasticity (especially in
the control group), making beta regression more appropriate than
standard linear regression.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Grün, B., Kosmidis, I., and Zeileis, A. (2012). Extended Beta Regression
in R: Shaken, Stirred, Mixed, and Partitioned. *Journal of Statistical
Software*, **48**(11), 1–25.
[doi:10.18637/jss.v048.i11](https://doi.org/10.18637/jss.v048.i11)

Kosmidis, I., and Zeileis, A. (2026). Extended-Support Beta Regression
for \[0, 1\] Responses. *Journal of the Royal Statistical Society C*,
**75**(1), 139–157.
[doi:10.1093/jrsssc/qlaf039](https://doi.org/10.1093/jrsssc/qlaf039)

Pammer, K., and Kevan, A. (2004). *The Contribution of Visual
Sensitivity, Phonological Processing and Nonverbal IQ to Children's
Reading*. Unpublished manuscript, The Australian National University,
Canberra.

Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
*Psychological Methods*, **11**(1), 54–71.

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(ReadingSkills)

# Example 1: Standard Kumaraswamy with interaction and heteroscedasticity
# Mean: Dyslexia × IQ interaction (do groups differ in IQ effect?)
# Precision: Main effects (variability differs by group and IQ level)
fit_kw <- gkwreg(
  accuracy ~ dyslexia * iq |
    dyslexia + iq,
  data = ReadingSkills,
  family = "kw",
  control = gkw_control(method = "BFGS", maxit = 2000)
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = accuracy ~ dyslexia * iq | dyslexia + iq, data = ReadingSkills, 
#>     family = "kw", control = gkw_control(method = "BFGS", maxit = 2000))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2641 -0.0305  0.0092  0.0159  0.0600  0.2983 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)   1.7158     0.2387   7.188 6.58e-13 ***
#> alpha:dyslexia      0.8633     0.2522   3.423 0.000619 ***
#> alpha:iq            1.2728     0.2243   5.674 1.40e-08 ***
#> alpha:dyslexia:iq  -1.1789     0.1920  -6.142 8.17e-10 ***
#> beta:(Intercept)    2.8779     0.5252   5.479 4.27e-08 ***
#> beta:dyslexia       3.5546     0.5621   6.324 2.55e-10 ***
#> beta:iq             1.0898     0.3788   2.877 0.004015 ** 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.2479  2.1837
#> alpha:dyslexia     0.3690  1.3577
#> alpha:iq           0.8331  1.7125
#> alpha:dyslexia:iq -1.5551 -0.8027
#> beta:(Intercept)   1.8485  3.9073
#> beta:dyslexia      2.4529  4.6562
#> beta:iq            0.3474  1.8322
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 26.56
#> beta: 205.1
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 44 
#> Number of parameters: 7 
#> Residual degrees of freedom: 37 
#> Log-likelihood: 68.45 
#> AIC: -122.9 
#> BIC: -110.4 
#> RMSE: 0.1094 
#> Efron's R2: 0.6181 
#> Mean Absolute Error: 0.07529 
#> 
#> Convergence status: Successful 
#> 

# Interpretation:
# - Alpha (mean): Interaction shows dyslexic children benefit less from
#   higher IQ compared to controls
# - Beta (precision): Controls show more variable accuracy (higher precision)
#   IQ increases consistency of performance

# Example 2: Simpler model without interaction
fit_kw_simple <- gkwreg(
  accuracy ~ dyslexia + iq |
    dyslexia + iq,
  data = ReadingSkills,
  family = "kw",
  control = gkw_control(method = "BFGS", maxit = 2000)
)

# Test if interaction is significant
anova(fit_kw_simple, fit_kw)
#> Analysis of Deviance Table
#> 
#> Model 1: accuracy ~ dyslexia + iq | dyslexia + iq
#> Model 2: accuracy ~ dyslexia * iq | dyslexia + iq
#> 
#>               Resid. Df Resid. Dev Df Deviance   Pr(>Chi)    
#> fit_kw_simple  38.00000 -124.28762                           
#> fit_kw         37.00000 -136.89181  1 12.60419 0.00038488 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 3: Exponentiated Kumaraswamy for ceiling effects
# Reading accuracy often shows ceiling effects (many perfect/near-perfect scores)
# Lambda parameter can model this right-skewed asymmetry
fit_ekw <- gkwreg(
  accuracy ~ dyslexia * iq | # alpha
    dyslexia + iq | # beta
    dyslexia, # lambda: ceiling effect by group
  data = ReadingSkills,
  family = "ekw",
  control = gkw_control(method = "BFGS", maxit = 2000)
)
#> Warning: Optimizer did not converge: iteration limit reached without convergence.
#>   Estimates and inference may be unreliable.
#> Warning: Estimates at the boundary of the parameter space (beta).
#>   Estimates and inference may be unreliable.
#> Warning: Weakly identified parameters (beta): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.
summary(fit_ekw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: ekw 
#> 
#> Call:
#> gkwreg(formula = accuracy ~ dyslexia * iq | dyslexia + iq | dyslexia, 
#>     data = ReadingSkills, family = "ekw", control = gkw_control(method = "BFGS", 
#>         maxit = 2000))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2473 -0.0449  0.0010 -0.0002  0.0546  0.1687 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)   
#> alpha:(Intercept)    0.3690     3.3468   0.110  0.91221   
#> alpha:dyslexia       6.5592     3.3518   1.957  0.05036 . 
#> alpha:iq             2.1742     0.7926   2.743  0.00609 **
#> alpha:dyslexia:iq   -2.2684     0.7931  -2.860  0.00423 **
#> beta:(Intercept)   200.9810   406.2614   0.495  0.62081   
#> beta:dyslexia      201.3079   406.2610   0.496  0.62024   
#> beta:iq              0.5452     0.2530   2.155  0.03119 * 
#> lambda:(Intercept)   0.3373     2.8468   0.118  0.90568   
#> lambda:dyslexia     -5.3346     2.8521  -1.870  0.06143 . 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                        2.5 %   97.5 %
#> alpha:(Intercept)    -6.1906   6.9286
#> alpha:dyslexia       -0.0102  13.1285
#> alpha:iq              0.6207   3.7277
#> alpha:dyslexia:iq    -3.8228  -0.7139
#> beta:(Intercept)   -595.2767 997.2386
#> beta:dyslexia      -594.9491 997.5649
#> beta:iq               0.0493   1.0411
#> lambda:(Intercept)   -5.2424   5.9170
#> lambda:dyslexia     -10.9246   0.2554
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 470.5
#> beta: 1.731e+174
#> gamma: 1
#> delta: 0
#> lambda: 165.1
#> 
#> Model fit statistics:
#> Number of observations: 44 
#> Number of parameters: 9 
#> Residual degrees of freedom: 35 
#> Log-likelihood: 71.61 
#> AIC: -125.2 
#> BIC: -109.2 
#> RMSE: 0.09262 
#> Efron's R2: 0.726 
#> Mean Absolute Error: 0.07056 
#> 
#> Convergence status: Failed 
#> 

# Interpretation:
# - Lambda varies by dyslexia status: Controls have stronger ceiling effect
#   (more compression at high accuracy) than dyslexic children

# Test if ceiling effect modeling improves fit
anova(fit_kw, fit_ekw)
#> Analysis of Deviance Table
#> 
#> Model 1: accuracy ~ dyslexia * iq | dyslexia + iq
#> Model 2: accuracy ~ dyslexia * iq | dyslexia + iq | dyslexia
#> 
#>         Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#> fit_kw   37.00000 -136.89181                       
#> fit_ekw  35.00000 -143.22416  2  6.33235 0.042165 *
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 4: McDonald distribution alternative
# Provides different parameterization for extreme values
fit_mc <- gkwreg(
  accuracy ~ dyslexia * iq | # gamma
    dyslexia + iq | # delta
    dyslexia * iq, # lambda: interaction affects tails
  data = ReadingSkills,
  family = "mc",
  control = gkw_control(method = "BFGS", maxit = 2000)
)
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (gamma, delta, lambda).
#>   Estimates and inference may be unreliable.
summary(fit_mc)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: mc 
#> 
#> Call:
#> gkwreg(formula = accuracy ~ dyslexia * iq | dyslexia + iq | dyslexia * 
#>     iq, data = ReadingSkills, family = "mc", control = gkw_control(method = "BFGS", 
#>     maxit = 2000))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2752 -0.0411  0.0119  0.0063  0.0572  0.3105 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)
#> gamma:(Intercept)     7.513        NaN     NaN      NaN
#> gamma:dyslexia      -11.379        NaN     NaN      NaN
#> gamma:iq              7.326        NaN     NaN      NaN
#> gamma:dyslexia:iq    -6.514        NaN     NaN      NaN
#> delta:(Intercept)   105.679        NaN     NaN      NaN
#> delta:dyslexia      129.309        NaN     NaN      NaN
#> delta:iq              7.531        NaN     NaN      NaN
#> lambda:(Intercept)   -5.382        NaN     NaN      NaN
#> lambda:dyslexia      11.715        NaN     NaN      NaN
#> lambda:iq            -6.449        NaN     NaN      NaN
#> lambda:dyslexia:iq    6.250        NaN     NaN      NaN
#> 
#> Confidence intervals (95%):
#>                    2.5 % 97.5 %
#> gamma:(Intercept)    NaN    NaN
#> gamma:dyslexia       NaN    NaN
#> gamma:iq             NaN    NaN
#> gamma:dyslexia:iq    NaN    NaN
#> delta:(Intercept)    NaN    NaN
#> delta:dyslexia       NaN    NaN
#> delta:iq             NaN    NaN
#> lambda:(Intercept)   NaN    NaN
#> lambda:dyslexia      NaN    NaN
#> lambda:iq            NaN    NaN
#> lambda:dyslexia:iq   NaN    NaN
#> 
#> Link functions:
#> gamma: log
#> delta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 8.179e+17
#> delta: 2.63e+104
#> lambda: 280.3
#> 
#> Model fit statistics:
#> Number of observations: 44 
#> Number of parameters: 11 
#> Residual degrees of freedom: 33 
#> Log-likelihood: 66.5 
#> AIC: -111 
#> BIC: -91.37 
#> RMSE: 0.1052 
#> Efron's R2: 0.6466 
#> Mean Absolute Error: 0.0743 
#> 
#> Convergence status: Successful 
#> 

# Compare 3-parameter models
AIC(fit_ekw, fit_mc)
#>         df       AIC
#> fit_ekw  9 -125.2242
#> fit_mc  11 -110.9996
# }
```
