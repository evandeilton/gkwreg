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
#> -0.2485 -0.0465  0.0011  0.0006  0.0543  0.1717 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)   -0.7285     2.4985  -0.292  0.77062    
#> alpha:dyslexia       4.3913     2.5007   1.756  0.07908 .  
#> alpha:iq             2.0542     0.6519   3.151  0.00163 ** 
#> alpha:dyslexia:iq   -2.1329     0.6645  -3.210  0.00133 ** 
#> beta:(Intercept)     7.9539     0.9580   8.303  < 2e-16 ***
#> beta:dyslexia        8.3034     0.9553   8.692  < 2e-16 ***
#> beta:iq              0.5899     0.2528   2.334  0.01961 *  
#> lambda:(Intercept)   1.5853     2.0824   0.761  0.44649    
#> lambda:dyslexia     -3.2011     2.0992  -1.525  0.12729    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                      2.5 %  97.5 %
#> alpha:(Intercept)  -5.6255  4.1685
#> alpha:dyslexia     -0.5099  9.2925
#> alpha:iq            0.7765  3.3318
#> alpha:dyslexia:iq  -3.4352 -0.8306
#> beta:(Intercept)    6.0762  9.8315
#> beta:dyslexia       6.4310 10.1758
#> beta:iq             0.0945  1.0853
#> lambda:(Intercept) -2.4961  5.6666
#> lambda:dyslexia    -7.3156  0.9133
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 18.7
#> beta: 3823235
#> gamma: 1
#> delta: 0
#> lambda: 68.19
#> 
#> Model fit statistics:
#> Number of observations: 44 
#> Number of parameters: 9 
#> Residual degrees of freedom: 35 
#> Log-likelihood: 70.7 
#> AIC: -123.4 
#> BIC: -107.3 
#> RMSE: 0.09306 
#> Efron's R2: 0.7235 
#> Mean Absolute Error: 0.07097 
#> 
#> Convergence status: Successful 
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
#> fit_ekw  35.00000 -141.39546  2  4.50364  0.10521  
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
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#> -0.2752 -0.0395  0.0105  0.0058  0.0645  0.3104 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)
#> gamma:(Intercept)    4.4196        NaN     NaN      NaN
#> gamma:dyslexia       4.5031        NaN     NaN      NaN
#> gamma:iq             0.7856        NaN     NaN      NaN
#> gamma:dyslexia:iq   -0.7875        NaN     NaN      NaN
#> delta:(Intercept)   -1.2935   262.0690  -0.005    0.996
#> delta:dyslexia      14.8748   252.2458   0.059    0.953
#> delta:iq            -0.2410   126.6271  -0.002    0.998
#> lambda:(Intercept)  -1.9977        NaN     NaN      NaN
#> lambda:dyslexia     -3.8756        NaN     NaN      NaN
#> lambda:iq           -0.2371        NaN     NaN      NaN
#> lambda:dyslexia:iq   0.1952        NaN     NaN      NaN
#> 
#> Confidence intervals (95%):
#>                        2.5 %   97.5 %
#> gamma:(Intercept)        NaN      NaN
#> gamma:dyslexia           NaN      NaN
#> gamma:iq                 NaN      NaN
#> gamma:dyslexia:iq        NaN      NaN
#> delta:(Intercept)  -514.9392 512.3523
#> delta:dyslexia     -479.5179 509.2675
#> delta:iq           -248.4256 247.9435
#> lambda:(Intercept)       NaN      NaN
#> lambda:dyslexia          NaN      NaN
#> lambda:iq                NaN      NaN
#> lambda:dyslexia:iq       NaN      NaN
#> 
#> Link functions:
#> gamma: log
#> delta: logit
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 3245
#> delta: 4.318
#> lambda: 3.183
#> 
#> Model fit statistics:
#> Number of observations: 44 
#> Number of parameters: 11 
#> Residual degrees of freedom: 33 
#> Log-likelihood: 60.78 
#> AIC: -99.55 
#> BIC: -79.93 
#> RMSE: 0.1052 
#> Efron's R2: 0.6464 
#> Mean Absolute Error: 0.07453 
#> 
#> Convergence status: Successful 
#> 

# Compare 3-parameter models
AIC(fit_ekw, fit_mc)
#>         df        AIC
#> fit_ekw  9 -123.39546
#> fit_mc  11  -99.55152
# }
```
