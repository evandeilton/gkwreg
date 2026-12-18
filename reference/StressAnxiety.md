# Dependency of Anxiety on Stress

Data from a study examining the relationship between stress and anxiety
levels among nonclinical women in Townsville, Queensland, Australia.

## Usage

``` r
StressAnxiety
```

## Format

A data frame with 166 observations on 2 variables:

- stress:

  numeric. Stress score transformed to the open unit interval (0, 1),
  from 0.01 to 0.85. Original scale ranged from 0 to 42 on the
  Depression Anxiety Stress Scales (DASS).

- anxiety:

  numeric. Anxiety score transformed to the open unit interval (0, 1),
  from 0.01 to 0.69. Original scale ranged from 0 to 42 on the DASS.

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
original source is the supplements of Smithson and Verkuilen (2006).

## Details

Both stress and anxiety were assessed using the Depression Anxiety
Stress Scales (DASS), ranging from 0 to 42. Smithson and Verkuilen
(2006) transformed these scores to the open unit interval (without
providing specific details about the transformation method).

The dataset is particularly interesting for demonstrating
heteroscedastic relationships: not only does mean anxiety increase with
stress, but the variability in anxiety also changes systematically with
stress levels. This makes it an ideal case for beta regression with
variable dispersion.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
*Psychological Methods*, **11**(1), 54–71.

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(StressAnxiety)

# Example 1: Basic heteroscedastic relationship
# Mean anxiety increases with stress
# Variability in anxiety also changes with stress
fit_kw <- gkwreg(
  anxiety ~ stress |
    stress,
  data = StressAnxiety,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = anxiety ~ stress | stress, data = StressAnxiety, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2942 -0.0394 -0.0152  0.0012  0.0232  0.2738 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept) -0.15577    0.09639  -1.616    0.106    
#> alpha:stress       0.53170    0.33774   1.574    0.115    
#> beta:(Intercept)   3.67041    0.30158  12.171  < 2e-16 ***
#> beta:stress       -3.96202    0.81439  -4.865 1.14e-06 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept) -0.3447  0.0331
#> alpha:stress      -0.1303  1.1937
#> beta:(Intercept)   3.0793  4.2615
#> beta:stress       -5.5582 -2.3658
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 0.9902
#> beta: 17.4
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 166 
#> Number of parameters: 4 
#> Residual degrees of freedom: 162 
#> Log-likelihood: 305.5 
#> AIC: -602.9 
#> BIC: -590.5 
#> RMSE: 0.08686 
#> Efron's R2: 0.5677 
#> Mean Absolute Error: 0.0587 
#> 
#> Convergence status: Successful 
#> Iterations: 15 
#> 

# Interpretation:
# - Alpha: Positive relationship between stress and mean anxiety
# - Beta: Precision changes with stress level
#   (anxiety becomes more/less variable at different stress levels)

# Compare to homoscedastic model
fit_kw_homo <- gkwreg(anxiety ~ stress,
  data = StressAnxiety, family = "kw"
)
anova(fit_kw_homo, fit_kw)
#> Analysis of Deviance Table
#> 
#> Model 1: anxiety ~ stress
#> Model 2: anxiety ~ stress | stress
#> 
#>             Resid. Df Resid. Dev Df Deviance Pr(>Chi)    
#> fit_kw_homo 163.00000 -588.89928                         
#> fit_kw      162.00000 -610.94842  1 22.04913  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 2: Nonlinear stress effects via polynomial
# Stress-anxiety relationship often shows threshold or saturation effects
fit_kw_poly <- gkwreg(
  anxiety ~ poly(stress, 2) | # quadratic mean
    poly(stress, 2), # quadratic precision
  data = StressAnxiety,
  family = "kw"
)
summary(fit_kw_poly)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = anxiety ~ poly(stress, 2) | poly(stress, 2), 
#>     data = StressAnxiety, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3104 -0.0498 -0.0116 -0.0028  0.0228  0.2447 
#> 
#> Coefficients:
#>                        Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)       0.01688    0.06512   0.259 0.795421    
#> alpha:poly(stress, 2)1  2.43561    1.01838   2.392 0.016773 *  
#> alpha:poly(stress, 2)2  2.86214    1.04521   2.738 0.006175 ** 
#> beta:(Intercept)        2.72013    0.17477  15.564  < 2e-16 ***
#> beta:poly(stress, 2)1  -9.58525    2.55839  -3.747 0.000179 ***
#> beta:poly(stress, 2)2   7.09934    2.66534   2.664 0.007731 ** 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                           2.5 %  97.5 %
#> alpha:(Intercept)       -0.1107  0.1445
#> alpha:poly(stress, 2)1   0.4396  4.4316
#> alpha:poly(stress, 2)2   0.8136  4.9107
#> beta:(Intercept)         2.3776  3.0627
#> beta:poly(stress, 2)1  -14.5996 -4.5709
#> beta:poly(stress, 2)2    1.8754 12.3233
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.082
#> beta: 24.18
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 166 
#> Number of parameters: 6 
#> Residual degrees of freedom: 160 
#> Log-likelihood: 309.9 
#> AIC: -607.9 
#> BIC: -589.2 
#> RMSE: 0.08802 
#> Efron's R2: 0.5561 
#> Mean Absolute Error: 0.06071 
#> 
#> Convergence status: Successful 
#> Iterations: 22 
#> 

# Interpretation:
# - Quadratic terms allow for:
#   * Threshold effects (anxiety accelerates at high stress)
#   * Saturation effects (anxiety plateaus at extreme stress)

# Test nonlinearity
anova(fit_kw, fit_kw_poly)
#> Analysis of Deviance Table
#> 
#> Model 1: anxiety ~ stress | stress
#> Model 2: anxiety ~ poly(stress, 2) | poly(stress, 2)
#> 
#>             Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#> fit_kw      162.00000 -610.94842                       
#> fit_kw_poly 160.00000 -619.88378  2  8.93537 0.011474 *
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 3: Exponentiated Kumaraswamy for extreme anxiety patterns
# Some individuals may show very extreme anxiety responses to stress
fit_ekw <- gkwreg(
  anxiety ~ poly(stress, 2) | # alpha: quadratic mean
    poly(stress, 2) | # beta: quadratic precision
    stress, # lambda: linear tail effect
  data = StressAnxiety,
  family = "ekw"
)
summary(fit_ekw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: ekw 
#> 
#> Call:
#> gkwreg(formula = anxiety ~ poly(stress, 2) | poly(stress, 2) | 
#>     stress, data = StressAnxiety, family = "ekw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.1975 -0.0324 -0.0052  0.0110  0.0310  0.2989 
#> 
#> Coefficients:
#>                        Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)       -1.9131     0.5099  -3.752 0.000175 ***
#> alpha:poly(stress, 2)1   5.4715     1.7202   3.181 0.001469 ** 
#> alpha:poly(stress, 2)2   8.3270     1.2080   6.893 5.44e-12 ***
#> beta:(Intercept)         1.6776     0.1531  10.959  < 2e-16 ***
#> beta:poly(stress, 2)1   -5.0757     0.9541  -5.320 1.04e-07 ***
#> beta:poly(stress, 2)2    5.2648     1.5497   3.397 0.000680 ***
#> lambda:(Intercept)       7.7645     2.1292   3.647 0.000266 ***
#> lambda:stress          -10.1991     2.7853  -3.662 0.000250 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                           2.5 %  97.5 %
#> alpha:(Intercept)       -2.9124 -0.9138
#> alpha:poly(stress, 2)1   2.1000  8.8431
#> alpha:poly(stress, 2)2   5.9595 10.6946
#> beta:(Intercept)         1.3776  1.9777
#> beta:poly(stress, 2)1   -6.9457 -3.2058
#> beta:poly(stress, 2)2    2.2276  8.3021
#> lambda:(Intercept)       3.5912 11.9377
#> lambda:stress          -15.6582 -4.7400
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 0.3187
#> beta: 6.381
#> gamma: 1
#> delta: 0
#> lambda: 509.4
#> 
#> Model fit statistics:
#> Number of observations: 166 
#> Number of parameters: 8 
#> Residual degrees of freedom: 158 
#> Log-likelihood: 337.9 
#> AIC: -659.9 
#> BIC: -635 
#> RMSE: 0.08709 
#> Efron's R2: 0.5655 
#> Mean Absolute Error: 0.05688 
#> 
#> Convergence status: Successful 
#> Iterations: 44 
#> 

# Interpretation:
# - Lambda: Linear component captures asymmetry at extreme stress levels
#   (very high stress may produce different tail behavior)

# Example 4: McDonald distribution for highly skewed anxiety
# Anxiety distributions are often right-skewed (ceiling effects)
fit_mc <- gkwreg(
  anxiety ~ poly(stress, 2) | # gamma
    poly(stress, 2) | # delta
    stress, # lambda: extremity
  data = StressAnxiety,
  family = "mc",
  control = gkw_control(method = "BFGS", maxit = 1500)
)
summary(fit_mc)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: mc 
#> 
#> Call:
#> gkwreg(formula = anxiety ~ poly(stress, 2) | poly(stress, 2) | 
#>     stress, data = StressAnxiety, family = "mc", control = gkw_control(method = "BFGS", 
#>     maxit = 1500))
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2474 -0.0371 -0.0164  0.0037  0.0242  0.2799 
#> 
#> Coefficients:
#>                        Estimate Std. Error z value Pr(>|z|)   
#> gamma:(Intercept)         1.617      1.138   1.421  0.15543   
#> gamma:poly(stress, 2)1  -15.162      5.470  -2.772  0.00558 **
#> gamma:poly(stress, 2)2    1.540      1.432   1.075  0.28237   
#> delta:(Intercept)         1.554      1.012   1.536  0.12448   
#> delta:poly(stress, 2)1   -5.627      7.865  -0.716  0.47429   
#> delta:poly(stress, 2)2   17.229     11.928   1.444  0.14864   
#> lambda:(Intercept)       -2.624      1.346  -1.950  0.05120 . 
#> lambda:stress             5.540      1.814   3.054  0.00226 **
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                           2.5 %  97.5 %
#> gamma:(Intercept)       -0.6137  3.8467
#> gamma:poly(stress, 2)1 -25.8831 -4.4402
#> gamma:poly(stress, 2)2  -1.2677  4.3475
#> delta:(Intercept)       -0.4286  3.5367
#> delta:poly(stress, 2)1 -21.0415  9.7871
#> delta:poly(stress, 2)2  -6.1503 40.6079
#> lambda:(Intercept)      -5.2612  0.0137
#> lambda:stress            1.9841  9.0962
#> 
#> Link functions:
#> gamma: log
#> delta: logit
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 1
#> beta: 1
#> gamma: 8.735
#> delta: 7.539
#> lambda: 0.6805
#> 
#> Model fit statistics:
#> Number of observations: 166 
#> Number of parameters: 8 
#> Residual degrees of freedom: 158 
#> Log-likelihood: 311.3 
#> AIC: -606.5 
#> BIC: -581.6 
#> RMSE: 0.08867 
#> Efron's R2: 0.5495 
#> Mean Absolute Error: 0.06108 
#> 
#> Convergence status: Successful 
#> 

# Compare models
AIC(fit_kw, fit_kw_poly, fit_ekw, fit_mc)
#>             df       AIC
#> fit_kw       4 -602.9484
#> fit_kw_poly  6 -607.8838
#> fit_ekw      8 -659.8696
#> fit_mc       8 -606.5096

# Visualization: Stress-Anxiety relationship
plot(anxiety ~ stress,
  data = StressAnxiety,
  xlab = "Stress Level", ylab = "Anxiety Level",
  main = "Stress-Anxiety Relationship with Heteroscedasticity",
  pch = 19, col = rgb(0, 0, 1, 0.3)
)

# Add fitted curve
stress_seq <- seq(min(StressAnxiety$stress), max(StressAnxiety$stress),
  length.out = 100
)
pred_mean <- predict(fit_kw, newdata = data.frame(stress = stress_seq))
lines(stress_seq, pred_mean, col = "red", lwd = 2)

# Add lowess smooth for comparison
lines(lowess(StressAnxiety$stress, StressAnxiety$anxiety),
  col = "blue", lwd = 2, lty = 2
)
legend("topleft",
  legend = c("Kumaraswamy fit", "Lowess smooth"),
  col = c("red", "blue"), lwd = 2, lty = c(1, 2)
)

# }
```
