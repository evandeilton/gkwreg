# Autologous Peripheral Blood Stem Cell Transplants Data

Data on Autologous Peripheral Blood Stem Cell Transplants from the Stem
Cell Lab in the Cross Cancer Institute, Alberta Health Services. The
dataset examines recovery rates of CD34+ cells after peripheral blood
stem cell (PBSC) transplants.

## Usage

``` r
sdac
```

## Format

A data frame with 239 observations on 5 variables:

- age:

  integer. Patient age in years, from 18 to 71.

- gender:

  factor with levels `F` (71 patients) and `M` (168 patients).

- rcd:

  numeric. Recovery rate of CD34+ cells (response variable), from 0.40
  to 0.99.

- ageadj:

  numeric. Adjusted age, equal to `pmax(age - 40, 0)`: 0 for patients
  aged 40 or younger and `age - 40` otherwise.

- chemo:

  numeric. Chemotherapy indicator coded 0 (130 patients) or 1 (109
  patients).

## Source

Stem Cell Lab, Cross Cancer Institute, Alberta Health Services, Canada.

## Details

This dataset contains clinical data from autologous peripheral blood
stem cell (PBSC) transplant patients treated at the Cross Cancer
Institute, Alberta Health Services. CD34+ cells are hematopoietic stem
and progenitor cells critical for successful transplantation and
hematopoietic recovery.

**Clinical context:** Autologous PBSC transplantation is used to treat
various hematological malignancies including multiple myeloma,
non-Hodgkin's lymphoma, acute leukemia, and some solid tumors. The
recovery rate of CD34+ cells is a crucial predictor of engraftment
success and patient outcomes.

The proportion of recovered CD34+ cells naturally falls in the interval
(0, 1), making it ideal for proportional data regression modeling. Age
effects are particularly important as older patients may show different
recovery patterns.

This dataset is particularly suitable for:

- Simplex regression (original application by Zhang et al. 2016)

- Beta regression with variable dispersion

- Kumaraswamy regression for flexible distributional modeling

## References

Zhang, P., Qiu, Z., and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(sdac)

# Example 1: Basic Kumaraswamy regression
# Mean recovery depends on age and chemotherapy protocol
# Precision varies with age (older patients more variable)
fit_kw <- gkwreg(
  rcd ~ ageadj + chemo |
    age,
  data = sdac,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = rcd ~ ageadj + chemo | age, data = sdac, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3892 -0.0631  0.0092 -0.0006  0.0788  0.2122 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept) 1.571403   0.134370  11.695  < 2e-16 ***
#> alpha:ageadj      0.019100   0.006771   2.821  0.00479 ** 
#> alpha:chemo       0.207248   0.101033   2.051  0.04024 *  
#> beta:(Intercept)  0.636172   0.362393   1.755  0.07918 .  
#> beta:age          0.005695   0.006862   0.830  0.40655    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 % 97.5 %
#> alpha:(Intercept)  1.3080 1.8348
#> alpha:ageadj       0.0058 0.0324
#> alpha:chemo        0.0092 0.4053
#> beta:(Intercept)  -0.0741 1.3464
#> beta:age          -0.0078 0.0191
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 6.967
#> beta: 2.542
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 239 
#> Number of parameters: 5 
#> Residual degrees of freedom: 234 
#> Log-likelihood: 195.7 
#> AIC: -381.5 
#> BIC: -364.1 
#> RMSE: 0.1112 
#> Efron's R2: 0.04559 
#> Mean Absolute Error: 0.08613 
#> 
#> Convergence status: Successful 
#> Iterations: 23 
#> 

# Interpretation:
# - Alpha (mean recovery): Depends on age-adjusted covariate and chemo protocol
#   Different protocols show different baseline recovery rates
#   G-CSF-only may differ from multi-day chemotherapy protocols
# - Beta (precision): Raw age affects recovery variability
#   Hypothesis: Older patients show more heterogeneous responses

# Example 2: Include gender effects
# Gender may influence stem cell recovery rates
fit_kw_gender <- gkwreg(
  rcd ~ ageadj + chemo + gender |
    age + gender,
  data = sdac,
  family = "kw"
)
summary(fit_kw_gender)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = rcd ~ ageadj + chemo + gender | age + gender, 
#>     data = sdac, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3937 -0.0615  0.0086 -0.0006  0.0773  0.2216 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.517624   0.167581   9.056  < 2e-16 ***
#> alpha:ageadj       0.019192   0.006794   2.825  0.00473 ** 
#> alpha:chemo        0.204847   0.100938   2.029  0.04241 *  
#> alpha:genderM      0.079423   0.147338   0.539  0.58985    
#> beta:(Intercept)   0.632503   0.377828   1.674  0.09412 .  
#> beta:age           0.005895   0.006950   0.848  0.39628    
#> beta:genderM      -0.005010   0.220384  -0.023  0.98186    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 % 97.5 %
#> alpha:(Intercept)  1.1892 1.8461
#> alpha:ageadj       0.0059 0.0325
#> alpha:chemo        0.0070 0.4027
#> alpha:genderM     -0.2094 0.3682
#> beta:(Intercept)  -0.1080 1.3730
#> beta:age          -0.0077 0.0195
#> beta:genderM      -0.4370 0.4269
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 6.989
#> beta: 2.551
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 239 
#> Number of parameters: 7 
#> Residual degrees of freedom: 232 
#> Log-likelihood: 196.1 
#> AIC: -378.2 
#> BIC: -353.9 
#> RMSE: 0.111 
#> Efron's R2: 0.04819 
#> Mean Absolute Error: 0.08604 
#> 
#> Convergence status: Successful 
#> Iterations: 32 
#> 

# Interpretation:
# - Gender effects in both mean and precision
# - Precision may differ between males and females

# Test gender significance
anova(fit_kw, fit_kw_gender)
#> Analysis of Deviance Table
#> 
#> Model 1: rcd ~ ageadj + chemo | age
#> Model 2: rcd ~ ageadj + chemo + gender | age + gender
#> 
#>               Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#> fit_kw        234.00000 -391.48936                       
#> fit_kw_gender 232.00000 -392.23401  2  0.74464  0.68913  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 3: Exponentiated Kumaraswamy for extreme recovery patterns
# Some patients show unusually high or low recovery (outliers)
# Lambda parameter captures tail heaviness
fit_ekw <- gkwreg(
  rcd ~ ageadj + chemo + gender | # alpha: mean model
    age + chemo | # beta: precision varies with age and protocol
    chemo, # lambda: protocol affects extremity
  data = sdac,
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
#> gkwreg(formula = rcd ~ ageadj + chemo + gender | age + chemo | 
#>     chemo, data = sdac, family = "ekw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3887 -0.0569  0.0107  0.0024  0.0821  0.2319 
#> 
#> Coefficients:
#>                      Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)   1.153e+00  8.952e-01   1.288  0.19769    
#> alpha:ageadj        1.498e-02  5.745e-03   2.607  0.00913 ** 
#> alpha:chemo        -1.604e+01  1.109e+00 -14.462  < 2e-16 ***
#> alpha:genderM       9.554e-02  8.756e-02   1.091  0.27521    
#> beta:(Intercept)    8.359e-01  2.573e-01   3.248  0.00116 ** 
#> beta:age           -1.078e-04  1.740e-04  -0.619  0.53567    
#> beta:chemo         -2.650e-01  2.657e-01  -0.997  0.31857    
#> lambda:(Intercept)  5.332e-01  1.146e+00   0.465  0.64171    
#> lambda:chemo        2.771e+01  5.807e-01  47.720  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                       2.5 %   97.5 %
#> alpha:(Intercept)   -0.6014   2.9077
#> alpha:ageadj         0.0037   0.0262
#> alpha:chemo        -18.2132 -13.8656
#> alpha:genderM       -0.0761   0.2672
#> beta:(Intercept)     0.3315   1.3402
#> beta:age            -0.0004   0.0002
#> beta:chemo          -0.7857   0.2557
#> lambda:(Intercept)  -1.7129   2.7794
#> lambda:chemo        26.5723  28.8485
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 2.439
#> beta: 2.05
#> gamma: 1
#> delta: 0
#> lambda: 8.416e+11
#> 
#> Model fit statistics:
#> Number of observations: 239 
#> Number of parameters: 9 
#> Residual degrees of freedom: 230 
#> Log-likelihood: 201.3 
#> AIC: -384.5 
#> BIC: -353.2 
#> RMSE: 0.1109 
#> Efron's R2: 0.05139 
#> Mean Absolute Error: 0.08646 
#> 
#> Convergence status: Failed 
#> Iterations: 62 
#> 

# Clinical interpretation:
# - Lambda varies by chemotherapy protocol: Some protocols produce more
#   extreme recovery patterns (very high or very low CD34+ counts)
# - G-CSF-only vs multi-day protocols may differ in tail behavior
# - Important for risk stratification and clinical decision-making

# Test if extreme patterns differ by protocol
anova(fit_kw_gender, fit_ekw)
#> Analysis of Deviance Table
#> 
#> Model 1: rcd ~ ageadj + chemo + gender | age + gender
#> Model 2: rcd ~ ageadj + chemo + gender | age + chemo | chemo
#> 
#>               Resid. Df Resid. Dev Df Deviance Pr(>Chi)   
#> fit_kw_gender 232.00000 -392.23401                        
#> fit_ekw       230.00000 -402.51460  2 10.28059 0.005856 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 4: Interaction between age and protocol
# Protocol effectiveness may vary with patient age
fit_kw_interact <- gkwreg(
  rcd ~ ageadj * chemo |
    age * chemo,
  data = sdac,
  family = "kw"
)
summary(fit_kw_interact)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = rcd ~ ageadj * chemo | age * chemo, data = sdac, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3898 -0.0624  0.0102 -0.0004  0.0745  0.2113 
#> 
#> Coefficients:
#>                     Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)   1.659115   0.220083   7.539 4.75e-14 ***
#> alpha:ageadj        0.013919   0.011254   1.237    0.216    
#> alpha:chemo         0.138999   0.256540   0.542    0.588    
#> alpha:ageadj:chemo  0.004749   0.015016   0.316    0.752    
#> beta:(Intercept)    1.686184   1.036457   1.627    0.104    
#> beta:age           -0.012553   0.017666  -0.711    0.477    
#> beta:chemo         -1.234418   1.122362  -1.100    0.271    
#> beta:age:chemo      0.023054   0.020005   1.152    0.249    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                      2.5 % 97.5 %
#> alpha:(Intercept)   1.2278 2.0905
#> alpha:ageadj       -0.0081 0.0360
#> alpha:chemo        -0.3638 0.6418
#> alpha:ageadj:chemo -0.0247 0.0342
#> beta:(Intercept)   -0.3452 3.7176
#> beta:age           -0.0472 0.0221
#> beta:chemo         -3.4342 0.9654
#> beta:age:chemo     -0.0162 0.0623
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 6.972
#> beta: 2.576
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 239 
#> Number of parameters: 8 
#> Residual degrees of freedom: 231 
#> Log-likelihood: 196.7 
#> AIC: -377.4 
#> BIC: -349.6 
#> RMSE: 0.111 
#> Efron's R2: 0.04895 
#> Mean Absolute Error: 0.08559 
#> 
#> Convergence status: Successful 
#> Iterations: 48 
#> 

# Interpretation:
# - Interaction: Does protocol effectiveness decline with age?
# - Critical for personalized treatment selection
# }
```
