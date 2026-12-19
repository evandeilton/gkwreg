# Recovery rate of CD34+ cells in stem cell transplants

Recovery rate of CD34+ cells for 239 patients, with age, gender and a
chemotherapy indicator.

## Usage

``` r
sdac
```

## Format

A data frame with 239 observations on 5 variables:

- age:

  integer. Age in years, from 18 to 71.

- gender:

  factor with levels `F` (71 patients) and `M` (168 patients).

- rcd:

  numeric. Recovery rate of CD34+ cells, from 0.40 to 0.99.

- ageadj:

  numeric. Adjusted age, `pmax(age - 40, 0)`.

- chemo:

  numeric. Chemotherapy indicator, 0 (130 patients) or 1 (109 patients).

## Source

Zhang, Qiu and Shi (2016).

## References

Zhang, P., Qiu, Z., and Shi, C. (2016). simplexreg: An R Package for
Regression Analysis of Proportional Data Using the Simplex Distribution.
*Journal of Statistical Software*, **71**(11), 1–21.
[doi:10.18637/jss.v071.i11](https://doi.org/10.18637/jss.v071.i11)

## Examples

``` r
data(sdac)

# Recovery rate by adjusted age and chemotherapy
fit <- gkwreg(rcd ~ ageadj + chemo, data = sdac, family = "kw")
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = rcd ~ ageadj + chemo, data = sdac, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.3891 -0.0624  0.0083 -0.0004  0.0782  0.2152 
#> 
#> Coefficients:
#>                   Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.61327    0.12308  13.107  < 2e-16 ***
#> alpha:ageadj       0.01551    0.00524   2.960  0.00307 ** 
#> alpha:chemo        0.21642    0.10082   2.147  0.03182 *  
#> beta:(Intercept)   0.92385    0.09921   9.312  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                    2.5 % 97.5 %
#> alpha:(Intercept) 1.3720 1.8545
#> alpha:ageadj      0.0052 0.0258
#> alpha:chemo       0.0188 0.4140
#> beta:(Intercept)  0.7294 1.1183
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 6.918
#> beta: 2.519
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 239 
#> Number of parameters: 4 
#> Residual degrees of freedom: 235 
#> Log-likelihood: 195.4 
#> AIC: -382.8 
#> BIC: -368.9 
#> RMSE: 0.1111 
#> Efron's R2: 0.04785 
#> Mean Absolute Error: 0.08615 
#> 
#> Convergence status: Successful 
#> Iterations: 16 
#> 
```
