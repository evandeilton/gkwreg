# Recovery rate of CD34+ cells in stem cell transplants

Recovery rate of viable CD34+ cells after cryopreservation of peripheral
blood stem cells, for 239 patients who received an autologous transplant
after myeloablative chemotherapy, with age, gender and the chemotherapy
protocol used to mobilize the cells.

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

  numeric. Recovery rate: viable CD34+ cells after thawing over viable
  CD34+ cells before freezing, from 0.40 to 0.99. Two rates equal to 1
  are recorded as 0.99.

- ageadj:

  numeric. Adjusted age, `pmax(age - 40, 0)`.

- chemo:

  numeric. Chemotherapy protocol: 0 for a 1-day protocol (130 patients),
  1 for a 3-day protocol (109 patients). Patients mobilized with G-CSF
  only or other treatments are grouped by the number of days of
  treatment.

## Source

Zhang, Qiu and Shi (2016). The data frame is a copy of `sdac` in package
simplexreg (Zhang, Qiu and Shi, 2016), which is distributed under GPL-2.

## Details

The patients were treated between 2003 and 2008 at the Edmonton
Hematopoietic Stem Cell Lab, Cross Cancer Institute, Alberta Health
Services, Canada (Zhang, Qiu and Shi, 2016, Section 7.1). The study
enrolled 242 patients; 239 of them are in the data.

## References

Yang, H., Acker, J.P., Cabuhat, M., Letcher, B., Larratt, L., and
McGann, L.E. (2005). Association of Post-Thaw Viable CD34+ Cells and
CFU-GM with Time to Hematopoietic Engraftment. *Bone Marrow
Transplantation*, **35**(9), 881–887.
[doi:10.1038/sj.bmt.1704926](https://doi.org/10.1038/sj.bmt.1704926)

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
