# Reading accuracy, dyslexia and IQ

Reading accuracy scores of 44 children, 19 of them dyslexic, with their
non-verbal IQ.

## Usage

``` r
ReadingSkills
```

## Format

A data frame with 44 observations on 4 variables:

- accuracy:

  numeric. Reading accuracy score with values of 1 replaced by 0.99,
  from 0.459 to 0.99.

- dyslexia:

  factor with levels `no` and `yes`, with sum contrasts. Is the child
  dyslexic?

- iq:

  numeric. Non-verbal IQ as a z-score.

- accuracy1:

  numeric. Reading accuracy score, from 0.459 to 1; 13 values are 1.

## Source

Pammer and Kevan (2004), as used in Smithson and Verkuilen (2006). The
data frame is a copy of `ReadingSkills` in package betareg (Cribari-Neto
and Zeileis, 2010), which is distributed under GPL-2 \| GPL-3.

## Details

The data are from Pammer and Kevan (2004), with children from primary
schools in the Australian Capital Territory. Smithson and Verkuilen
(2006) scaled the test score to the unit interval (`accuracy1`) and
replaced the values of 1 by 0.99 (`accuracy`) for beta regression.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Pammer, K., and Kevan, A. (2004). *The Contribution of Visual
Sensitivity, Phonological Processing and Non-Verbal IQ to Children's
Reading*. Unpublished manuscript, The Australian National University,
Canberra.

Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
*Psychological Methods*, **11**(1), 54–71.

## Examples

``` r
data(ReadingSkills)

# Dyslexia by IQ interaction in alpha; main effects in beta
fit <- gkwreg(accuracy ~ dyslexia * iq | dyslexia + iq,
  data = ReadingSkills, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = accuracy ~ dyslexia * iq | dyslexia + iq, data = ReadingSkills, 
#>     family = "kw")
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
#> Iterations: 32 
#> 
```
