# Stress and anxiety scores

Stress and anxiety scores of 166 nonclinical women in Townsville,
Queensland, Australia, on the unit interval.

## Usage

``` r
StressAnxiety
```

## Format

A data frame with 166 observations on 2 variables:

- stress:

  numeric. Stress score, from 0.01 to 0.85.

- anxiety:

  numeric. Anxiety score, from 0.01 to 0.69.

## Source

Smithson and Verkuilen (2006), supplementary material. The data frame is
a copy of `StressAnxiety` in package betareg (Cribari-Neto and Zeileis,
2010), which is distributed under GPL-2 \| GPL-3.

## Details

Both scores come from the Depression Anxiety Stress Scales, which range
from 0 to 42, and were transformed to the open unit interval by Smithson
and Verkuilen (2006).

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
*Psychological Methods*, **11**(1), 54–71.

## Examples

``` r
data(StressAnxiety)

# Anxiety as a function of stress, in both parameters
fit <- gkwreg(anxiety ~ stress | stress, data = StressAnxiety, family = "kw")
summary(fit)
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
#> beta:stress       -5.5582 -2.3659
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
```
