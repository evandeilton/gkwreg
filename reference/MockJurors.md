# Confidence of mock jurors in their verdicts

Confidence of 104 mock jurors in their verdict, by the verdict options
offered and the presence of conflicting testimonial evidence.

## Usage

``` r
MockJurors
```

## Format

A data frame with 104 observations on 3 variables:

- verdict:

  factor with levels `two-option` (guilty or acquittal) and
  `three-option` (with the additional Scottish verdict "not proven"),
  with sum contrasts.

- conflict:

  factor with levels `no` and `yes`, with sum contrasts. Was there
  conflicting testimonial evidence?

- confidence:

  numeric. Confidence in the verdict on the unit interval, from 0.005 to
  0.995.

## Source

Deady (2004), as used in Smithson and Verkuilen (2006). The data frame
is a copy of `MockJurors` in package betareg (Cribari-Neto and Zeileis,
2010), which is distributed under GPL-2 \| GPL-3.

## Details

The jurors were first-year psychology students at The Australian
National University (Deady, 2004). Smithson and Verkuilen (2006) mapped
the confidence \\c\\, recorded from 0 to 100, to \\(103\\c/100 +
0.5)/104\\. The coding of `conflict` follows the betareg package, which
reverses the labels given in Smithson and Verkuilen (2006) so that they
agree with the results reported there.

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
data(MockJurors)

# Verdict options and conflicting evidence in both parameters
fit <- gkwreg(confidence ~ verdict * conflict | verdict * conflict,
  data = MockJurors, family = "kw"
)
summary(fit)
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
```
