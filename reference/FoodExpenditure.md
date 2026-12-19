# Proportion of Household Income Spent on Food

Data on food expenditure and income for a random sample of 38 households
in a large U.S. city. The quantity of interest is the proportion of
income spent on food as a function of income and household size.

## Usage

``` r
FoodExpenditure
```

## Format

A data frame with 38 observations on 3 variables:

- food:

  numeric. Household expenditure on food.

- income:

  numeric. Household income.

- persons:

  integer. Number of persons living in the household (1 to 7).

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
original source is Griffiths et al. (1993, Table 15.4).

## Details

This classic econometric dataset was taken from Griffiths et al. (1993,
Table 15.4) who cite Leser (1963) as the original source. The data are
used to model Engel curves, which describe how household expenditure on
a particular good or service varies with household income.

The response variable of interest is typically `food/income`, the
proportion of income spent on food, which lies in (0, 1); it ranges from
0.108 to 0.561 in these data.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Ferrari, S.L.P., and Cribari-Neto, F. (2004). Beta Regression for
Modeling Rates and Proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.

Griffiths, W.E., Hill, R.C., and Judge, G.G. (1993). *Learning and
Practicing Econometrics*. New York: John Wiley and Sons.

Leser, C.E.V. (1963). Forms of Engel Functions. *Econometrica*,
**31**(4), 694–703.

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(FoodExpenditure)
FoodExpenditure$prop <- FoodExpenditure$food / FoodExpenditure$income

# Example 1: Basic Kumaraswamy regression
# Proportion spent on food decreases with income (Engel's law)
# Larger households spend more on food
fit_kw <- gkwreg(prop ~ income + persons,
  data = FoodExpenditure,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = prop ~ income + persons, data = FoodExpenditure, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.1635 -0.0375  0.0096 -0.0022  0.0481  0.1459 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.622780   0.179832   9.024  < 2e-16 ***
#> alpha:income      -0.007130   0.001627  -4.381 1.18e-05 ***
#> alpha:persons      0.083646   0.019189   4.359 1.31e-05 ***
#> beta:(Intercept)   5.162043   0.658371   7.841 4.48e-15 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.2703  1.9752
#> alpha:income      -0.0103 -0.0039
#> alpha:persons      0.0460  0.1213
#> beta:(Intercept)   3.8717  6.4524
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 4.598
#> beta: 174.5
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 38 
#> Number of parameters: 4 
#> Residual degrees of freedom: 34 
#> Log-likelihood: 45.77 
#> AIC: -83.54 
#> BIC: -76.99 
#> RMSE: 0.07455 
#> Efron's R2: 0.4446 
#> Mean Absolute Error: 0.05843 
#> 
#> Convergence status: Successful 
#> Iterations: 19 
#> 

# Interpretation:
# - Alpha: Negative income effect (Engel's law)
#   Positive household size effect
# - Beta: Constant precision (homoscedastic model)

# Example 2: Heteroscedastic model
# Variability in food proportion may differ by income and household size
fit_kw_hetero <- gkwreg(
  prop ~ income + persons |
    income + persons,
  data = FoodExpenditure,
  family = "kw"
)
summary(fit_kw_hetero)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = prop ~ income + persons | income + persons, 
#>     data = FoodExpenditure, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.1729 -0.0353  0.0127  0.0004  0.0385  0.1551 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  1.891190   0.329837   5.734 9.83e-09 ***
#> alpha:income       0.001421   0.003826   0.371 0.710312    
#> alpha:persons     -0.090022   0.045048  -1.998 0.045677 *  
#> beta:(Intercept)   7.500649   2.154670   3.481 0.000499 ***
#> beta:income        0.042826   0.024210   1.769 0.076902 .  
#> beta:persons      -1.017200   0.301676  -3.372 0.000747 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.2447  2.5377
#> alpha:income      -0.0061  0.0089
#> alpha:persons     -0.1783 -0.0017
#> beta:(Intercept)   3.2776 11.7237
#> beta:income       -0.0046  0.0903
#> beta:persons      -1.6085 -0.4259
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 5.28
#> beta: 2787
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 38 
#> Number of parameters: 6 
#> Residual degrees of freedom: 32 
#> Log-likelihood: 51.68 
#> AIC: -91.36 
#> BIC: -81.54 
#> RMSE: 0.06989 
#> Efron's R2: 0.5119 
#> Mean Absolute Error: 0.05405 
#> 
#> Convergence status: Successful 
#> Iterations: 37 
#> 

# Interpretation:
# - Beta: Precision varies with both income and household size
#   Wealthier or larger households may show different spending variability

# Test for heteroscedasticity
anova(fit_kw, fit_kw_hetero)
#> Analysis of Deviance Table
#> 
#> Model 1: prop ~ income + persons
#> Model 2: prop ~ income + persons | income + persons
#> 
#>               Resid. Df Resid. Dev Df Deviance  Pr(>Chi)   
#> fit_kw         34.00000  -91.53671                         
#> fit_kw_hetero  32.00000 -103.36364  2 11.82693 0.0027028 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Example 3: Exponentiated Kumaraswamy for extreme spending patterns
# Some households may have unusual food spending (very frugal or lavish)
fit_ekw <- gkwreg(
  prop ~ income + persons | # alpha
    persons | # beta: household size affects precision
    income, # lambda: income affects extremity
  data = FoodExpenditure,
  family = "ekw"
)
summary(fit_ekw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: ekw 
#> 
#> Call:
#> gkwreg(formula = prop ~ income + persons | persons | income, 
#>     data = FoodExpenditure, family = "ekw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2389 -0.0346  0.0174 -0.0032  0.0327  0.1667 
#> 
#> Coefficients:
#>                     Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)   2.188740   0.499576   4.381 1.18e-05 ***
#> alpha:income       -0.003871   0.002090  -1.852   0.0640 .  
#> alpha:persons      -0.109280   0.051939  -2.104   0.0354 *  
#> beta:(Intercept)    9.826012   3.912284   2.512   0.0120 *  
#> beta:persons       -1.105751   0.515332  -2.146   0.0319 *  
#> lambda:(Intercept)  0.682955   1.331536   0.513   0.6080    
#> lambda:income      -0.010845   0.013978  -0.776   0.4378    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                      2.5 %  97.5 %
#> alpha:(Intercept)   1.2096  3.1679
#> alpha:income       -0.0080  0.0002
#> alpha:persons      -0.2111 -0.0075
#> beta:(Intercept)    2.1581 17.4939
#> beta:persons       -2.1158 -0.0957
#> lambda:(Intercept) -1.9268  3.2927
#> lambda:income      -0.0382  0.0166
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> lambda: log
#> 
#> Fitted parameter means:
#> alpha: 4.906
#> beta: 1260
#> gamma: 1
#> delta: 0
#> lambda: 1.074
#> 
#> Model fit statistics:
#> Number of observations: 38 
#> Number of parameters: 7 
#> Residual degrees of freedom: 31 
#> Log-likelihood: 50.31 
#> AIC: -86.63 
#> BIC: -75.17 
#> RMSE: 0.0751 
#> Efron's R2: 0.4363 
#> Mean Absolute Error: 0.05552 
#> 
#> Convergence status: Successful 
#> Iterations: 59 
#> 

# Interpretation:
# - Lambda: Income level affects tail behavior
#   Rich households may show more extreme (unusual) spending patterns

# Visualization: Engel curve
plot(prop ~ income,
  data = FoodExpenditure,
  xlab = "Annual Income ($)", ylab = "Proportion Spent on Food",
  main = "Engel Curve for Food Expenditure"
)
# Add fitted values
FoodExpenditure$fitted_kw <- fitted(fit_kw)
points(FoodExpenditure$income, FoodExpenditure$fitted_kw,
  col = "blue", pch = 19, cex = 0.8
)
legend("topright",
  legend = c("Observed", "Fitted"),
  col = c("black", "blue"), pch = c(1, 19)
)

# }
```
