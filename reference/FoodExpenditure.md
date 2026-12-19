# Household food expenditure and income

Food expenditure, income and size of 38 households. The usual response
is the proportion of income spent on food, `food / income`.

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

  integer. Number of persons in the household, from 1 to 7.

## Source

Griffiths et al. (1993, Table 15.4). The data frame is a copy of
`FoodExpenditure` in package betareg (Cribari-Neto and Zeileis, 2010),
which is distributed under GPL-2 \| GPL-3.

## Details

The proportion `food / income` ranges from 0.108 to 0.561. Ferrari and
Cribari-Neto (2004) model it by beta regression on `income` and
`persons`.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Ferrari, S.L.P., and Cribari-Neto, F. (2004). Beta Regression for
Modelling Rates and Proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.

Griffiths, W.E., Hill, R.C., and Judge, G.G. (1993). *Learning and
Practicing Econometrics*. New York: John Wiley and Sons.

## Examples

``` r
data(FoodExpenditure)

# Share of income spent on food; household size also enters beta
fit <- gkwreg(I(food / income) ~ income + persons | persons,
  data = FoodExpenditure, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = I(food/income) ~ income + persons | persons, 
#>     data = FoodExpenditure, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.2426 -0.0393  0.0169 -0.0021  0.0354  0.1821 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  2.277047   0.206025  11.052  < 2e-16 ***
#> alpha:income      -0.005079   0.001386  -3.664 0.000248 ***
#> alpha:persons     -0.107534   0.046964  -2.290 0.022037 *  
#> beta:(Intercept)   9.900464   1.600602   6.185 6.19e-10 ***
#> beta:persons      -1.098719   0.305446  -3.597 0.000322 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  1.8732  2.6808
#> alpha:income      -0.0078 -0.0024
#> alpha:persons     -0.1996 -0.0155
#> beta:(Intercept)   6.7633 13.0376
#> beta:persons      -1.6974 -0.5001
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 5.032
#> beta: 1374
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 38 
#> Number of parameters: 5 
#> Residual degrees of freedom: 33 
#> Log-likelihood: 50.01 
#> AIC: -90.01 
#> BIC: -81.82 
#> RMSE: 0.07704 
#> Efron's R2: 0.4068 
#> Mean Absolute Error: 0.057 
#> 
#> Convergence status: Successful 
#> Iterations: 30 
#> 
```
