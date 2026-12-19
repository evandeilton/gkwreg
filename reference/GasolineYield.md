# Gasoline yield from crude oil

Proportion of crude oil converted to gasoline after distillation and
fractionation, for 32 runs on ten crude oils.

## Usage

``` r
GasolineYield
```

## Format

A data frame with 32 observations on 6 variables:

- yield:

  numeric. Proportion of crude oil converted to gasoline, from 0.028 to
  0.457.

- gravity:

  numeric. Crude oil gravity (degrees API).

- pressure:

  numeric. Vapor pressure of the crude oil (psi).

- temp10:

  numeric. Temperature (degrees F) at which 10\\ crude oil has
  vaporized.

- temp:

  numeric. Temperature (degrees F) at which all gasoline has vaporized.

- batch:

  factor with levels `1` to `10`, one per crude oil, defined by the
  values of `gravity`, `pressure` and `temp10`. The factor carries
  treatment contrasts with level `10` as the reference.

## Source

Prater (1956). The data frame is a copy of `GasolineYield` in package
betareg (Cribari-Neto and Zeileis, 2010), which is distributed under
GPL-2 \| GPL-3.

## Details

The three crude oil properties take only ten distinct combinations
(Daniel and Wood, 1971), which `batch` labels in increasing order of
`temp10`. Ferrari and Cribari-Neto (2004) model `yield` by beta
regression on `batch` and `temp`.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Daniel, C., and Wood, F.S. (1971). *Fitting Equations to Data*. New
York: John Wiley and Sons.

Ferrari, S.L.P., and Cribari-Neto, F. (2004). Beta Regression for
Modelling Rates and Proportions. *Journal of Applied Statistics*,
**31**(7), 799–815.

Prater, N.H. (1956). Estimate Gasoline Yields from Crudes. *Petroleum
Refiner*, **35**(5), 236–238.

## Examples

``` r
data(GasolineYield)

# Kumaraswamy regression with a batch effect and the end-point temperature
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#>     family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.0279 -0.0078  0.0037  0.0001  0.0098  0.0200 
#> 
#> Coefficients:
#>                    Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)  0.668859   0.169275   3.951 7.77e-05 ***
#> alpha:batch1       0.838084   0.031232  26.834  < 2e-16 ***
#> alpha:batch2       0.591329   0.032831  18.011  < 2e-16 ***
#> alpha:batch3       0.710300   0.030420  23.349  < 2e-16 ***
#> alpha:batch4       0.466712   0.028574  16.334  < 2e-16 ***
#> alpha:batch5       0.520231   0.028490  18.260  < 2e-16 ***
#> alpha:batch6       0.449836   0.029642  15.176  < 2e-16 ***
#> alpha:batch7       0.224711   0.027308   8.229  < 2e-16 ***
#> alpha:batch8       0.203218   0.028789   7.059 1.68e-12 ***
#> alpha:batch9       0.141716   0.032193   4.402 1.07e-05 ***
#> alpha:temp         0.005282   0.000124  42.592  < 2e-16 ***
#> beta:(Intercept)  28.865177   4.384378   6.584 4.59e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                     2.5 %  97.5 %
#> alpha:(Intercept)  0.3371  1.0006
#> alpha:batch1       0.7769  0.8993
#> alpha:batch2       0.5270  0.6557
#> alpha:batch3       0.6507  0.7699
#> alpha:batch4       0.4107  0.5227
#> alpha:batch5       0.4644  0.5761
#> alpha:batch6       0.3917  0.5079
#> alpha:batch7       0.1712  0.2782
#> alpha:batch8       0.1468  0.2596
#> alpha:batch9       0.0786  0.2048
#> alpha:temp         0.0050  0.0055
#> beta:(Intercept)  20.2720 37.4584
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 18.46
#> beta: 3.435e+12
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 32 
#> Number of parameters: 12 
#> Residual degrees of freedom: 20 
#> Log-likelihood: 96.97 
#> AIC: -169.9 
#> BIC: -152.3 
#> RMSE: 0.01275 
#> Efron's R2: 0.9854 
#> Mean Absolute Error: 0.01043 
#> 
#> Convergence status: Successful 
#> Iterations: 69 
#> 
```
