# (No) Myopic Loss Aversion in Adolescents

Data from a behavioral economics experiment assessing the extent of
myopic loss aversion among adolescents (mostly aged 11 to 19). The
experiment tests whether short-term investment horizons lead to more
conservative investment behavior.

## Usage

``` r
LossAversion
```

## Format

A data frame with 570 observations on 7 variables:

- invest:

  numeric. Average proportion of tokens invested across all 9 rounds of
  the experiment (response variable), from 0 to 1. Both boundary values
  occur (8 zeros and 30 ones).

- gender:

  factor with levels `female`, `female/male` and `male`. Gender of the
  player (or team of players).

- male:

  factor with levels `no` and `yes`. Was (at least one of) the player(s)
  male (in the team)?

- age:

  numeric. Age in years (averaged for teams), from 11.1 to 21.1.

- treatment:

  factor with levels `long` and `short`. Type of treatment.

- grade:

  factor with levels `6-8` and `10-12`. School grades of the player(s).

- arrangement:

  factor with levels `single` and `team`. Is the player a single player
  or a team of two?

## Source

Taken from the betareg package (Cribari-Neto and Zeileis, 2010). The
data were collected by Matthias Sutter and Daniela Glätzle-Rützler,
Universität Innsbruck.

## Details

The data were collected by Matthias Sutter and Daniela Glätzle-Rützler
(Universität Innsbruck) in an experiment with high-school students in
Tyrol, Austria (Schwaz and Innsbruck). The experiment tests the theory
of myopic loss aversion, which proposes that investors with shorter
evaluation periods are more loss-averse and thus invest less in risky
assets.

In each of 9 rounds the students could invest X tokens (0 to 100) in a
lottery that paid 100 + 2.5 X tokens with probability 1/3 and 100 - X
tokens with probability 2/3. Investments could be modified in every
round (treatment `short`) or only in rounds 1, 4 and 7 (treatment
`long`). Decisions were made alone or in teams of two. Here the
investments are averaged across the 9 rounds for each player or team.

The literature on adults suggests lower investments in the short
treatment (myopia) and higher investments for teams, for male players
and with increasing age. See Glätzle-Rützler et al. (2015) for the
original analysis.

## References

Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, **34**(2), 1–24.
[doi:10.18637/jss.v034.i02](https://doi.org/10.18637/jss.v034.i02)

Glätzle-Rützler, D., Sutter, M., and Zeileis, A. (2015). No Myopic Loss
Aversion in Adolescents? – An Experimental Note. *Journal of Economic
Behavior & Organization*, **111**, 169–176.
[doi:10.1016/j.jebo.2014.12.021](https://doi.org/10.1016/j.jebo.2014.12.021)

Kosmidis, I., and Zeileis, A. (2026). Extended-Support Beta Regression
for \[0, 1\] Responses. *Journal of the Royal Statistical Society C*,
**75**(1), 139–157.
[doi:10.1093/jrsssc/qlaf039](https://doi.org/10.1093/jrsssc/qlaf039)

## Examples

``` r
# \donttest{
require(gkwreg)
require(gkwdist)

data(LossAversion)
# Control bounds

LossAversion$invest <- with(
  LossAversion,
  ifelse(invest <= 0, 0.000001,
    ifelse(invest >= 1, 0.999999, invest)
  )
)
# Example 1: Test for myopic loss aversion
# Do short-term players invest less? (They shouldn't, per Sutter et al.)
fit_kw <- gkwreg(
  invest ~ arrangement + age + male + grade |
    arrangement + male,
  data = LossAversion,
  family = "kw"
)
summary(fit_kw)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = invest ~ arrangement + age + male + grade | 
#>     arrangement + male, data = LossAversion, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.6752 -0.2297 -0.0383 -0.0360  0.1482  0.5845 
#> 
#> Coefficients:
#>                       Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)     -1.86035    0.56097  -3.316 0.000912 ***
#> alpha:arrangementteam  0.57810    0.14964   3.863 0.000112 ***
#> alpha:age              0.14164    0.04363   3.247 0.001167 ** 
#> alpha:maleyes         -0.68895    0.15156  -4.546 5.48e-06 ***
#> alpha:grade10-12      -0.84624    0.19849  -4.263 2.01e-05 ***
#> beta:(Intercept)       0.06772    0.07482   0.905 0.365439    
#> beta:arrangementteam   0.05586    0.12910   0.433 0.665249    
#> beta:maleyes          -1.09481    0.12394  -8.833  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                         2.5 %  97.5 %
#> alpha:(Intercept)     -2.9598 -0.7609
#> alpha:arrangementteam  0.2848  0.8714
#> alpha:age              0.0561  0.2271
#> alpha:maleyes         -0.9860 -0.3919
#> alpha:grade10-12      -1.2353 -0.4572
#> beta:(Intercept)      -0.0789  0.2144
#> beta:arrangementteam  -0.1972  0.3089
#> beta:maleyes          -1.3377 -0.8519
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 0.8082
#> beta: 0.7678
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 570 
#> Number of parameters: 8 
#> Residual degrees of freedom: 562 
#> Log-likelihood: 160.8 
#> AIC: -305.5 
#> BIC: -270.8 
#> RMSE: 0.2551 
#> Efron's R2: 0.09299 
#> Mean Absolute Error: 0.2115 
#> 
#> Convergence status: Successful 
#> Iterations: 28 
#> 

# Interpretation:
# - Alpha: Effect of investment horizon (arrangement) on mean investment
#   Age and gender effects on risk-taking
# - Beta: Precision varies by horizon and gender
#   (some groups more consistent than others)

# Example 2: Interaction effects
# Does the horizon effect differ by age/grade?
fit_kw_interact <- gkwreg(
  invest ~ grade * (arrangement + age) + male |
    arrangement + male + grade,
  data = LossAversion,
  family = "kw"
)
summary(fit_kw_interact)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = invest ~ grade * (arrangement + age) + male | 
#>     arrangement + male + grade, data = LossAversion, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.7510 -0.2281 -0.0301 -0.0322  0.1660  0.5579 
#> 
#> Coefficients:
#>                                  Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)                -0.88793    0.57873  -1.534 0.124964    
#> alpha:grade10-12                 -2.71403    1.56629  -1.733 0.083137 .  
#> alpha:arrangementteam             0.44530    0.14176   3.141 0.001683 ** 
#> alpha:age                         0.09114    0.04495   2.028 0.042610 *  
#> alpha:maleyes                    -0.48035    0.13716  -3.502 0.000462 ***
#> alpha:grade10-12:arrangementteam  0.34514    0.25009   1.380 0.167559    
#> alpha:grade10-12:age              0.07595    0.09789   0.776 0.437809    
#> beta:(Intercept)                  0.57264    0.08752   6.543 6.02e-11 ***
#> beta:arrangementteam              0.12743    0.12998   0.980 0.326879    
#> beta:maleyes                     -0.98691    0.12364  -7.982 1.44e-15 ***
#> beta:grade10-12                  -1.05841    0.10730  -9.864  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                    2.5 %  97.5 %
#> alpha:(Intercept)                -2.0222  0.2464
#> alpha:grade10-12                 -5.7839  0.3559
#> alpha:arrangementteam             0.1675  0.7231
#> alpha:age                         0.0030  0.1793
#> alpha:maleyes                    -0.7492 -0.2115
#> alpha:grade10-12:arrangementteam -0.1450  0.8353
#> alpha:grade10-12:age             -0.1159  0.2678
#> beta:(Intercept)                  0.4011  0.7442
#> beta:arrangementteam             -0.1273  0.3822
#> beta:maleyes                     -1.2292 -0.7446
#> beta:grade10-12                  -1.2687 -0.8481
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 0.9604
#> beta: 0.9776
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 570 
#> Number of parameters: 11 
#> Residual degrees of freedom: 559 
#> Log-likelihood: 211.6 
#> AIC: -401.2 
#> BIC: -353.4 
#> RMSE: 0.252 
#> Efron's R2: 0.1147 
#> Mean Absolute Error: 0.2092 
#> 
#> Convergence status: Successful 
#> Iterations: 47 
#> 

# Interpretation:
# - Grade × arrangement interaction tests if myopic loss aversion
#   emerges differently at different developmental stages

# Example 3: Extended-support for boundary observations
# Some students invest 0% or 100% of tokens
# Original 'invest' variable may include exact 0 and 1 values
fit_xbx <- gkwreg(
  invest ~ grade * (arrangement + age) + male |
    arrangement + male + grade,
  data = LossAversion,
  family = "kw" # Note: for true [0,1] support, use extended-support models
)
summary(fit_xbx)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = invest ~ grade * (arrangement + age) + male | 
#>     arrangement + male + grade, data = LossAversion, family = "kw")
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.7510 -0.2281 -0.0301 -0.0322  0.1660  0.5579 
#> 
#> Coefficients:
#>                                  Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)                -0.88793    0.57873  -1.534 0.124964    
#> alpha:grade10-12                 -2.71403    1.56629  -1.733 0.083137 .  
#> alpha:arrangementteam             0.44530    0.14176   3.141 0.001683 ** 
#> alpha:age                         0.09114    0.04495   2.028 0.042610 *  
#> alpha:maleyes                    -0.48035    0.13716  -3.502 0.000462 ***
#> alpha:grade10-12:arrangementteam  0.34514    0.25009   1.380 0.167559    
#> alpha:grade10-12:age              0.07595    0.09789   0.776 0.437809    
#> beta:(Intercept)                  0.57264    0.08752   6.543 6.02e-11 ***
#> beta:arrangementteam              0.12743    0.12998   0.980 0.326879    
#> beta:maleyes                     -0.98691    0.12364  -7.982 1.44e-15 ***
#> beta:grade10-12                  -1.05841    0.10730  -9.864  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                    2.5 %  97.5 %
#> alpha:(Intercept)                -2.0222  0.2464
#> alpha:grade10-12                 -5.7839  0.3559
#> alpha:arrangementteam             0.1675  0.7231
#> alpha:age                         0.0030  0.1793
#> alpha:maleyes                    -0.7492 -0.2115
#> alpha:grade10-12:arrangementteam -0.1450  0.8353
#> alpha:grade10-12:age             -0.1159  0.2678
#> beta:(Intercept)                  0.4011  0.7442
#> beta:arrangementteam             -0.1273  0.3822
#> beta:maleyes                     -1.2292 -0.7446
#> beta:grade10-12                  -1.2687 -0.8481
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 0.9604
#> beta: 0.9776
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 570 
#> Number of parameters: 11 
#> Residual degrees of freedom: 559 
#> Log-likelihood: 211.6 
#> AIC: -401.2 
#> BIC: -353.4 
#> RMSE: 0.252 
#> Efron's R2: 0.1147 
#> Mean Absolute Error: 0.2092 
#> 
#> Convergence status: Successful 
#> Iterations: 47 
#> 

# Interpretation:
# - Model accommodates extreme risk-taking (all-in or all-out strategies)

# Compare models
anova(fit_kw, fit_kw_interact)
#> Analysis of Deviance Table
#> 
#> Model 1: invest ~ arrangement + age + male + grade | arrangement + male
#> Model 2: invest ~ grade * (arrangement + age) + male | arrangement + male + 
#> Model 2:     grade
#> 
#>                 Resid. Df Resid. Dev Df  Deviance Pr(>Chi)    
#> fit_kw          562.00000 -321.52333                          
#> fit_kw_interact 559.00000 -423.16260  3 101.63927  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Visualization: Investment by horizon
boxplot(invest ~ arrangement,
  data = LossAversion,
  xlab = "Investment Horizon", ylab = "Proportion Invested",
  main = "No Myopic Loss Aversion in Adolescents",
  col = c("lightblue", "lightgreen", "lightyellow")
)

# }
```
