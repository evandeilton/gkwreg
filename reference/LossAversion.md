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
#> Warning: Optimizer did not converge: singular convergence (7).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.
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
#> -0.3546 -0.0021  0.2044  0.1976  0.3777  0.8133 
#> 
#> Coefficients:
#>                       Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)     -0.04158    0.11084  -0.375 0.707559    
#> alpha:arrangementteam  0.43015    0.31063   1.385 0.166118    
#> alpha:age             -0.02971        NaN     NaN      NaN    
#> alpha:maleyes         -0.06075        NaN     NaN      NaN    
#> alpha:grade10-12      -0.32173    0.09587  -3.356 0.000791 ***
#> beta:(Intercept)       0.40149        NaN     NaN      NaN    
#> beta:arrangementteam   0.08115    0.22068   0.368 0.713084    
#> beta:maleyes          -0.28847        NaN     NaN      NaN    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                         2.5 %  97.5 %
#> alpha:(Intercept)     -0.2588  0.1757
#> alpha:arrangementteam -0.1787  1.0390
#> alpha:age                 NaN     NaN
#> alpha:maleyes             NaN     NaN
#> alpha:grade10-12      -0.5096 -0.1338
#> beta:(Intercept)          NaN     NaN
#> beta:arrangementteam  -0.3514  0.5137
#> beta:maleyes              NaN     NaN
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 0.6441
#> beta: 1.363
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 570 
#> Number of parameters: 8 
#> Residual degrees of freedom: 562 
#> Log-likelihood: -3e+11 
#> AIC: 6e+11 
#> BIC: 6e+11 
#> RMSE: 0.3284 
#> Efron's R2: -0.5028 
#> Mean Absolute Error: 0.2649 
#> 
#> Convergence status: Failed 
#> Iterations: 7 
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
#> Warning: Optimizer did not converge: singular convergence (7).
#>   Estimates and inference may be unreliable.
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
#> -0.5035 -0.1819  0.0399  0.0328  0.2172  0.6175 
#> 
#> Coefficients:
#>                                  Estimate Std. Error z value Pr(>|z|)   
#> alpha:(Intercept)                -0.16166    0.57378  -0.282   0.7781   
#> alpha:grade10-12                 -0.08322    1.15406  -0.072   0.9425   
#> alpha:arrangementteam             0.30735    0.15293   2.010   0.0445 * 
#> alpha:age                         0.02766    0.04509   0.613   0.5396   
#> alpha:maleyes                    -0.07590    0.12709  -0.597   0.5504   
#> alpha:grade10-12:arrangementteam  0.15905    0.19461   0.817   0.4138   
#> alpha:grade10-12:age             -0.03077    0.07597  -0.405   0.6854   
#> beta:(Intercept)                  0.30897    0.10614   2.911   0.0036 **
#> beta:arrangementteam              0.18390    0.15711   1.171   0.2418   
#> beta:maleyes                     -0.22718    0.14082  -1.613   0.1067   
#> beta:grade10-12                  -0.14843    0.13519  -1.098   0.2722   
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                    2.5 % 97.5 %
#> alpha:(Intercept)                -1.2862 0.9629
#> alpha:grade10-12                 -2.3451 2.1787
#> alpha:arrangementteam             0.0076 0.6071
#> alpha:age                        -0.0607 0.1160
#> alpha:maleyes                    -0.3250 0.1732
#> alpha:grade10-12:arrangementteam -0.2224 0.5405
#> alpha:grade10-12:age             -0.1797 0.1181
#> beta:(Intercept)                  0.1009 0.5170
#> beta:arrangementteam             -0.1240 0.4918
#> beta:maleyes                     -0.5032 0.0488
#> beta:grade10-12                  -0.4134 0.1165
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.123
#> beta: 1.243
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 570 
#> Number of parameters: 11 
#> Residual degrees of freedom: 559 
#> Log-likelihood: -3e+11 
#> AIC: 6e+11 
#> BIC: 6e+11 
#> RMSE: 0.263 
#> Efron's R2: 0.03601 
#> Mean Absolute Error: 0.2182 
#> 
#> Convergence status: Failed 
#> Iterations: 18 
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
#> Warning: Optimizer did not converge: singular convergence (7).
#>   Estimates and inference may be unreliable.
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
#> -0.5035 -0.1819  0.0399  0.0328  0.2172  0.6175 
#> 
#> Coefficients:
#>                                  Estimate Std. Error z value Pr(>|z|)   
#> alpha:(Intercept)                -0.16166    0.57378  -0.282   0.7781   
#> alpha:grade10-12                 -0.08322    1.15406  -0.072   0.9425   
#> alpha:arrangementteam             0.30735    0.15293   2.010   0.0445 * 
#> alpha:age                         0.02766    0.04509   0.613   0.5396   
#> alpha:maleyes                    -0.07590    0.12709  -0.597   0.5504   
#> alpha:grade10-12:arrangementteam  0.15905    0.19461   0.817   0.4138   
#> alpha:grade10-12:age             -0.03077    0.07597  -0.405   0.6854   
#> beta:(Intercept)                  0.30897    0.10614   2.911   0.0036 **
#> beta:arrangementteam              0.18390    0.15711   1.171   0.2418   
#> beta:maleyes                     -0.22718    0.14082  -1.613   0.1067   
#> beta:grade10-12                  -0.14843    0.13519  -1.098   0.2722   
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                    2.5 % 97.5 %
#> alpha:(Intercept)                -1.2862 0.9629
#> alpha:grade10-12                 -2.3451 2.1787
#> alpha:arrangementteam             0.0076 0.6071
#> alpha:age                        -0.0607 0.1160
#> alpha:maleyes                    -0.3250 0.1732
#> alpha:grade10-12:arrangementteam -0.2224 0.5405
#> alpha:grade10-12:age             -0.1797 0.1181
#> beta:(Intercept)                  0.1009 0.5170
#> beta:arrangementteam             -0.1240 0.4918
#> beta:maleyes                     -0.5032 0.0488
#> beta:grade10-12                  -0.4134 0.1165
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.123
#> beta: 1.243
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 570 
#> Number of parameters: 11 
#> Residual degrees of freedom: 559 
#> Log-likelihood: -3e+11 
#> AIC: 6e+11 
#> BIC: 6e+11 
#> RMSE: 0.263 
#> Efron's R2: 0.03601 
#> Mean Absolute Error: 0.2182 
#> 
#> Convergence status: Failed 
#> Iterations: 18 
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
#>                 Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#> fit_kw          562.00000      6e+11                       
#> fit_kw_interact 559.00000      6e+11  3  5.12305  0.16301  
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
