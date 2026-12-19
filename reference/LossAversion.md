# Investments of adolescents in a myopic loss aversion experiment

Average proportion of tokens invested in a lottery by 570 high-school
students or teams of two, under a short and a long evaluation horizon.

## Usage

``` r
LossAversion
```

## Format

A data frame with 570 observations on 7 variables:

- invest:

  numeric. Proportion of tokens invested, averaged over the 9 rounds,
  from 0 to 1; 8 values are 0 and 30 are 1.

- gender:

  factor with levels `female`, `female/male` and `male`. Gender of the
  player or of the team.

- male:

  factor with levels `no` and `yes`. Is at least one player male?

- age:

  numeric. Age in years (team average), from 11.1 to 21.1.

- treatment:

  factor with levels `long` and `short`. Evaluation horizon.

- grade:

  factor with levels `6-8` and `10-12`. School grades of the players.

- arrangement:

  factor with levels `single` and `team`.

## Source

Glätzle-Rützler et al. (2015); data collected by Matthias Sutter and
Daniela Glätzle-Rützler, Universität Innsbruck. The data frame is a copy
of `LossAversion` in package betareg (Cribari-Neto and Zeileis, 2010),
which is distributed under GPL-2 \| GPL-3.

## Details

In each of 9 rounds a player could invest 0 to 100 tokens in a lottery
that returned 100 plus 2.5 times the investment with probability 1/3 and
100 minus the investment with probability 2/3. The investment could be
changed in every round (`short`) or only in rounds 1, 4 and 7 (`long`).
The experiment took place in Schwaz and Innsbruck, Tyrol, Austria
(Glätzle-Rützler et al., 2015).

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
needs a response in the open interval (0, 1), so the 38 observations
with `invest` equal to 0 or 1 have to be excluded or transformed.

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
data(LossAversion)

# Investments strictly between 0 and 1
fit <- gkwreg(
  invest ~ grade * (arrangement + age) + male | arrangement + male + grade,
  data = LossAversion, subset = invest > 0 & invest < 1, family = "kw"
)
summary(fit)
#> 
#> Generalized Kumaraswamy Regression Model Summary
#> 
#> Family: kw 
#> 
#> Call:
#> gkwreg(formula = invest ~ grade * (arrangement + age) + male | 
#>     arrangement + male + grade, data = LossAversion, family = "kw", 
#>     subset = invest > 0 & invest < 1)
#> 
#> Residuals:
#>     Min      1Q  Median    Mean      3Q     Max 
#> -0.5039 -0.1831 -0.0030 -0.0002  0.1712  0.5682 
#> 
#> Coefficients:
#>                                  Estimate Std. Error z value Pr(>|z|)    
#> alpha:(Intercept)                -0.60010    0.50153  -1.197 0.231487    
#> alpha:grade10-12                 -1.13226    0.88967  -1.273 0.203132    
#> alpha:arrangementteam             0.47010    0.12647   3.717 0.000202 ***
#> alpha:age                         0.07404    0.03891   1.903 0.057088 .  
#> alpha:maleyes                    -0.09528    0.10726  -0.888 0.374377    
#> alpha:grade10-12:arrangementteam  0.28238    0.14460   1.953 0.050838 .  
#> alpha:grade10-12:age              0.05370    0.05835   0.920 0.357429    
#> beta:(Intercept)                  0.72544    0.10107   7.177  7.1e-13 ***
#> beta:arrangementteam              0.24940    0.14784   1.687 0.091618 .  
#> beta:maleyes                     -0.51362    0.13738  -3.739 0.000185 ***
#> beta:grade10-12                   0.20702    0.13495   1.534 0.124999    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Confidence intervals (95%):
#>                                    2.5 %  97.5 %
#> alpha:(Intercept)                -1.5831  0.3829
#> alpha:grade10-12                 -2.8760  0.6115
#> alpha:arrangementteam             0.2222  0.7180
#> alpha:age                        -0.0022  0.1503
#> alpha:maleyes                    -0.3055  0.1149
#> alpha:grade10-12:arrangementteam -0.0010  0.5658
#> alpha:grade10-12:age             -0.0607  0.1681
#> beta:(Intercept)                  0.5273  0.9235
#> beta:arrangementteam             -0.0404  0.5392
#> beta:maleyes                     -0.7829 -0.2444
#> beta:grade10-12                  -0.0575  0.4715
#> 
#> Link functions:
#> alpha: log
#> beta: log
#> 
#> Fitted parameter means:
#> alpha: 1.717
#> beta: 2.009
#> gamma: 1
#> delta: 0
#> lambda: 1
#> 
#> Model fit statistics:
#> Number of observations: 532 
#> Number of parameters: 11 
#> Residual degrees of freedom: 521 
#> Log-likelihood: 72.86 
#> AIC: -123.7 
#> BIC: -76.69 
#> RMSE: 0.2282 
#> Efron's R2: 0.114 
#> Mean Absolute Error: 0.1909 
#> 
#> Convergence status: Successful 
#> Iterations: 37 
#> 
```
