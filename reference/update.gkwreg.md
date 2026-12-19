# Update and Re-fit a GKw Regression Model

Updates and (by default) re-fits a Generalized Kumaraswamy regression
model. This method allows modification of the model formula, data, or
other arguments without having to completely re-specify the model call.
Supports formulas with up to 5 parts (alpha, beta, gamma, delta, lambda)
using the Formula package.

## Usage

``` r
# S3 method for class 'gkwreg'
update(object, formula., ..., data. = NULL, evaluate = TRUE)
```

## Arguments

- object:

  An object of class `"gkwreg"`, typically obtained from
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- formula.:

  Changes to the formula. This is a formula where `.` refers to the
  corresponding part of the old formula. For multi-part formulas (e.g.,
  `y ~ x1 | x2 | x3`), you can update each part separately using the `|`
  separator.

- ...:

  Additional arguments to the call, or arguments with changed values.
  Use `name = NULL` to remove an argument.

- data.:

  Optional. A new data frame in which to evaluate the updated model. If
  omitted, the original data is used.

- evaluate:

  Logical. If `TRUE` (default), the updated model is fitted. If `FALSE`,
  the updated call is returned without fitting.

## Value

If `evaluate = TRUE`, a new fitted model object of class `"gkwreg"`. If
`evaluate = FALSE`, an updated call.

## Details

The `update` method allows you to modify a fitted model and re-fit it
with the changes. The GKw regression model supports formulas with up to
5 parts:
`y ~ model_alpha | model_beta | model_gamma | model_delta | model_lambda`

Each part can be updated independently using `.` to refer to the current
specification:

- `. ~ . + x | . | . | . | .` - Add `x` to alpha only

- `. ~ . | . + x | . | . | .` - Add `x` to beta only

- `. ~ . | . | . + x | . | .` - Add `x` to gamma only

- `. ~ . + x | . + x | . | . | .` - Add `x` to alpha and beta

- `. ~ . - x | . | . | . | .` - Remove `x` from alpha

Omitting parts at the end is allowed (they default to `.`):

- `. ~ . + x | .` is equivalent to `. ~ . + x | . | . | . | .`

- `. ~ . | . + x` is equivalent to `. ~ . | . + x | . | . | .`

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`update`](https://rdrr.io/r/stats/update.html),
[`Formula`](https://rdrr.io/pkg/Formula/man/Formula.html)

## Author

Lopes, J. E.

## Examples

``` r
# \donttest{
# Load example data
require(gkwreg)

data(GasolineYield)

# EXAMPLE 1: Simple formulas (1 part - alpha only)

m1_0 <- gkwreg(yield ~ 1, data = GasolineYield, family = "kw")
m1_1 <- update(m1_0, . ~ . + temp)
m1_2 <- update(m1_1, . ~ . + batch)
m1_3 <- update(m1_2, . ~ . - temp)

anova(m1_0, m1_1, m1_2)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ 1
#> Model 2: yield ~ temp
#> Model 3: yield ~ temp + batch
#> 
#>      Resid. Df Resid. Dev Df  Deviance Pr(>Chi)    
#> m1_0  30.00000  -57.02258                          
#> m1_1  29.00000  -80.90259  1  23.88001  < 1e-04 ***
#> m1_2  20.00000 -193.93605  9 113.03346  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
AIC(m1_0, m1_1, m1_2, m1_3)
#>      df        AIC
#> m1_0  2  -53.02258
#> m1_1  3  -74.90259
#> m1_2 12 -169.93605
#> m1_3 11  -42.93436
BIC(m1_0, m1_1, m1_2, m1_3)
#>      df        BIC
#> m1_0  2  -50.09111
#> m1_1  3  -70.50538
#> m1_2 12 -152.34722
#> m1_3 11  -26.81126

# EXAMPLE 2: Two-part formulas (alpha | beta)

# Start with intercept-only for both
m2_0 <- gkwreg(yield ~ 1 | 1, data = GasolineYield, family = "kw")

# Add temp to alpha
m2_1 <- update(m2_0, . ~ . + temp | .)

# Add batch to beta
m2_2 <- update(m2_1, . ~ . | . + batch)

# Add batch to alpha too
m2_3 <- update(m2_2, . ~ . + batch | .)
#> Warning: Estimates at the boundary of the parameter space (beta).
#>   Estimates and inference may be unreliable.
#> Warning: Weakly identified parameters (beta): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.

anova(m2_0, m2_1, m2_2, m2_3)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ 1 | 1
#> Model 2: yield ~ temp
#> Model 3: yield ~ temp | batch
#> Model 4: yield ~ temp + batch | batch
#> 
#>      Resid. Df Resid. Dev Df  Deviance   Pr(>Chi)    
#> m2_0  30.00000  -57.02258                            
#> m2_1  29.00000  -80.90259  1  23.88001    < 1e-04 ***
#> m2_2  20.00000 -184.00901  9 103.10642    < 1e-04 ***
#> m2_3  11.00000 -214.62694  9  30.61793 0.00034418 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
AIC(m2_0, m2_1, m2_2, m2_3)
#>      df        AIC
#> m2_0  2  -53.02258
#> m2_1  3  -74.90259
#> m2_2 12 -160.00901
#> m2_3 21 -172.62694

# EXAMPLE 3: Three-part formulas (alpha | beta | gamma)

m3_0 <- gkwreg(yield ~ 1,
  data = GasolineYield,
  family = "gkw",
  control = gkw_control(method = "BFGS", maxit = 2000)
)
#> Warning: Weakly identified parameters (beta, gamma, lambda): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.

m3_1 <- update(m3_0, . ~ . + temp | . | .)
#> Warning: Weakly identified parameters (beta, gamma, lambda): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.
m3_2 <- update(m3_1, . ~ . | . + batch | .)
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, delta).
#>   Estimates and inference may be unreliable.
#> Warning: The mean of the response could not be computed for 4 observation(s); NA returned
m3_3 <- update(m3_2, . ~ . | . | . + temp)
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, delta).
#>   Estimates and inference may be unreliable.

anova(m3_0, m3_1, m3_2, m3_3)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ 1
#> Model 2: yield ~ temp
#> Model 3: yield ~ temp | batch
#> Model 4: yield ~ temp | batch | temp
#> 
#>      Resid. Df Resid. Dev Df  Deviance Pr(>Chi)    
#> m3_0  27.00000  -57.70372                          
#> m3_1  26.00000  -81.55702  1  23.85331  < 1e-04 ***
#> m3_2  17.00000 -212.24870  9 130.69167  < 1e-04 ***
#> m3_3  16.00000 -214.79946  1   2.55076  0.11024    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# EXAMPLE 4: Practical nested model comparison

# Null model
fit0 <- gkwreg(yield ~ 1,
  data = GasolineYield,
  family = "kw",
  control = gkw_control(method = "BFGS", maxit = 2000)
)

# Add main effects to alpha
fit1 <- update(fit0, . ~ . + temp)
fit2 <- update(fit1, . ~ . + batch)

# Model beta parameter
fit3 <- update(fit2, . ~ . | temp)
fit4 <- update(fit3, . ~ . | . + batch)
#> Warning: Estimates at the boundary of the parameter space (beta).
#>   Estimates and inference may be unreliable.
#> Warning: Weakly identified parameters (beta): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.

# Full comparison
anova(fit0, fit1, fit2, fit3, fit4)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ 1
#> Model 2: yield ~ temp
#> Model 3: yield ~ temp + batch
#> Model 4: yield ~ temp + batch | temp
#> Model 5: yield ~ temp + batch | temp + batch
#> 
#>      Resid. Df Resid. Dev Df  Deviance   Pr(>Chi)    
#> fit0  30.00000  -57.02258                            
#> fit1  29.00000  -80.90259  1  23.88001    < 1e-04 ***
#> fit2  20.00000 -193.93605  9 113.03346    < 1e-04 ***
#> fit3  19.00000 -194.52289  1   0.58683    0.44365    
#> fit4  10.00000 -224.83340  9  30.31051 0.00038841 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
AIC(fit0, fit1, fit2, fit3, fit4)
#>      df        AIC
#> fit0  2  -53.02258
#> fit1  3  -74.90259
#> fit2 12 -169.93605
#> fit3 13 -168.52289
#> fit4 22 -180.83340
BIC(fit0, fit1, fit2, fit3, fit4)
#>      df        BIC
#> fit0  2  -50.09111
#> fit1  3  -70.50538
#> fit2 12 -152.34722
#> fit3 13 -149.46832
#> fit4 22 -148.58721

# EXAMPLE 5: Changing other parameters

# Change family
fit_gkw <- update(fit2, family = "gkw")
#> Warning: The Hessian is not positive definite: standard errors are not available.
#> Warning: Estimates at the boundary of the parameter space (beta, delta).
#>   Estimates and inference may be unreliable.

# Change link function
fit_logit <- update(fit2, link = list(alpha = "logit"))

# View call without fitting
update(fit2, . ~ . | . + temp, evaluate = FALSE)
#> gkwreg(formula = yield ~ temp + batch | temp, data = GasolineYield, 
#>     family = "kw", control = gkw_control(method = "BFGS", maxit = 2000))
# }
```
