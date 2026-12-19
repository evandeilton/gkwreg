# Confidence Intervals for Generalized Kumaraswamy Regression Parameters

Computes confidence intervals for model parameters in fitted gkwreg
objects using Wald (normal approximation) method based on asymptotic
theory.

## Usage

``` r
# S3 method for class 'gkwreg'
confint(object, parm, level = 0.95, ...)
```

## Arguments

- object:

  An object of class `"gkwreg"` from
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- parm:

  A specification of which parameters are to be given confidence
  intervals, either a vector of numbers or a vector of names. If
  missing, all parameters are considered.

- level:

  The confidence level required. Default is 0.95.

- ...:

  Additional arguments (currently unused).

## Value

A matrix (or vector) with columns giving lower and upper confidence
limits for each parameter. These will be labeled as (1-level)/2 and 1 -
(1-level)/2 in percent (by default 2.5 percent and 97.5 percent).

## Details

The confidence intervals are computed using the Wald method based on
asymptotic normality of maximum likelihood estimators: \$\$CI =
\hat{\theta} \pm z\_{\alpha/2} \times SE(\hat{\theta})\$\$ where
\\z\_{\alpha/2}\\ is the appropriate normal quantile and
\\SE(\hat{\theta})\\ is the standard error from the Hessian matrix.

The model must have been fitted with `hessian = TRUE` (the default) in
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md).
If standard errors are not available, an error is raised.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`confint`](https://rdrr.io/r/stats/confint.html)

## Author

Lopes, J. E.

## Examples

``` r
# \donttest{
data(GasolineYield)
fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")

# 95 percent confidence intervals
confint(fit)
#>                          2.5 %       97.5 %
#> alpha:(Intercept)  0.337086686  1.000630672
#> alpha:batch1       0.776869314  0.899298410
#> alpha:batch2       0.526980916  0.655678237
#> alpha:batch3       0.650676668  0.769922601
#> alpha:batch4       0.410708537  0.522715352
#> alpha:batch5       0.464390534  0.576071296
#> alpha:batch6       0.391739804  0.507932208
#> alpha:batch7       0.171187354  0.278234376
#> alpha:batch8       0.146793109  0.259642372
#> alpha:batch9       0.078619359  0.204812514
#> alpha:temp         0.005039065  0.005525205
#> beta:(Intercept)  20.271999177 37.458362946

# 90 percent confidence intervals
confint(fit, level = 0.90)
#>                            5 %         95 %
#> alpha:(Intercept)  0.390426845  0.947290512
#> alpha:batch1       0.786710994  0.889456730
#> alpha:batch2       0.537326478  0.645332675
#> alpha:batch3       0.660262464  0.760336806
#> alpha:batch4       0.419712403  0.513711486
#> alpha:batch5       0.473368190  0.567093640
#> alpha:batch6       0.401080136  0.498591875
#> alpha:batch7       0.179792519  0.269629212
#> alpha:batch8       0.155864697  0.250570784
#> alpha:batch9       0.088763619  0.194668253
#> alpha:temp         0.005078144  0.005486126
#> beta:(Intercept)  21.653555491 36.076806633

# Specific parameters
confint(fit, parm = "alpha:(Intercept)")
#>                       2.5 %   97.5 %
#> alpha:(Intercept) 0.3370867 1.000631
confint(fit, parm = 1:3)
#>                       2.5 %    97.5 %
#> alpha:(Intercept) 0.3370867 1.0006307
#> alpha:batch1      0.7768693 0.8992984
#> alpha:batch2      0.5269809 0.6556782
# }
```
