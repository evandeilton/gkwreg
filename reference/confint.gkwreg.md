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
#> Warning: Optimizer did not converge: false convergence (8).
#>   Estimates and inference may be unreliable.
#> Warning: Hessian is not positive definite or some standard errors are not finite.
#>   Standard errors and tests based on them are unreliable.

# 95 percent confidence intervals
confint(fit)
#> Warning: some standard errors are NA or infinite; intervals may be unreliable
#>                         2.5 %     97.5 %
#> alpha:(Intercept)  0.61240033  0.7252515
#> alpha:batch1       0.78578095  0.8904107
#> alpha:batch2       0.53530619  0.6472242
#> alpha:batch3       0.65450457  0.7661969
#> alpha:batch4       0.41442498  0.5189884
#> alpha:batch5       0.46459421  0.5759259
#> alpha:batch6       0.39393700  0.5057719
#> alpha:batch7       0.17258036  0.2769311
#> alpha:batch8       0.14781987  0.2587154
#> alpha:batch9       0.07924133  0.2040610
#> alpha:temp                NaN        NaN
#> beta:(Intercept)  28.01774474 29.7101740

# 90 percent confidence intervals
confint(fit, level = 0.90)
#> Warning: some standard errors are NA or infinite; intervals may be unreliable
#>                           5 %       95 %
#> alpha:(Intercept)  0.62147208  0.7161798
#> alpha:batch1       0.79419179  0.8819998
#> alpha:batch2       0.54430292  0.6382275
#> alpha:batch3       0.66348315  0.7572183
#> alpha:batch4       0.42283050  0.5105829
#> alpha:batch5       0.47354381  0.5669763
#> alpha:batch6       0.40292705  0.4967818
#> alpha:batch7       0.18096878  0.2685427
#> alpha:batch8       0.15673440  0.2498009
#> alpha:batch9       0.08927518  0.1940271
#> alpha:temp                NaN        NaN
#> beta:(Intercept)  28.15379367 29.5741251

# Specific parameters
confint(fit, parm = "alpha:(Intercept)")
#> Warning: some standard errors are NA or infinite; intervals may be unreliable
#>                       2.5 %    97.5 %
#> alpha:(Intercept) 0.6124003 0.7252515
confint(fit, parm = 1:3)
#> Warning: some standard errors are NA or infinite; intervals may be unreliable
#>                       2.5 %    97.5 %
#> alpha:(Intercept) 0.6124003 0.7252515
#> alpha:batch1      0.7857809 0.8904107
#> alpha:batch2      0.5353062 0.6472242
# }
```
