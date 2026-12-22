# Robust and clustered standard errors

Methods for the generics
[`estfun`](https://zeileis.codeberg.page/sandwich/reference/estfun.html)
and
[`bread`](https://zeileis.codeberg.page/sandwich/reference/bread.html)
of package sandwich. With them,
[`sandwich`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html)
and
[`vcovCL`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html)
compute robust and clustered covariance matrices of the coefficients.

## Usage

``` r
# S3 method for class 'gkwreg'
estfun(x, ...)

# S3 method for class 'gkwreg'
bread(x, ...)
```

## Arguments

- x:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

- `estfun`:

  A matrix with one row per observation of the fit, \\w_i s_i\\, and one
  column per coefficient.

- `bread`:

  The matrix \\n V\\, with \\n\\ the number of rows of `estfun(x)`. It
  is `NA` when `vcov(x)` is, and an error for a fit with
  `hessian = FALSE`.

## Details

Let \\s_i\\ be the gradient of \\\log f(y_i)\\ with respect to the
coefficients at the estimates, \\w_i\\ the weight of observation \\i\\
(1 without `weights`) and \\V\\ the matrix `vcov(x)`. Then `sandwich(x)`
is \$\$V \left(\sum_i w_i^2 s_i s_i^\top\right) V.\$\$ It is a
consistent estimate of the covariance of the estimates when the
observations are independent, also if the fitted distribution is not the
true one. The coefficients are then those of the distribution of the
family closest to the true one in Kullback-Leibler divergence.

### Weights

The sandwich estimator treats each row as one independent unit, which is
right for sampling weights: multiplying all weights by a constant does
not change it. Stratification and finite population corrections are not
taken into account. For frequency weights, where a weight \\m\\ stands
for \\m\\ independent observations, use
[`vcov()`](https://rdrr.io/r/stats/vcov.html), or repeat the rows and
fit without weights.
[`vcovOPG`](https://zeileis.codeberg.page/sandwich/reference/vcovOPG.html)
is not valid with weights.

Rows with zero weight have zero scores. They do not change
`sandwich(x)`, but `vcovCL()` counts them, and clusters made of them
only, in its small-sample factors.

### Clusters

Give `cluster` as a vector or data frame with one value per row of the
data, after `subset`. Rows with missing values removed by the fit are
removed from it as well. A formula such as `~ id` is not reliable when
the data have missing values: sandwich may remove other rows than the
fit did.

### Other functions of sandwich

[`vcovHC`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
and the types `"HC2"` and `"HC3"` of `vcovCL()` are defined for models
with one linear predictor and stop with an error.
[`vcovBS`](https://zeileis.codeberg.page/sandwich/reference/vcovBS.html)
and `vcovJK()` resample the rows of `data` and replace `subset`: do not
use them for a fit with `subset`, with missing values or with zero
weights, where the result can be wrong without a warning.

### Weakly identified models

When a parameter is at the boundary of the parameter space or weakly
identified (see
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)),
the scores are close to zero in the direction that the data do not
determine, and the sandwich standard errors can be far too small.
`bread()` gives a warning. It judges weak identification with the
weights divided by their mean, so `x$weak` can differ.

## References

White, H. (1982). Maximum likelihood estimation of misspecified models.
*Econometrica*, **50**(1), 1–25.
[doi:10.2307/1912526](https://doi.org/10.2307/1912526)

Zeileis, A. (2006). Object-oriented computation of sandwich estimators.
*Journal of Statistical Software*, **16**(9), 1–16.
[doi:10.18637/jss.v016.i09](https://doi.org/10.18637/jss.v016.i09)

Zeileis, A., Köll, S., & Graham, N. (2020). Various versatile variances:
An object-oriented implementation of clustered covariances in R.
*Journal of Statistical Software*, **95**(1), 1–36.
[doi:10.18637/jss.v095.i01](https://doi.org/10.18637/jss.v095.i01)

## See also

[`vcov.gkwreg`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md),
[`weights.gkwreg`](https://evandeilton.github.io/gkwreg/reference/weights.gkwreg.md),
[`coeftest`](https://rdrr.io/pkg/lmtest/man/coeftest.html).

## Examples

``` r
# Repeated measurements of 31 patients
data(retinal)
fit <- gkwreg(Gas ~ LogT + LogT2 + Level, data = retinal, family = "kw")

# Model-based, robust and clustered standard errors
by_patient <- sandwich::vcovCL(fit, cluster = retinal$ID)
cbind(
  model = sqrt(diag(vcov(fit))),
  robust = sqrt(diag(sandwich::sandwich(fit))),
  by_patient = sqrt(diag(by_patient))
)
#>                        model     robust by_patient
#> alpha:(Intercept) 0.22231634 0.22754171 0.26600937
#> alpha:LogT        0.25035191 0.24594835 0.20406533
#> alpha:LogT2       0.06077045 0.05531632 0.05793702
#> alpha:Level       0.12423888 0.11727757 0.21768761
#> beta:(Intercept)  0.09102833 0.10290523 0.17866638

# z tests with the clustered covariance matrix
if (requireNamespace("lmtest", quietly = TRUE)) {
  lmtest::coeftest(fit, vcov. = by_patient, df = Inf)
}
#> 
#> z test of coefficients:
#> 
#>                    Estimate Std. Error z value  Pr(>|z|)    
#> alpha:(Intercept)  1.687022   0.266009  6.3420 2.269e-10 ***
#> alpha:LogT        -0.246566   0.204065 -1.2083   0.22694    
#> alpha:LogT2       -0.120732   0.057937 -2.0839   0.03717 *  
#> alpha:Level        0.456944   0.217688  2.0991   0.03581 *  
#> beta:(Intercept)  -0.393361   0.178666 -2.2017   0.02769 *  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
