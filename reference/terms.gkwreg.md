# Terms of a generalized Kumaraswamy regression model

Returns the terms of the model frame of a fitted `"gkwreg"` model, which
cover the response and the variables of all formula parts.

## Usage

``` r
# S3 method for class 'gkwreg'
terms(x, ...)
```

## Arguments

- x:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Not used.

## Value

A terms object. The terms of the formula part of one parameter are
stored in the fit as `x$terms[[parameter]]`.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`formula.gkwreg`](https://evandeilton.github.io/gkwreg/reference/formula.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
terms(fit)
#> yield ~ batch + temp
#> attr(,"variables")
#> list(yield, batch, temp)
#> attr(,"factors")
#>       batch temp
#> yield     0    0
#> batch     1    0
#> temp      0    1
#> attr(,"term.labels")
#> [1] "batch" "temp" 
#> attr(,"order")
#> [1] 1 1
#> attr(,"intercept")
#> [1] 1
#> attr(,"response")
#> [1] 1
#> attr(,".Environment")
#> <environment: 0x5576a54be238>
#> attr(,"predvars")
#> list(yield, batch, temp)
#> attr(,"dataClasses")
#>     yield     batch      temp 
#> "numeric"  "factor" "numeric" 
```
