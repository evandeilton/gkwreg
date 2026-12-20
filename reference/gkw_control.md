# Control parameters for generalized Kumaraswamy regression

Sets the optimizer, the starting values and the output options used by
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

## Usage

``` r
gkw_control(
  method = c("nlminb", "BFGS"),
  start = NULL,
  hessian = TRUE,
  maxit = 500,
  reltol = 1e-10,
  trace = 0,
  silent = TRUE
)

# S3 method for class 'gkw_control'
print(x, ...)
```

## Arguments

- method:

  Character string naming the optimizer: `"nlminb"` (default,
  [`nlminb`](https://rdrr.io/r/stats/nlminb.html)) or `"BFGS"`
  ([`optim`](https://rdrr.io/r/stats/optim.html)). Both use the gradient
  computed by automatic differentiation.

- start:

  Optional named list of starting values for the regression
  coefficients, one numeric vector per modeled parameter (`alpha`,
  `beta`, `gamma`, `delta`, `lambda`), each with one finite value per
  column of that parameter's design matrix. Parameters not named start
  at zero. A name that is not a modeled parameter of the family or a
  vector of the wrong length is an error in `gkwreg`. If `NULL`
  (default), the fit starts at zero and at further points (see the
  Details of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)).
  With `start`, the given point is the only starting point.

- hessian:

  Logical. If `TRUE` (default), standard errors and the
  variance-covariance matrix are computed with
  [`sdreport`](https://rdrr.io/pkg/TMB/man/sdreport.html) from the
  Hessian obtained by automatic differentiation. If `FALSE`, they are
  not computed.

- maxit:

  Positive integer. Maximum number of optimizer iterations. Default 500.
  Passed to `nlminb` as `iter.max` (with `eval.max = 4 * maxit`) and to
  `optim` as `maxit`. With a value below 150, the families `"kw"`,
  `"beta"`, `"ekw"` and `"mc"` are fitted without the search for a
  better maximum (see the Details of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)).

- reltol:

  Relative convergence tolerance on the objective function: a single
  number above `.Machine$double.eps` and at most 0.1. Default `1e-10`.
  Passed to `nlminb` as `rel.tol` and to `optim` as `reltol`.

- trace:

  Non-negative integer. If positive and `silent = FALSE`, the optimizer
  prints its progress. Default 0.

- silent:

  Logical. If `TRUE` (default), no progress messages are printed and
  `trace` is ignored.

- x:

  An object of class `"gkw_control"`.

- ...:

  Currently not used.

## Value

An object of class `"gkw_control"`: a list with the validated components
`method`, `start`, `hessian`, `maxit`, `reltol`, `trace` and `silent`.

## Details

A fit that stops at `maxit` iterations is returned with a warning and
`convergence = FALSE`, unless the point is confirmed as a maximum (see
`convergence` in the Value of
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)).

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`nlminb`](https://rdrr.io/r/stats/nlminb.html),
[`optim`](https://rdrr.io/r/stats/optim.html).

## Examples

``` r
# Default settings
gkw_control()
#> Generalized Kumaraswamy Control Parameters
#> ===========================================
#> 
#> Optimization:
#>   Method:             nlminb 
#>   Max iterations:     500 
#>   Relative tolerance: 1e-10 
#> 
#> Output:
#>   Compute Hessian:    TRUE 
#>   Silent mode:        TRUE 

# BFGS with more iterations
gkw_control(method = "BFGS", maxit = 1000)
#> Generalized Kumaraswamy Control Parameters
#> ===========================================
#> 
#> Optimization:
#>   Method:             BFGS 
#>   Max iterations:     1000 
#>   Relative tolerance: 1e-10 
#> 
#> Output:
#>   Compute Hessian:    TRUE 
#>   Silent mode:        TRUE 

# Point estimates only
gkw_control(hessian = FALSE)
#> Generalized Kumaraswamy Control Parameters
#> ===========================================
#> 
#> Optimization:
#>   Method:             nlminb 
#>   Max iterations:     500 
#>   Relative tolerance: 1e-10 
#> 
#> Output:
#>   Compute Hessian:    FALSE 
#>   Silent mode:        TRUE 

# Optimizer progress
gkw_control(silent = FALSE, trace = 1)
#> Generalized Kumaraswamy Control Parameters
#> ===========================================
#> 
#> Optimization:
#>   Method:             nlminb 
#>   Max iterations:     500 
#>   Relative tolerance: 1e-10 
#> 
#> Output:
#>   Compute Hessian:    TRUE 
#>   Silent mode:        FALSE 
#>   Trace level:        1 

# Starting values for a model with two alpha and one beta coefficient
gkw_control(start = list(alpha = c(0.5, 0.2), beta = 1))
#> Generalized Kumaraswamy Control Parameters
#> ===========================================
#> 
#> Optimization:
#>   Method:             nlminb 
#>   Max iterations:     500 
#>   Relative tolerance: 1e-10 
#> 
#> Output:
#>   Compute Hessian:    TRUE 
#>   Silent mode:        TRUE 
#> 
#> Starting values:
#>   Custom values provided for: alpha, beta 
```
