# Print the summary of a generalized Kumaraswamy regression model

Prints the object returned by
[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md):
family, call, residual summary, coefficient table, confidence intervals,
links, means of the fitted parameters, fit statistics and convergence
status.

## Usage

``` r
# S3 method for class 'summary.gkwreg'
print(
  x,
  digits = max(3, getOption("digits") - 3),
  signif.stars = getOption("show.signif.stars"),
  ...
)
```

## Arguments

- x:

  An object of class `"summary.gkwreg"`.

- digits:

  Number of significant digits. Default
  `max(3, getOption("digits") - 3)`.

- signif.stars:

  Logical. If `TRUE`, p-values are marked with significance stars.
  Default `getOption("show.signif.stars")`.

- ...:

  Not used.

## Value

The object `x`, invisibly.

## See also

[`summary.gkwreg`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
[`printCoefmat`](https://rdrr.io/r/stats/printCoefmat.html)
