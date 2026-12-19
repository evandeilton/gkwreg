# Print an analysis of deviance table

Prints the table returned by
[`anova.gkwreg`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md).

## Usage

``` r
# S3 method for class 'anova.gkwreg'
print(
  x,
  digits = max(getOption("digits") - 2L, 3L),
  signif.stars = getOption("show.signif.stars", TRUE),
  dig.tst = digits,
  ...
)
```

## Arguments

- x:

  An object of class `"anova.gkwreg"`.

- digits:

  Number of decimal places of the deviances. Default
  `max(getOption("digits") - 2, 3)`.

- signif.stars:

  Logical. If `TRUE`, p-values are marked with significance stars.
  Default `getOption("show.signif.stars", TRUE)`.

- dig.tst:

  Number of significant digits of the p-values. Default `digits`.

- ...:

  Not used.

## Value

The object `x`, invisibly.

## See also

[`anova.gkwreg`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md)
