# Likelihood ratio test for two nested generalized Kumaraswamy regression models

Compares two nested `"gkwreg"` models, fitted to the same response, by a
likelihood ratio test.

## Usage

``` r
lrtest(object, object2)
```

## Arguments

- object, object2:

  Objects of class `"gkwreg"`, in any order; the model with fewer
  coefficients is the restricted one.

## Value

An object of class `"htest"` with components `statistic` (the likelihood
ratio statistic), `parameter` (the degrees of freedom), `p.value`,
`method` and `data.name` (the names of the restricted and of the full
model).

## Details

The statistic is \\LR = 2(\ell_1 - \ell_0)\\, with \\\ell_0\\ and
\\\ell_1\\ the log-likelihoods of the restricted and of the full model,
referred to the chi-squared distribution with degrees of freedom equal
to the difference in the number of coefficients. The requirements on the
two models, and the cases that give a warning and `NA` results, are
those of
[`anova.gkwreg`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md).

## See also

[`anova.gkwreg`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit1 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
fit2 <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
lrtest(fit1, fit2)
#> 
#>  Likelihood Ratio Test for Nested GKw Models
#> 
#> data:  fit1 vs fit2
#> LRT = 113.03, df = 9, p-value < 2.2e-16
#> 
```
