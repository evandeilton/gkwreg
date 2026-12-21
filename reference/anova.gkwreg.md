# Analysis of deviance for generalized Kumaraswamy regression models

Returns the deviance of one fitted `"gkwreg"` model or compares two or
more nested models by likelihood ratio tests.

## Usage

``` r
# S3 method for class 'gkwreg'
anova(object, ..., test = c("Chisq", "none"))
```

## Arguments

- object:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).

- ...:

  Further `"gkwreg"` objects, fitted to the same response.

- test:

  Character string: `"Chisq"` (default) adds the p-values of the
  likelihood ratio tests, `"none"` omits them.

## Value

An object of class `c("anova.gkwreg", "anova", "data.frame")` with one
row per model and the columns

- `Resid. Df`:

  Number of observations minus number of coefficients.

- `Resid. Dev`:

  Deviance.

- `Df`:

  Difference in the number of coefficients from the previous row
  (several models only).

- `Deviance`:

  Likelihood ratio statistic against the previous row (several models
  only).

- `Pr(>Chi)`:

  P-value (several models and `test = "Chisq"` only).

## Details

The deviance of a model is \\-2\\ times its maximized log-likelihood.
The heading of the table gives the formula and the family of each model.

With several models, the rows are ordered by the number of coefficients
and each model is compared with the one before it. The statistic is
\$\$LR = 2(\ell_1 - \ell_0),\$\$ with \\\ell_0\\ and \\\ell_1\\ the
log-likelihoods of the smaller and of the larger model, referred to the
chi-squared distribution with degrees of freedom equal to the difference
in the number of coefficients.

All models must have the same number of observations, the same case
weights (no weights being weights of 1) and, where the fits store them,
exactly equal response values; otherwise the call is an error.

Two models are taken as nested when

- the modeled parameters of the family of the smaller model are among
  those of the larger model. Every family fixes the parameters it does
  not model at \\\alpha = 1\\, \\\beta = 1\\, \\\gamma = 1\\, \\\delta =
  0\\ and \\\lambda = 1\\, which gives the relations kw in ekw in kkw in
  gkw, kw in bkw in gkw, beta in mc in gkw and beta in bkw;

- each parameter modeled by both has the same link and link scale, and
  the columns of its design matrix in the smaller model lie in the
  column space of its design matrix in the larger model (without stored
  model frames or design matrices, the term labels and intercepts are
  compared);

- a bounded link of a parameter modeled only by the larger model has a
  scale above the value the smaller family fixes.

A comparison gives a warning and `NA` results in three cases: models
with the same number of coefficients (`Deviance` and p-value `NA`);
models that are not nested by the rules above (p-value `NA`); and a
log-likelihood that decreases by more than \\10^{-6}\\ from the smaller
to the larger model, which means that the models are not nested or that
a fit did not reach its maximum (`Deviance` and p-value `NA`). A
decrease of at most \\10^{-6}\\ gives a statistic of 0. With case
weights, these limits are multiplied by the mean of the positive
weights.

A family that fixes \\\delta = 0\\ (kw, ekw) lies on the boundary of the
parameter space of a family that models \\\delta\\; the chi-squared
reference distribution is then conservative.

## References

Wilks, S. S. (1938). The large-sample distribution of the likelihood
ratio for testing composite hypotheses. *The Annals of Mathematical
Statistics*, **9**(1), 60–62.
[doi:10.1214/aoms/1177732360](https://doi.org/10.1214/aoms/1177732360)

## See also

[`lrtest`](https://evandeilton.github.io/gkwreg/reference/lrtest.md),
[`AIC.gkwreg`](https://evandeilton.github.io/gkwreg/reference/AIC.gkwreg.md),
[`logLik.gkwreg`](https://evandeilton.github.io/gkwreg/reference/logLik.gkwreg.md),
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)

## Examples

``` r
data(GasolineYield)
fit1 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
fit2 <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
fit3 <- gkwreg(yield ~ temp, data = GasolineYield, family = "ekw")

anova(fit2)
#> Analysis of Deviance Table
#> 
#> Model: gkwreg(formula = yield ~ batch + temp, data = GasolineYield, 
#> Model:     family = "kw")
#> 
#>   Resid. Df Resid. Dev
#> 1  20.00000 -193.93605
anova(fit1, fit2)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ temp, family = "kw"
#> Model 2: yield ~ batch + temp, family = "kw"
#> 
#>      Resid. Df Resid. Dev Df  Deviance Pr(>Chi)    
#> fit1  29.00000  -80.90259                          
#> fit2  20.00000 -193.93605  9 113.03346  < 1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Nested families: kw against ekw
anova(fit1, fit3)
#> Analysis of Deviance Table
#> 
#> Model 1: yield ~ temp, family = "kw"
#> Model 2: yield ~ temp, family = "ekw"
#> 
#>      Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#> fit1  29.00000  -80.90259                       
#> fit3  28.00000  -80.92918  1  0.02659  0.87046  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```
