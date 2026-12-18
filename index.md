# gkwreg ![gkwreg logo](reference/figures/gkwreg.png)

gkwreg fits regression models for continuous responses in the open
interval (0, 1), such as proportions, rates, and indices, using the
Generalized Kumaraswamy (GKw) family of distributions. Each distribution
parameter can have its own linear predictor and link function. Models
are estimated by maximum likelihood with
[TMB](https://CRAN.R-project.org/package=TMB), and fitted objects work
with the usual methods
([`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`anova()`](https://rdrr.io/r/stats/anova.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html)).

## Families

[`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
supports the five-parameter GKw distribution and six special cases,
selected with the `family` argument:

| `family` | Distribution | Modeled parameters | Fixed parameters |
|:---|:---|:---|:---|
| `"gkw"` | Generalized Kumaraswamy | alpha, beta, gamma, delta, lambda | none |
| `"bkw"` | Beta-Kumaraswamy | alpha, beta, gamma, delta | lambda = 1 |
| `"kkw"` | Kumaraswamy-Kumaraswamy | alpha, beta, delta, lambda | gamma = 1 |
| `"ekw"` | Exponentiated Kumaraswamy | alpha, beta, lambda | gamma = 1, delta = 0 |
| `"mc"` | McDonald | gamma, delta, lambda | alpha = 1, beta = 1 |
| `"kw"` | Kumaraswamy | alpha, beta | gamma = 1, delta = 0, lambda = 1 |
| `"beta"` | Beta | gamma, delta | alpha = 1, beta = 1, lambda = 1 |

With `family = "beta"`, the response follows a Beta distribution with
`shape1 = gamma` and `shape2 = delta + 1`. The default link is log for
`alpha`, `beta`, `gamma`, and `lambda`, and a logit scaled to (0, 10)
for `delta`; use the `link` and `link_scale` arguments to change them.

## Installation

Install the released version from CRAN:

``` r

install.packages("gkwreg")
```

Or the development version from GitHub:

``` r

# install.packages("pak")
pak::pak("evandeilton/gkwreg")
```

The model for each family is a TMB template that is compiled the first
time that family is fitted in an R session. A C++ toolchain is therefore
required (Rtools on Windows, Xcode Command Line Tools on macOS), and the
first fit of a family takes longer than later ones.

## Usage

The formula has one right-hand side part per modeled parameter,
separated by `|` and given in the order in which the family’s parameters
are listed in the table above. Trailing parts may be omitted and then
get an intercept-only predictor; use `1` for an intercept-only part in
the middle. The example fits Kumaraswamy regressions to the share of
household income spent on food in the `FoodExpenditure` data, with and
without a covariate in the `beta` part.

``` r

library(gkwreg)

food <- transform(FoodExpenditure, share = food / income)

# alpha depends on income and household size; beta is constant
fit0 <- gkwreg(share ~ income + persons, data = food, family = "kw")

# beta also depends on household size
fit1 <- gkwreg(share ~ income + persons | persons, data = food, family = "kw")

coef(summary(fit1))
#>                     Estimate Std. Error z value   Pr(>|z|)
#> alpha:(Intercept)  2.2770474  0.2024850 11.2455 2.4368e-29
#> alpha:income      -0.0050787  0.0013818 -3.6754 2.3751e-04
#> alpha:persons     -0.1075341  0.0471248 -2.2819 2.2495e-02
#> beta:(Intercept)   9.9004636  1.6260603  6.0886 1.1389e-09
#> beta:persons      -1.0987191  0.3101405 -3.5426 3.9613e-04
```

Both parameters use the default log link, so the coefficients are on the
log scale of `alpha` and `beta`. Nested fits are compared with a
likelihood ratio test and information criteria:

``` r

lrtest(fit0, fit1)
#> 
#>  Likelihood Ratio Test for Nested GKw Models
#> 
#> data:  fit0 vs fit1
#> LRT = 8.47, df = 1, p-value = 0.0036

AIC(fit0, fit1)
#>      df     AIC
#> fit0  4 -83.537
#> fit1  5 -90.010
```

[`residuals()`](https://rdrr.io/r/stats/residuals.html) returns response
(default), quantile, Cox-Snell and Pearson residuals, and `plot(fit1)`
draws diagnostic plots, including a half-normal plot of the residuals
with a simulated envelope.

## Learn more

- [Beta Regression vs Kumaraswamy-Based Models for Bounded
  Data](https://evandeilton.github.io/gkwreg/articles/gkwreg-vs-betareg.html),
  a simulation-based comparison, also available as
  [`vignette("gkwreg-vs-betareg", package = "gkwreg")`](https://evandeilton.github.io/gkwreg/articles/gkwreg-vs-betareg.md).
- [Function
  reference](https://evandeilton.github.io/gkwreg/reference/index.html)
  on the package website.
- [`?gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  for the model specification, families, and link functions;
  [`?gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  for optimizer settings and starting values.
- [`?residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md)
  and
  [`?plot.gkwreg`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)
  for residuals and diagnostics.
- [gkwdist](https://CRAN.R-project.org/package=gkwdist), the companion
  package with density, distribution, quantile, and random generation
  functions for the same families.

## Citation

If you use gkwreg in published work, please cite:

> Lopes, J. E., & Bonat, W. H. (2026). gkwreg: An R Package for
> Generalized Kumaraswamy Regression Models for Bounded Data. *Journal
> of Open Source Software*, 11(117), 8991.
> <https://doi.org/10.21105/joss.08991>

A BibTeX entry is available from `citation("gkwreg")`.

## Getting help and contributing

Report bugs and request features on the [issue
tracker](https://github.com/evandeilton/gkwreg/issues). Contributions
are welcome; see the [contributing
guide](https://github.com/evandeilton/gkwreg/blob/main/CONTRIBUTING.md)
and the [code of
conduct](https://github.com/evandeilton/gkwreg/blob/main/CODE_OF_CONDUCT.md).
