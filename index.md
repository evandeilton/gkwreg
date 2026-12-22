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
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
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
every parameter; the `link` argument selects a bounded link (logit,
probit, cauchy or cloglog) and `link_scale` its upper bound.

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

The model is compiled when the package is installed. Installing from
source requires a C++ toolchain (Rtools on Windows, Xcode Command Line
Tools on macOS); the binary packages from CRAN do not.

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
#> alpha:(Intercept)  2.2770474  0.2060249 11.0523 2.1369e-28
#> alpha:income      -0.0050787  0.0013861 -3.6640 2.4829e-04
#> alpha:persons     -0.1075341  0.0469635 -2.2897 2.2037e-02
#> beta:(Intercept)   9.9004636  1.6006018  6.1855 6.1920e-10
#> beta:persons      -1.0987191  0.3054459 -3.5971 3.2179e-04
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

- [`vignette("gkwreg", package = "gkwreg")`](https://evandeilton.github.io/gkwreg/articles/gkwreg.md),
  *Getting started with gkwreg*: fitting, comparing, predicting, and
  diagnosing a model.
- [`vignette("advanced", package = "gkwreg")`](https://evandeilton.github.io/gkwreg/articles/advanced.md),
  *Advanced regression modeling with gkwreg*: links, tests across
  families, intervals for predicted means, and optimizer settings.
- [Articles](https://evandeilton.github.io/gkwreg/articles/) on the
  package website, including a comparison of gkwreg and betareg on
  simulated and real data.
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
