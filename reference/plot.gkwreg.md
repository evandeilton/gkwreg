# Diagnostic plots for generalized Kumaraswamy regression models

Draws up to four diagnostic panels for a fitted `"gkwreg"` model:
residuals against the observation index and against the linear
predictor, a half-normal plot of the absolute residuals with a simulated
envelope, and the observed response against the fitted mean.

## Usage

``` r
# S3 method for class 'gkwreg'
plot(
  x,
  which = 1:4,
  type = c("quantile", "pearson", "cox-snell", "response"),
  caption = NULL,
  main = "",
  sub.caption = "",
  nsim = 100,
  level = 0.9,
  seed = NULL,
  use_ggplot = FALSE,
  arrange_plots = FALSE,
  theme_fn = NULL,
  save_diagnostics = FALSE,
  ask = prod(par("mfcol")) < length(which) && grDevices::dev.interactive(),
  ...
)
```

## Arguments

- x:

  An object of class `"gkwreg"`, the result of
  [`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
  fitted with `y = TRUE` or `model = TRUE` (the defaults).

- which:

  Integer vector with the panels to draw, a subset of `1:4` (default,
  all panels); see ‘Details’.

- type:

  Character string, the type of residual, as in
  [`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md):
  `"quantile"` (default), `"pearson"`, `"cox-snell"` or `"response"`.

- caption:

  Panel titles. `NULL` (default) uses `"Residuals vs index"`,
  `"Residuals vs linear predictor"`, `"Half-normal plot"` and
  `"Observed vs fitted"`. Otherwise a character vector or list, either
  with four unnamed titles or with titles named by the panel numbers
  they replace, such as `c("3" = "Envelope")`.

- main:

  Character string placed before every panel title, separated by
  `" - "`. Default `""` (nothing).

- sub.caption:

  Character string drawn under every panel title (as the subtitle with
  ggplot2). Default `""` (nothing); `NULL` uses the model call.

- nsim:

  Number of simulated response vectors of the envelope. Default `100`.

- level:

  Pointwise coverage of the envelope, in (0, 1). Default `0.90`.

- seed:

  `NULL` (default) or a single number passed to
  [`set.seed`](https://rdrr.io/r/base/Random.html) before the envelope
  is simulated; `NULL` simulates from the current state of the random
  number generator. The state of the session is the same before and
  after the call, so repeated calls give the same envelope until other
  random numbers are drawn.

- use_ggplot:

  Logical. If `FALSE` (default) the panels are drawn with base graphics;
  if `TRUE` with ggplot2, which must be installed.

- arrange_plots:

  Logical, for `use_ggplot = TRUE` only. If `TRUE`, the panels are drawn
  on one page in a grid of two columns with gridExtra, which must be
  installed. If `FALSE` (default), each panel is printed on its own
  page.

- theme_fn:

  A ggplot2 theme function, for `use_ggplot = TRUE` only. `NULL`
  (default) uses
  [`ggplot2::theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html).

- save_diagnostics:

  Logical. If `TRUE`, the data of the panels are returned; see ‘Value’.
  Default `FALSE`.

- ask:

  Logical, for base graphics only: ask before each new page? The default
  is `TRUE` when the panels do not fit in the layout of an interactive
  device, as in [`plot.lm`](https://rdrr.io/r/stats/plot.lm.html).

- ...:

  Arguments of
  [`plot.default`](https://rdrr.io/r/graphics/plot.default.html) and
  graphical parameters ([`par`](https://rdrr.io/r/graphics/par.html))
  for every panel of the base graphics, such as `pch`, `col`, `cex` or
  `xlab`; the font `family` is not accepted. Any other argument is an
  error, and so is any argument here with `use_ggplot = TRUE`.

## Value

Invisibly, `x` with base graphics and, with `use_ggplot = TRUE`, the
list of `ggplot` objects of the requested panels, named `"index"`,
`"linpred"`, `"half_normal"` and `"observed"`.

With `save_diagnostics = TRUE` the panels are drawn and the value is
instead, invisibly, a list with

- `data`:

  A data frame with one row per observation with positive weight and the
  columns `index` (row number in the fit), `y` (observed response),
  `fitted` (fitted mean) and `resid` (residual); `linpred` (linear
  predictor of the first modeled parameter) when the fit stores its
  model frame or design matrices; and, when panel 3 is requested,
  `hn_quantile` (half-normal quantile at the rank of the absolute
  residual), `hn_lower`, `hn_median` and `hn_upper` (envelope and median
  at that rank).

- `type`:

  The residual type.

- `level`, `nsim`:

  The settings of the envelope.

- `plots`:

  The list of `ggplot` objects, with `use_ggplot = TRUE` only.

## Details

The residuals are `residuals(x, type = type)` and the fitted means are
`fitted(x)`. Observations without a finite residual are left out of the
panels, with a warning; the call is an error when no residual is finite.
Observations with zero weight are left out of every panel; the others
count once each, whatever their weight.

**Panel 1** shows the residuals against the observation index, with a
horizontal line at zero and a
[`lowess`](https://rdrr.io/r/stats/lowess.html) curve. Trends point to
dependence on the order of the data.

**Panel 2** shows the residuals against the linear predictor of the
first modeled parameter of the family, with a line at zero and a lowess
curve. Curvature points to a misspecified predictor or link. This panel
needs the design of the fit (`model = TRUE` or `x = TRUE`).

**Panel 3** shows the ordered absolute residuals against the half-normal
quantiles \\\Phi^{-1}\\(i + n - 1/8) / (2n + 1/2)\\\\, \\i = 1, \ldots,
n\\, with a simulated envelope. `nsim` response vectors are drawn from
the fitted distributions, their residuals of the same type are computed
at the fitted parameters (the model is not refitted) and their absolute
values are ordered within each simulation. The envelope is, at each
rank, the `(1 - level) / 2` and `(1 + level) / 2` quantiles
([`quantile`](https://rdrr.io/r/stats/quantile.html), type 7) across
simulations, and the reference curve is the median. The envelope is
pointwise: it covers the simulated absolute residual of each rank with
probability `level`. The responses are simulated by inversion, \\y^\* =
F_i^{-1}(u)\\ with uniform \\u\\; quantile and Cox-Snell residuals of
\\y^\*\\ are \\\Phi^{-1}(u)\\ and \\-\log(1 - u)\\.

**Panel 4** shows the observed response against the fitted mean, with
the identity line and a lowess curve.

## References

Atkinson, A. C. (1985). *Plots, Transformations and Regression*. Oxford
University Press.

Dunn, P. K., & Smyth, G. K. (1996). Randomized Quantile Residuals.
*Journal of Computational and Graphical Statistics*, **5**(3), 236-244.

## See also

[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
[`residuals.gkwreg`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md),
[`fitted.gkwreg`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md)

## Examples

``` r
data(FoodExpenditure)
fit <- gkwreg(I(food / income) ~ income + persons | persons,
  data = FoodExpenditure, family = "kw"
)

op <- par(mfrow = c(2, 2))
plot(fit, seed = 1)

par(op)

# Half-normal plot of Pearson residuals with a 95% envelope
plot(fit, which = 3, type = "pearson", level = 0.95, seed = 1)


# Data of the panels
diag <- plot(fit, seed = 1, save_diagnostics = TRUE)




head(diag$data)
#>   index         y    fitted      resid  linpred hn_quantile  hn_lower hn_median
#> 1     1 0.2560663 0.2339555  0.4554479 1.852218   0.4624051 0.2928201 0.4611517
#> 2     2 0.2023231 0.2781549 -0.8932615 1.321381   0.9226126 0.7443192 0.9743852
#> 3     3 0.2911260 0.2335333  1.0402041 1.575174   1.0280601 0.8395526 1.0572763
#> 4     4 0.1898036 0.2956992 -1.6646549 1.755610   1.5509443 1.2686678 1.6015345
#> 5     5 0.1619337 0.3091532 -1.6845244 1.410664   1.6707491 1.3422601 1.7427519
#> 6     6 0.3682923 0.2999577  1.1799179 1.767621   1.2834159 1.0854290 1.3211550
#>    hn_upper
#> 1 0.6844588
#> 2 1.2175566
#> 3 1.4119889
#> 4 2.0049239
#> 5 2.1739369
#> 6 1.6647771
```
