# Changelog

## gkwreg (development version)

- The model is compiled when the package is installed: fitting needs no
  C++ compiler and the first fit of a session starts immediately. One
  likelihood serves the seven families.
- The default link of `delta` is `"log"`, so `delta` is unbounded;
  estimates change for the families that model `delta` (`beta`, `mc`,
  `kkw`, `bkw`, `gkw`).
- The links are `"log"`, `"logit"`, `"probit"`, `"cauchy"` and
  `"cloglog"`; `"identity"`, `"sqrt"`, `"inverse"` and
  `"inverse-square"` are removed. `link_scale` is the upper bound of a
  parameter with a bounded link and is an error for a parameter with the
  log link.
- Responses are used as given: there is no truncation near 0 and 1, and
  the log-likelihood is accurate for responses next to 0 and 1 and for
  small and large parameters.
- `gkw`, `kkw` and `bkw` fits start from several points, among them the
  fits of their nested families, and keep the best solution. With
  default starts, an intercept in every formula part and links that can
  represent the values a nested family fixes, the log-likelihood of
  `gkw` is not below those of `kkw` and `bkw`.
- [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  warns when a fitted parameter is at the boundary of the parameter
  space (below 1e-6, above 1e6, or 1e30 for `beta`, or at the scale of a
  bounded link); the fit stores `boundary`.
- [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  warns when the standard error of a linear predictor is 20 or more,
  which marks a weakly identified parameter; the fit stores `weak`.
- `predict(newdata = )` gives no warning for a factor that carries a
  contrasts attribute.
- [`vcov()`](https://rdrr.io/r/stats/vcov.html) is exactly symmetric.
- Standard errors use the Hessian computed by automatic differentiation.
- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) compute means,
  variances, parameters, densities, probabilities and quantiles from the
  fitted parameters and **gkwdist**; in-sample results and results for
  the same rows given as `newdata` agree. Fitted means change for `ekw`,
  `mc`, `kkw`, `bkw` and `gkw`.
- `predict(newdata = )` uses the terms, factor levels and contrasts of
  the fit, and missing values follow `na.action`. `type = "link"`
  returns the linear predictors of the modeled parameters.
- `predict(type = "variance")` and Pearson residuals use the variance of
  the fitted distribution.
- Quantile and Cox-Snell residuals are computed on the log scale in both
  tails, without truncation.
- [`residuals()`](https://rdrr.io/r/stats/residuals.html) has the types
  `"response"`, `"quantile"`, `"cox-snell"` and `"pearson"`. The types
  `"deviance"`, `"modified.deviance"`, `"score"` and `"partial"` and the
  arguments `covariate_idx` and `parameter` are removed.
- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) have no
  `family` argument, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) has no
  `type = "deviance"`.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws four
  panels: residuals against the index, residuals against the linear
  predictor, a half-normal plot with a simulated envelope and observed
  against fitted values. `type` accepts every type of
  [`residuals()`](https://rdrr.io/r/stats/residuals.html).
- The leverage and Cook’s distance panels and the argument `sample_size`
  of [`plot()`](https://rdrr.io/r/graphics/plot.default.html) are
  removed.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) has a `seed`
  argument for the envelope and leaves the state of the random number
  generator unchanged; it prints nothing.
- `plot(use_ggplot = TRUE)` returns the list of plots. **ggplot2** and
  **gridExtra** are optional (`Suggests`).
- The package does not import **Rcpp** or link to **RcppArmadillo**.
- [`gkw_control()`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  supports `method = "nlminb"` and `"BFGS"`; other methods are removed.
- [`gkw_control()`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  has the arguments `method`, `start`, `hessian`, `maxit`, `reltol`,
  `trace` and `silent`. `maxit` and `reltol` apply to both optimizers;
  any other argument is an error.
- The default `reltol` is `1e-10`; estimates change in the last digits.
- [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  has no `weights` and `offset` arguments and no `...`; unknown
  arguments are an error. Optimizer settings go in
  `control = gkw_control()`.
- Fits do not store `fit$control`.
- [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  builds one model frame for all formula parts: `subset` is evaluated in
  `data`, and a missing value in a variable of any part drops the row
  for every parameter (or stops under `na.fail`).
- Long formula parts, transformed responses such as `I(a / b)` and `.`
  in any part are supported; `data` may be omitted.
- A response outside (0, 1) and a rank-deficient design matrix (constant
  or collinear columns) are errors; the latter names the parameter.
- A formula with more parts than the family has modeled parameters, and
  an [`offset()`](https://rdrr.io/r/stats/offset.html) term in the
  formula, are errors.
- Starting values in `gkw_control(start = )` that name a parameter the
  family does not model, or have the wrong length, are errors.
- [`update()`](https://rdrr.io/r/stats/update.html) accepts expressions
  evaluated in the data, such as `subset = x1 > 0`.
- Fits store `terms`, `levels` and `contrasts` for every modeled
  parameter.
- [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) and
  [`terms()`](https://rdrr.io/r/stats/terms.html) cover the variables of
  all formula parts, and `model.matrix(fit, part = )` returns the design
  matrix of any modeled parameter.
- `family = "gkw"` maximizes the log-likelihood itself, so
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html), the estimates and their
  standard errors change for this family.
- [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  warns when the optimizer does not converge or the Hessian is not
  positive definite; `se` and `vcov` are `NA` when they cannot be
  computed or the Hessian is not positive definite.
- `convergence` is `FALSE` when the log-likelihood is not finite.
- Fitted values, residuals and stored parameter vectors are evaluated at
  the estimates; in-sample results change slightly.
- `family = "bkw"` fits store `lambda = 1`, so in-sample
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) work for this
  family.
- A partial `link` or `link_scale` list keeps the defaults for unnamed
  parameters; `fit$link` and `fit$link_scale` list every modeled
  parameter.
- [`print()`](https://rdrr.io/r/base/print.html) flags only fits that
  did not converge and labels response residuals and optimizer
  iterations.
- [`summary()`](https://rdrr.io/r/base/summary.html) names interval
  columns as [`confint()`](https://rdrr.io/r/stats/confint.html) does
  (`2.5 %`, `97.5 %`) and the residual summary `Min`, `1Q`, `Median`,
  `Mean`, `3Q`, `Max`.
- `fit$iterations` holds optimizer iterations; `fit$evaluations` holds
  the function and gradient evaluation counts.
- For `family = "gkw"`, `fit$parameter_vectors` holds the fitted
  per-observation parameters, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) use them.
- Removed the `%>%` re-export and the `response()` generic. Use
  `model.response(model.frame(fit))` or `fit$y` to get the response.
- Dropped **magrittr** and **ggpubr** from `Imports` and moved
  **numDeriv** to `Suggests`.
  `plot(..., use_ggplot = TRUE, arrange_plots = TRUE)` arranges panels
  with **gridExtra**.
- Dataset help pages state the dimensions, variable types, factor levels
  and ranges of the data. This changes the pages of `sdac`, `retinal`,
  `WeatherTask` and `LossAversion` in particular. The nine datasets
  shared with **betareg** name that package as their source.
- Removed the help pages of internal helpers.
- [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`lrtest()`](https://evandeilton.github.io/gkwreg/reference/lrtest.md)
  stop when the models differ in the number of observations or in the
  response values. They warn and give no p-value for models that are not
  nested (family, links or linear predictors), for models with the same
  number of coefficients, and when the log-likelihood decreases as
  coefficients are added.
- Estimates outside the parameter space (a parameter that overflows or
  is not positive) give `NA` fitted values, predictions and residuals
  with a warning;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) leaves such
  observations out and stops when no residual is finite.
- The heading of an [`anova()`](https://rdrr.io/r/stats/anova.html)
  table shows the family next to each formula.
- Help pages are shorter reference pages that follow the code, and their
  examples run quickly on the bundled data.
- New vignette
  [`vignette("gkwreg")`](https://evandeilton.github.io/gkwreg/articles/gkwreg.md)
  introduces the model, fitting, model comparison, prediction and
  diagnostics. The simulation study comparing **gkwreg** and **betareg**
  is an article on the package website.

## gkwreg 2.1.18

CRAN release: 2026-08-24

- The vignette reads the Monte Carlo study (3 scenarios x 200
  replications x 4 models) from precomputed summaries in
  `inst/extdata/vignette-simulations.rds`, which shortens the vignette
  build. The generating script is `data-raw/vignette-simulations.R`.
- The illustrative fits in the vignette use a single family and run at
  build time.
- Timings in the simulation study exclude the one-time TMB compilation
  of each family. Scenario 1 reports the Kumaraswamy fit as faster than
  `betareg`.
- Numbers quoted in the vignette text (speed-ups, convergence rates,
  AIC) are computed from the result tables.

------------------------------------------------------------------------

## gkwreg 2.1.17

Maintenance release. No changes to the statistical methods or to the
exported API.

Version 2.1.16 was used for the JOSS review archive on Zenodo and was
never released on CRAN; 2.1.17 is the CRAN update that follows 2.1.14.

### Publication

- The methodology and software are now published in the *Journal of Open
  Source Software*: Lopes and Bonat (2026),
  <https://doi.org/10.21105/joss.08991>.
- Added `inst/CITATION`, so that `citation("gkwreg")` returns the
  peer-reviewed reference, and added that reference to the `Description`
  field.

### Dependencies

- `utils` and `grDevices` are now declared in `Imports`. Both were
  already used via `::`
  ([`utils::modifyList`](https://rdrr.io/r/utils/modifyList.html),
  [`utils::globalVariables`](https://rdrr.io/r/utils/globalVariables.html),
  [`grDevices::dev.hold`](https://rdrr.io/r/grDevices/dev.flush.html),
  [`grDevices::devAskNewPage`](https://rdrr.io/r/grDevices/devAskNewPage.html))
  without being declared.
- The suggested package **betareg** is now used conditionally in the
  vignette and in the comparative test file, as required by the CRAN
  policy on packages listed in `Suggests`.

### Fixed

- Restored genuine UTF-8 characters in the documentation and examples.
  Accented author names and mathematical symbols had regressed to
  literal `<U+XXXX>` escape sequences, affecting the `LossAversion`,
  `ReadingSkills`, `gkwreg`, `anova.gkwreg` and `residuals.gkwreg` help
  pages, the README and the vignette.
- Normalized `DESCRIPTION`, `LICENSE`, `NAMESPACE` and all package
  sources to LF line endings.
- Restored `LICENSE` to the two-line DCF stub that
  `License: MIT + file LICENSE` requires. It had been replaced by the
  full MIT text, which `R CMD check` reports as “License stub is invalid
  DCF”. The full text remains in `LICENSE.md` for GitHub.
- Fixed a typo in
  [`utils::globalVariables()`](https://rdrr.io/r/utils/globalVariables.html),
  where `"dkw dmc"` was a single string instead of two separate entries.

### Packaging

- The knitr cache directory of the vignette is no longer under version
  control and no longer reaches the source tarball; the vignette is
  always rebuilt from scratch.
- Tightened `.Rbuildignore` and `.gitignore` so that build artifacts,
  session files and cache directories cannot leak into the tarball.

### Documentation

- README: added the JOSS badge, removed a stale BibTeX block that
  advertised an outdated version and omitted the second author, and
  fixed the author footer, which was being rendered as a broken table.
- Reworked the `pkgdown` site (light theme, KaTeX math rendering).

------------------------------------------------------------------------

## gkwreg 2.1.14

CRAN release: 2026-01-09

### Fixed

- **clang-san runtime error (integer overflow).** Fixed a
  `static_cast<int>` overflow in the cache-key generation used by the
  TMB models. A `safe_int_cast()` helper now prevents undefined behavior
  when distribution parameters reach extreme values during optimization.
  Affects `gkwreg.cpp`, `bkwreg.cpp`, `kkwreg.cpp`, `ekwreg.cpp`,
  `mcreg.cpp` and `kwreg.cpp`.

------------------------------------------------------------------------

## gkwreg 2.1.13

### CRAN Resubmission

Addresses all remaining issues for CRAN acceptance after archival on
2025-11-30.

#### Fixed

- Added `inst/WORDLIST` with ‘Kumaraswamy’ to resolve spelling NOTE
- Added `skip_on_cran()` to all test files to reduce check time from
  18min to ~9min
- Added `cran-comments.md` documenting changes since archival (excluded
  from build via .Rbuildignore)

#### Confirmed

- Cache policy now fully compliant: uses only
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html) for
  session-specific TMB DLL cache
- All `~/.cache/gkwreg` usage completely removed (fixed in v2.1.11)
- Check time now under 10 minutes

------------------------------------------------------------------------

## gkwreg 2.1.12

### CRAN Compliance Fixes

This release addresses all issues that led to package archival on
2025-11-30.

#### Fixed

- **CRITICAL**: Removed `RcppArmadillo` and `RcppEigen` from `Imports`
  field in DESCRIPTION (they remain in `LinkingTo` only, as they are
  used solely for C++ compilation)
- Added single quotes around technical term ‘Kumaraswamy’ in DESCRIPTION
- Removed unnecessary `@import RcppArmadillo` roxygen directive
- Regenerated NAMESPACE to reflect correct imports

#### Note

The cache policy violation (`~/.cache/gkwreg`) reported in version 2.1.6
was already fixed in version 2.1.11. The package now uses ONLY
[`tempdir()`](https://rdrr.io/r/base/tempfile.html) for session-specific
temporary cache, fully complying with CRAN policies.

## gkwreg 2.1.4

#### Minors and documentation

- Fixed the link to the LICENSE.md file.
- Corrected the bold-faced sentences in paper.md.
- Added contribution guidelines.
- Fix README.md equations and other small text issues

Other changes:

- Added new subsections: Distributional Regression Framework and Model
  Diagnostics in paper.md. This makes the paper more comprehensive.
- Removed mentions of the distribution family, as those implementations
  are now in the new package “gkwdisst”.

## gkwreg 2.1.1

CRAN release: 2025-11-15

## gkwreg 2.1.0

#### Comparative Testing

- **Introduced a dedicated comparative test suite** to validate
  `gkwreg`’s beta family implementation against the reference `betareg`
  package, ensuring numerical accuracy and reliability.

- **Confirmed statistical equivalence** despite different internal
  parameterizations. Tests demonstrate that `gkwreg`’s shape-based
  (`gamma`, `delta+1`) approach produces equivalent statistical models
  to `betareg`’s mean-precision (`mu`, `phi`) approach.

- **Validated key outputs**, showing that log-likelihood, AIC/BIC,
  fitted values, and predictions are virtually identical between the two
  packages when fitting the same beta regression model.

- **Successfully benchmarked `gkwreg` with `family = "beta"`** as a
  robust and reliable alternative for beta regression, yielding the same
  inferential conclusions as the established `betareg` package.

- **Verified consistency across multiple scenarios**, including
  controlled simulations with known parameters and real-world datasets
  (`GasolineYield`, `FoodExpenditure`), ensuring robust performance in
  diverse modeling contexts.

## gkwreg 2.0.0

### Major Changes

#### Package Restructuring

- **Complete package reformulation** following JOSS reviewer feedback to
  reduce complexity and improve maintainability.

- **Distribution functions moved to separate package** `gkwdist`: All
  `d*`, `p*`, `q*`, `r*` density/CDF/quantile/random generation
  functions have been extracted to the companion package `gkwdist` for
  cleaner namespace and reduced dependencies. The `gkwreg` package now
  focuses exclusively on regression modeling.

- **Univariate fitting functions removed**: `gkwfit()`, `gkwgof()`, and
  `gkwfitall()` have been removed to maintain package focus on
  regression. Users needing univariate distribution fitting should use
  the `gkwdist` package directly or standard MLE approaches.

#### Simplified Interface

- **Introduced
  [`gkw_control()`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)**:
  All technical/optimization parameters (method, start, fixed, hessian,
  maxit, tolerances, etc.) are now consolidated in a dedicated control
  function following the
  [`glm.control()`](https://rdrr.io/r/stats/glm.control.html) design
  pattern. This dramatically simplifies the main
  [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  interface.

- **Removed arguments violating separation of concerns** from
  [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md):

  - `plot` argument removed (use
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
    instead)
  - `conf.level` argument removed (use
    [`confint()`](https://rdrr.io/r/stats/confint.html) method instead)
  - `profile`, `submodels`, `npoints` arguments removed (focused
    functionality)

- **Streamlined
  [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  signature**: Reduced from 15+ arguments to ~12 core arguments, with
  technical options delegated to `control`.

#### Complete S3 Method Implementation

- **Standard methods suite**: Implemented complete S3 methods following
  R conventions:
  - [`print.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/print.gkwreg.md),
    [`summary.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md),
    [`print.summary.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/print.summary.gkwreg.md)
  - [`coef.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/coef.gkwreg.md),
    [`vcov.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md),
    [`fitted.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md)
  - [`logLik.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/logLik.gkwreg.md),
    [`AIC.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/AIC.gkwreg.md),
    [`BIC.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/BIC.gkwreg.md),
    [`nobs.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/nobs.gkwreg.md)
  - [`confint.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md),
    [`residuals.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md),
    [`predict.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)
  - [`anova.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md),
    [`print.anova.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/print.anova.gkwreg.md),
    [`lrtest()`](https://evandeilton.github.io/gkwreg/reference/lrtest.md)

#### Enhanced Diagnostics

- **Comprehensive
  [`plot.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)
  method** with 6 diagnostic plot types:

  1.  Residuals vs Observation Indices
  2.  Cook’s Distance
  3.  Generalized Leverage vs Fitted Values
  4.  Residuals vs Linear Predictor
  5.  Half-Normal Plot with Simulated Envelope
  6.  Predicted vs Observed Values

- **Dual graphics system support**: Base R graphics (default) or ggplot2
  with automatic grid arrangement via `gridExtra`/`ggpubr`.

- **Advanced customization**: Named-list interface for plot captions
  (partial customization without repeating all titles), theme control,
  sampling for large datasets.

#### Powerful Prediction

- **[`predict.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)
  with 9 prediction types**:
  - `"response"`, `"variance"`, `"link"`, `"parameter"`
  - Individual parameters: `"alpha"`, `"beta"`, `"gamma"`, `"delta"`,
    `"lambda"`
  - Distribution functions: `"density"`, `"probability"`, `"quantile"`
- **Element-wise and vectorized modes**: Flexible evaluation via
  `elementwise` argument for CDF/PDF/quantile calculations.

#### Model Comparison Tools

- **Likelihood ratio tests**:
  [`anova.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md)
  for comparing nested models with automatic ordering and chi-squared
  tests; dedicated
  [`lrtest()`](https://evandeilton.github.io/gkwreg/reference/lrtest.md)
  function for pairwise comparisons.

- **Information criteria**:
  [`AIC.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/AIC.gkwreg.md)
  and
  [`BIC.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/BIC.gkwreg.md)
  with multi-model comparison support returning data frames.

#### Documentation Improvements

- **Extensive Roxygen documentation** for all exported functions with
  detailed examples, mathematical formulas, and usage guidance.

- **Updated README.md** with comprehensive feature overview, quick start
  guide, advanced examples, and ecosystem comparison table.

- **NULL default intelligent behavior**: Several arguments default to
  `NULL` triggering smart auto-configuration (e.g., `sub.caption`,
  `ask`, `theme_fn` in
  [`plot.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)).

### Testing Framework

#### Comprehensive Test Suite Added

The package now includes a robust testing framework with **1000+ unit
tests** covering all major functionalities:

##### Core Function Testing

- **[`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)**:
  20 tests for model fitting, parameter estimation, formula handling,
  all distribution families, link functions, and convergence
- **[`predict.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)**:
  10 tests for predictions, including response means, densities, CDFs,
  quantiles, and parameter extraction
- **[`residuals.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md)**:
  10 tests for all residual types (response, Pearson, deviance,
  quantile, standardized, working, partial)
- **[`fitted.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md)**:
  10 tests for fitted value extraction and validation

##### S3 Methods Testing

- **[`anova.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md)**:
  45 tests for model comparisons, likelihood ratio tests, and nested
  model hierarchies
- **Print methods**: Tests for
  [`print.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/print.gkwreg.md)
  and
  [`print.summary.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/print.summary.gkwreg.md)
- **Accessor methods**: Tests for
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html)
- **Summary method**: Tests for
  [`summary.gkwreg()`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md)
  including coefficient tables, confidence intervals, and fit statistics

##### Test Coverage Includes

- ll 7 distribution families (GKw, BKw, KKw, EKw, MC, Kw, Beta)
- Different link functions and scales
- Edge cases and boundary conditions
- Missing data handling (NA)
- Subset and weight specifications
- Large dataset performance
- Error handling and input validation
- Statistical correctness verification
- Numerical accuracy checks

##### Testing Framework

- Built with `testthat` package
- Uses simulated data from `gkwdist` package
- Tests with real datasets (GasolineYield, FoodExpenditure)
- Reproducible with fixed random seeds

### Minor Improvements

- **Link scaling support**: Added `link_scale` argument to
  [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  for controlling transformation intensity.

- **Performance optimizations**: Intelligent caching, sampling support
  for diagnostics on large datasets, optional Hessian computation.

------------------------------------------------------------------------

**Breaking Changes**: Version 2.0.0 introduces breaking changes. Code
using `gkwfit()`, `gkwgof()`, `gkwfitall()`, or distribution functions
(`dgkw()`, etc.) must be updated to use the `gkwdist` package or the new
[`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
interface with
[`gkw_control()`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md).
