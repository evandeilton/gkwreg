## Submission summary

This is an update of **gkwreg**, currently on CRAN as version 2.1.18. It
changes the estimation engine, the supported links and several methods; the
complete list is in `NEWS.md`. In short:

* The likelihood is one TMB model in `src/`, compiled when the package is
  installed (`NeedsCompilation: yes`, `LinkingTo: RcppEigen, TMB`). Fitting
  needs no compiler at run time.
* The links are `"log"`, `"logit"`, `"probit"`, `"cauchy"` and `"cloglog"`;
  the default link of `delta` is `"log"`. Other links are removed.
* Responses are used as given, without truncation near 0 and 1.
* `gkwreg()`, `gkw_control()`, `predict()`, `residuals()` and `plot()` have
  fewer arguments and options; removed ones are errors.
* `fitted()`, `predict()` and `residuals()` are computed from the fitted
  parameters with **gkwdist**.
* **Rcpp** and **RcppArmadillo** are not used.

## Test environments

* Local: Linux x86_64 (Ubuntu-based), R 4.6.1 -- `R CMD check --as-cran`
* GitHub Actions:
  - Ubuntu 26.04, R-release
  - Ubuntu 26.04, R-devel
  - Ubuntu 26.04, R-oldrel-1
  - macOS 26 (arm64), R-release
  - Windows Server 2025, R-release

## R CMD check results

0 errors | 0 warnings | 1 note

The note is `Version contains large components (2.1.18.9000)`: the
development version number.

A source install compiles one TMB model. On Linux the installed size is
dominated by the debug symbols of the shared library (`libs`); the stripped
library is about 1 MB.

The tests run during `R CMD check` without `skip_on_cran()`.

## Downstream dependencies

There are no reverse dependencies on CRAN.
