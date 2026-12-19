# gkwreg: generalized Kumaraswamy regression models for bounded data

Maximum likelihood regression for responses in the open interval (0, 1)
with the generalized Kumaraswamy distribution and its sub-families
(beta-Kumaraswamy, Kumaraswamy-Kumaraswamy, exponentiated Kumaraswamy,
McDonald, Kumaraswamy and beta). Every modeled parameter has its own
linear predictor and link function.

## Details

The fitting function is
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md),
with settings in
[`gkw_control`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md).
Fitted models have methods for `summary`, `predict`, `residuals`,
`plot`, `anova` and the other standard generics listed in
[`gkwreg`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md).
The distribution functions are in package gkwdist.

## References

Lopes, J. E., & Bonat, W. H. (2026). gkwreg: An R Package for
Generalized Kumaraswamy Regression Models for Bounded Data. *Journal of
Open Source Software*, **11**(117), 8991.
[doi:10.21105/joss.08991](https://doi.org/10.21105/joss.08991)

## See also

Useful links:

- <https://github.com/evandeilton/gkwreg>

- <https://evandeilton.github.io/gkwreg/>

- Report bugs at <https://github.com/evandeilton/gkwreg/issues>

## Author

**Maintainer**: José Evandeilton Lopes <evandeilton@gmail.com>
([ORCID](https://orcid.org/0009-0007-5887-4084))

Authors:

- José Evandeilton Lopes <evandeilton@gmail.com>
  ([ORCID](https://orcid.org/0009-0007-5887-4084))

- Wagner Hugo Bonat ([ORCID](https://orcid.org/0000-0002-0349-7054))
