# Advanced regression modeling with gkwreg

This vignette shows the arguments of
[`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
and its methods beyond the basic workflow of
[`vignette("gkwreg")`](https://evandeilton.github.io/gkwreg/articles/gkwreg.md):
a linear predictor for each parameter, link functions and their bounds,
tests across families, intervals for predicted means, robust standard
errors, predictions of the whole distribution, optimizer settings,
custom diagnostics and missing values.

``` r

library(gkwreg)
```

## One linear predictor per parameter

`LossAversion` has the share of tokens that school students, alone or in
teams of two, invested in a lottery. The response must lie in the open
interval (0, 1), so `subset` leaves out the shares equal to 0 or 1, and
the results refer to players who invested some of the tokens but not
all.

The parts of the formula, separated by `|`, follow the order of the
parameters of the family. In the Kumaraswamy family the first part is
for \alpha and the second for \beta. Each part accepts the usual formula
operators:

``` r

data(LossAversion)

loss <- gkwreg(
  invest ~ grade * (arrangement + age) + male | arrangement + male + grade,
  data = LossAversion, subset = invest > 0 & invest < 1, family = "kw"
)
coef(loss)
#>                alpha:(Intercept)                 alpha:grade10-12 
#>                      -0.60010284                      -1.13226133 
#>            alpha:arrangementteam                        alpha:age 
#>                       0.47009907                       0.07404104 
#>                    alpha:maleyes alpha:grade10-12:arrangementteam 
#>                      -0.09527939                       0.28237827 
#>             alpha:grade10-12:age                 beta:(Intercept) 
#>                       0.05369762                       0.72543543 
#>             beta:arrangementteam                     beta:maleyes 
#>                       0.24939942                      -0.51361732 
#>                  beta:grade10-12 
#>                       0.20702497
```

[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) returns
the design matrix of one parameter, chosen with `part`:

``` r

head(model.matrix(loss, part = "beta"), 3)
#>   (Intercept) arrangementteam maleyes grade10-12
#> 1           1               1       1          0
#> 2           1               1       1          0
#> 3           1               1       1          0
```

`contrasts` changes the coding of the factors. With sum-to-zero
contrasts the coefficients have another meaning, but the model is the
same:

``` r

loss_sum <- update(loss,
  contrasts = list(grade = "contr.sum", arrangement = "contr.sum")
)
c(treatment = logLik(loss), sum = logLik(loss_sum))
#> treatment       sum 
#>   72.8645   72.8645
all.equal(fitted(loss), fitted(loss_sum), tolerance = 1e-5)
#> [1] TRUE
```

## Curves and new data

`retinal` has the proportion of gas that remains in the eye after
surgery, measured several times in each of 31 patients. The data set
includes the logarithm of time and its square. A natural spline is an
alternative to the quadratic trend:

``` r

data(retinal)

quadratic <- gkwreg(Gas ~ LogT + LogT2 + Level | LogT + Level,
  data = retinal, family = "kw"
)
spline <- gkwreg(Gas ~ splines::ns(LogT, 3) + Level | LogT + Level,
  data = retinal, family = "kw"
)
AIC(quadratic, spline)
#>           df       AIC
#> quadratic  7 -236.7587
#> spline     8 -236.3246
```

The two trends have nearly the same AIC. The knots and the basis of the
fit are reused for new data, so predictions need only the original
variables:

``` r

grid <- data.frame(Time = 1:60, Level = 0)
grid$LogT <- log(grid$Time)
grid$LogT2 <- grid$LogT^2

plot(Gas ~ Time, data = retinal, col = "gray60", pch = 16, cex = 0.7,
     xlab = "Time", ylab = "Proportion of gas")
lines(grid$Time, predict(quadratic, newdata = grid), lwd = 2)
lines(grid$Time, predict(spline, newdata = grid), lwd = 2, lty = 2)
legend("topright", c("quadratic", "spline"), lwd = 2, lty = 1:2, bty = "n")
```

![](advanced_files/figure-html/retinal-curve-1.png)

The model treats all measurements as independent. Measurements of one
patient are not, so standard errors, tests and information criteria for
these data are only indicative.

## Choosing a link

The default link is the logarithm, which leaves a parameter unbounded
above. The links `"logit"`, `"probit"`, `"cauchy"` and `"cloglog"` keep
it between 0 and an upper bound. A single name sets the link of all
modeled parameters, and a named list sets only some of them:

``` r

fits <- list(
  log = quadratic,
  logit = update(quadratic, link = "logit"),
  probit = update(quadratic, link = "probit"),
  cauchy = update(quadratic, link = "cauchy"),
  cloglog = update(quadratic, link = "cloglog"),
  `log, cauchy` = update(quadratic, link = list(beta = "cauchy"))
)
sort(sapply(fits, AIC))
#> log, cauchy      cauchy         log     cloglog       logit      probit 
#>   -251.6074   -250.4130   -236.7587   -235.7327   -234.7667   -232.6965
```

The Cauchy link for \beta lowers the AIC by 14.8 units. Whether this
helps with new patients is another question. The next code leaves out
one patient at a time and adds up the log density of the observations
left out:

``` r

score <- function(link) {
  by(retinal, retinal$ID, function(eye) {
    fit <- gkwreg(Gas ~ LogT + LogT2 + Level | LogT + Level,
      data = retinal[retinal$ID != eye$ID[1], ], family = "kw", link = link,
      control = gkw_control(hessian = FALSE)
    )
    sum(log(predict(fit, eye, type = "density", at = eye$Gas,
                    elementwise = TRUE)))
  })
}
gain <- c(score(list(beta = "cauchy"))) - c(score("log"))
c(gain = sum(gain), se = sd(gain) * sqrt(length(gain)))
#>      gain        se 
#> 10.397013  7.536429
```

The gain is 1.4 standard errors above zero, so these data do not settle
the choice of link. The coefficients of different links are not
comparable; compare fitted means or other predictions instead.

## The bound of a bounded link

`link_scale` is the upper bound of a parameter with a bounded link, 10
by default. The bound is part of the model, not a tuning detail:

``` r

scales <- c(5, 10, 20, 50)
by_scale <- lapply(scales, function(s) {
  update(quadratic,
    link = list(beta = "cauchy"), link_scale = list(beta = s)
  )
})
data.frame(
  scale = scales,
  AIC = sapply(by_scale, AIC),
  largest_beta = sapply(by_scale, function(f) max(predict(f, type = "beta")))
)
#>   scale       AIC largest_beta
#> 1     5 -244.5312     3.719485
#> 2    10 -251.6074     7.829872
#> 3    20 -258.2494    17.329943
#> 4    50 -264.4149    46.935290
```

When the largest fitted value is close to the bound, the bound restricts
the fit. Here the largest \beta follows the bound and the AIC keeps
falling, so the data do not determine a bound in this range. A bounded
link is most useful when a bound is known in advance; otherwise the log
link has no bound to choose.

## Tests across families

The Kumaraswamy model is the exponentiated Kumaraswamy model with
\lambda = 1, which in turn is nested in the Kumaraswamy-Kumaraswamy
model. [`anova()`](https://rdrr.io/r/stats/anova.html) accepts several
nested fits and orders them by number of coefficients:

``` r

data(StressAnxiety)

kw <- gkwreg(anxiety ~ stress | stress, data = StressAnxiety, family = "kw")
ekw <- update(kw, family = "ekw")
kkw <- update(kw, family = "kkw")
#> Warning: Estimates at the boundary of the parameter space (delta).
#>   Estimates and inference may be unreliable.
#> Warning: Weakly identified parameters (delta): the standard error of the linear predictor is 20 or more.
#>   Estimates and standard errors of these parameters are unreliable.
anova(kw, ekw, kkw)
#> Analysis of Deviance Table
#> 
#> Model 1: anxiety ~ stress | stress, family = "kw"
#> Model 2: anxiety ~ stress | stress, family = "ekw"
#> Model 3: anxiety ~ stress | stress, family = "kkw"
#> 
#>     Resid. Df Resid. Dev Df Deviance Pr(>Chi)    
#> kw  162.00000 -610.94842                         
#> ekw 161.00000 -644.99052  1 34.04210  < 1e-04 ***
#> kkw 160.00000 -644.99052  1  0.00000        1    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The exponentiated Kumaraswamy model improves on the Kumaraswamy model,
and the second extra parameter adds nothing: \delta goes to its boundary
value 0, the warnings say so, and the likelihood does not change. When
the null hypothesis puts a parameter on the boundary, as \delta = 0
does, the chi-squared reference distribution is not exact and the test
is conservative.

The size of the first step also deserves care. In these data 50% of the
responses have the same smallest value, and a flexible density can gain
likelihood by concentrating there. The article “gkwreg and betareg:
simulated and real data” on the [package
website](https://evandeilton.github.io/gkwreg/) examines this case.

The third parameter can have covariates as well:

``` r

ekw_stress <- update(ekw, . ~ . | . | stress)
#> Warning: Estimates at the boundary of the parameter space (lambda).
#>   Estimates and inference may be unreliable.
ekw_stress$boundary
#> [1] TRUE
range(predict(ekw_stress, type = "lambda"))
#> [1] 2.097532e+02 2.963773e+07
```

The log-likelihood rises from 322.5 to 332.5, but the fitted \lambda
spans many orders of magnitude and the fit is flagged at the boundary.
The estimates of such a model are not to be interpreted, however good
its likelihood.

## Intervals for a predicted mean

[`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald intervals
for the coefficients. An interval for a predicted mean combines all of
them. Take the mean share invested, among players who invested some of
the tokens but not all, for both arrangements in the upper grades, with
at least one male player and age 16:

``` r

players <- data.frame(
  grade = "10-12", arrangement = c("single", "team"), age = 16, male = "yes"
)
estimate <- predict(loss, newdata = players)
estimate
#> [1] 0.4563932 0.6134645
```

### Parametric bootstrap

[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws responses
from the fitted model, one column per data set, and the model is fitted
again to each of them:

``` r

used <- subset(LossAversion, invest > 0 & invest < 1)

boot <- sapply(simulate(loss, nsim = 200, seed = 2026), function(y) {
  used$invest <- y
  refit <- gkwreg(formula(loss),
    data = used, family = "kw", control = gkw_control(hessian = FALSE)
  )
  predict(refit, newdata = players)
})
se_boot <- apply(boot, 1, sd)
se_boot
#> [1] 0.02911416 0.02868746
```

`hessian = FALSE` skips the standard errors, which the refits do not
need.

### Delta method

The mean of the Kumaraswamy distribution is \beta \\ B(1 + 1/\alpha,
\beta). Written as a function of the coefficients, its derivatives and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) give the standard error
without refitting:

``` r

xlev <- lapply(used[c("grade", "arrangement", "male")], levels)
X_alpha <- model.matrix(~ grade * (arrangement + age) + male, players,
                        xlev = xlev)
X_beta <- model.matrix(~ arrangement + male + grade, players, xlev = xlev)

kw_mean <- function(b) {
  in_alpha <- seq_len(ncol(X_alpha))
  alpha <- exp(X_alpha %*% b[in_alpha])
  beta <- exp(X_beta %*% b[-in_alpha])
  drop(beta * beta(1 + 1 / alpha, beta))
}
all.equal(kw_mean(coef(loss)), estimate, check.attributes = FALSE)
#> [1] TRUE

J <- numDeriv::jacobian(kw_mean, coef(loss))
se_delta <- sqrt(diag(J %*% vcov(loss) %*% t(J)))
data.frame(
  arrangement = players$arrangement, estimate,
  lower = estimate - 1.96 * se_delta, upper = estimate + 1.96 * se_delta,
  se_delta, se_boot
)
#>   arrangement  estimate     lower     upper   se_delta    se_boot
#> 1      single 0.4563932 0.4012025 0.5115838 0.02815849 0.02911416
#> 2        team 0.6134645 0.5595535 0.6673754 0.02750560 0.02868746
```

The delta-method and bootstrap standard errors should be similar. A
clear disagreement indicates that the normal approximation is poor for
the sample at hand.

## Robust and clustered standard errors

[`vcov()`](https://rdrr.io/r/stats/vcov.html) relies on independent
observations and on the fitted distribution being the true one. Package
**sandwich** gives covariance matrices without these assumptions:
`sandwich()` allows for a wrong distribution, and `vcovCL()` for
dependence within groups as well. The `retinal` data have several
measurements of each patient:

``` r

gas <- gkwreg(Gas ~ LogT + LogT2 + Level, data = retinal, family = "kw")
se <- function(V) sqrt(diag(V))
cbind(
  model = se(vcov(gas)),
  robust = se(sandwich::sandwich(gas)),
  by_patient = se(sandwich::vcovCL(gas, cluster = retinal$ID))
)
#>                        model     robust by_patient
#> alpha:(Intercept) 0.22231634 0.22754171 0.26600937
#> alpha:LogT        0.25035191 0.24594835 0.20406533
#> alpha:LogT2       0.06077045 0.05531632 0.05793702
#> alpha:Level       0.12423888 0.11727757 0.21768761
#> beta:(Intercept)  0.09102833 0.10290523 0.17866638
```

`Level`, the gas concentration, is constant within a patient, and its
standard error is much larger when the measurements are grouped by
patient. The estimates do not change.

Use `sandwich()` for sampling weights too, for which
[`vcov()`](https://rdrr.io/r/stats/vcov.html) is not valid;
[`?estfun.gkwreg`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md)
has the details and the limits of the method.

## Beyond the mean

A fitted model describes the whole distribution of the response.
[`predict()`](https://rdrr.io/r/stats/predict.html) evaluates it at the
points in `at`: with `elementwise = FALSE` every point is used for every
row, and the result is a matrix.

``` r

# Central 80% prediction interval and median
predict(loss,
  newdata = players, type = "quantile", at = c(0.1, 0.5, 0.9),
  elementwise = FALSE
)
#>            0.1       0.5       0.9
#> [1,] 0.1132615 0.4451383 0.8186990
#> [2,] 0.3269029 0.6324020 0.8699628

# Probability of a share above 0.5 and above 0.9, given 0 < invest < 1
1 - predict(loss,
  newdata = players, type = "probability", at = c(0.5, 0.9),
  elementwise = FALSE
)
#>            0.5        0.9
#> [1,] 0.4334665 0.04114264
#> [2,] 0.7099386 0.06298538
```

These intervals describe the variation of single responses at the
estimated parameters; they do not include the uncertainty of the
estimates. They also refer only to shares strictly between 0 and 1: 6.7%
of all the responses are equal to 0 or 1 and are not described by the
model.

``` r

y <- seq(0.005, 0.995, by = 0.005)
dens <- predict(loss,
  newdata = players, type = "density", at = y, elementwise = FALSE
)
matplot(y, t(dens), type = "l", lty = 1:2, lwd = 2, col = 1,
        xlab = "Invested share", ylab = "Density")
legend("topleft", players$arrangement, lty = 1:2, lwd = 2, bty = "n")
```

![](advanced_files/figure-html/density-1.png)

With `elementwise = TRUE`, value i of `at` is used for row i. This is
how to evaluate each observation under its own distribution, as in the
cross-validation and the bootstrap above.

## Optimizer settings

[`gkw_control()`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
sets the optimizer, its limits and its starting values. Two optimizers
that reach the same log-likelihood are a simple check of convergence.
Both start from the same points, so agreement does not exclude a local
maximum:

``` r

bfgs <- update(loss, control = gkw_control(method = "BFGS"))
c(nlminb = logLik(loss), BFGS = logLik(bfgs))
#>  nlminb    BFGS 
#> 72.8645 72.8645
```

`start` takes a named list with one vector per parameter. This is useful
to continue from a similar model, here from constant \beta to \beta
changing with the arrangement:

``` r

small <- gkwreg(invest ~ grade + age, data = used, family = "kw")
b <- coef(small)
start <- list(
  alpha = unname(b[startsWith(names(b), "alpha:")]),
  beta = c(unname(b[startsWith(names(b), "beta:")]), 0)
)
larger <- gkwreg(invest ~ grade + age | arrangement,
  data = used, family = "kw", control = gkw_control(start = start)
)
lrtest(small, larger)
#> 
#>  Likelihood Ratio Test for Nested GKw Models
#> 
#> data:  small vs larger
#> LRT = 21.993, df = 1, p-value = 2.736e-06
```

By default,
[`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
tries several starting points because the optimizer can stop at a local
maximum. With `start` only the given point is used, so compare the
result with the default fit.

A fit that reaches `maxit` is returned with a warning and
`convergence = FALSE`:

``` r

short <- update(loss, control = gkw_control(maxit = 2, hessian = FALSE))
#> Warning: Optimizer did not converge: iteration limit reached without convergence (10).
#>   Estimates and inference may be unreliable.
short$convergence
#> [1] FALSE
```

## Custom diagnostics

`save_diagnostics = TRUE` returns the data behind the plots, including
the simulated envelope of the half-normal plot. They can be used in any
other graph or summarized:

``` r

diag_data <- plot(loss, which = 3, seed = 2026, save_diagnostics = TRUE)
```

![](advanced_files/figure-html/diagnostics-1.png)

``` r


# Share of the points of the half-normal plot outside the envelope
with(diag_data$data, mean(abs(resid) < hn_lower | abs(resid) > hn_upper))
#> [1] 0.003759398
```

The envelope is pointwise with level 0.9 (argument `level`): when the
model is correct, each point falls outside with probability of about
0.1. The points are ordered and therefore dependent, so the share
outside varies much between samples.

`use_ggplot = TRUE` draws the same panels with ggplot2, and `theme_fn`
sets the theme:

``` r

plot(loss,
  which = 2, type = "pearson", use_ggplot = TRUE,
  theme_fn = ggplot2::theme_bw
)
```

![](advanced_files/figure-html/ggplot-1.png)

## Missing values

Rows with a missing value in any part of the formula are dropped. Fitted
values and residuals have one element for each row used, also with
`na.action = na.exclude`:

``` r

data(GasolineYield)
gasoline <- GasolineYield
gasoline$temp[3] <- NA

gas <- gkwreg(yield ~ temp, data = gasoline, family = "kw")
c(rows = nrow(gasoline), used = nobs(gas), residuals = length(residuals(gas)))
#>      rows      used residuals 
#>        32        31        31
```

The row names of the model frame say which rows were used, and align the
results with the data:

``` r

gasoline$residual <- NA
gasoline[rownames(model.frame(gas)), "residual"] <- residuals(gas)
head(gasoline[c("yield", "temp", "residual")], 4)
#>   yield temp   residual
#> 1 0.122  205 0.05183994
#> 2 0.223  275 0.09665779
#> 3 0.347   NA         NA
#> 4 0.457  407 0.17925477
```

In [`predict()`](https://rdrr.io/r/stats/predict.html) a row of
`newdata` with a missing value gives `NA`, so the result keeps the
length of the data:

``` r

head(predict(gas, newdata = gasoline), 4)
#> [1] 0.07016006 0.12634221         NA 0.27774523
```

## What the models do not cover

- The response must lie strictly between 0 and 1. Data with many exact
  zeros or ones need a model for them.
- Observations are treated as independent. There are no random effects.
- [`offset()`](https://rdrr.io/r/stats/offset.html) terms in the formula
  are an error.
