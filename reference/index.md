# Package index

## Model fitting

Fit a regression model and set the optimizer.

- [`gkwreg()`](https://evandeilton.github.io/gkwreg/reference/gkwreg.md)
  : Fit generalized Kumaraswamy regression models
- [`gkw_control()`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  [`print(`*`<gkw_control>`*`)`](https://evandeilton.github.io/gkwreg/reference/gkw_control.md)
  : Control parameters for generalized Kumaraswamy regression

## Summaries and inference

Coefficients, standard errors, confidence intervals and printing.

- [`summary(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/summary.gkwreg.md)
  : Summary of a generalized Kumaraswamy regression model
- [`print(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/print.gkwreg.md)
  : Print a generalized Kumaraswamy regression model
- [`coef(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/coef.gkwreg.md)
  : Coefficients of a generalized Kumaraswamy regression model
- [`vcov(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/vcov.gkwreg.md)
  : Covariance matrix of the coefficients of a generalized Kumaraswamy
  regression model
- [`confint(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/confint.gkwreg.md)
  : Confidence intervals for the coefficients of a generalized
  Kumaraswamy regression model
- [`estfun(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md)
  [`bread(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/estfun.gkwreg.md)
  : Robust and clustered standard errors
- [`tidy(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/tidy.gkwreg.md)
  [`glance(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/tidy.gkwreg.md)
  [`augment(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/tidy.gkwreg.md)
  : Tidy data frames of a fitted model

## Prediction

Fitted values, predictions for new data and simulated responses.

- [`fitted(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/fitted.gkwreg.md)
  : Fitted means of a generalized Kumaraswamy regression model
- [`predict(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/predict.gkwreg.md)
  : Predictions from a generalized Kumaraswamy regression model
- [`simulate(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/simulate.gkwreg.md)
  : Simulate responses from a generalized Kumaraswamy regression model

## Residuals and diagnostics

- [`residuals(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/residuals.gkwreg.md)
  : Residuals of a generalized Kumaraswamy regression model
- [`plot(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/plot.gkwreg.md)
  : Diagnostic plots for generalized Kumaraswamy regression models

## Model comparison

Likelihood, information criteria and tests of nested models.

- [`logLik(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/logLik.gkwreg.md)
  : Log-likelihood of a generalized Kumaraswamy regression model
- [`AIC(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/AIC.gkwreg.md)
  : Akaike information criterion of generalized Kumaraswamy regression
  models
- [`BIC(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/BIC.gkwreg.md)
  : Bayesian information criterion of generalized Kumaraswamy regression
  models
- [`nobs(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/nobs.gkwreg.md)
  : Number of observations of a generalized Kumaraswamy regression model
- [`anova(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/anova.gkwreg.md)
  : Analysis of deviance for generalized Kumaraswamy regression models
- [`print(`*`<anova.gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/print.anova.gkwreg.md)
  : Print an analysis of deviance table
- [`lrtest()`](https://evandeilton.github.io/gkwreg/reference/lrtest.md)
  : Likelihood ratio test for two nested generalized Kumaraswamy
  regression models

## Model components

Formula, family, model frame, weights and refitting.

- [`formula(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/formula.gkwreg.md)
  : Formula of a generalized Kumaraswamy regression model
- [`terms(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/terms.gkwreg.md)
  : Terms of a generalized Kumaraswamy regression model
- [`model.frame(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/model.frame.gkwreg.md)
  : Model frame of a generalized Kumaraswamy regression model
- [`model.matrix(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/model.matrix.gkwreg.md)
  : Design matrix of a generalized Kumaraswamy regression model
- [`family(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/family.gkwreg.md)
  : Family of a generalized Kumaraswamy regression model
- [`getCall(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/getCall.gkwreg.md)
  : Call of a generalized Kumaraswamy regression model
- [`weights(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/weights.gkwreg.md)
  : Case weights of a generalized Kumaraswamy regression model
- [`update(`*`<gkwreg>`*`)`](https://evandeilton.github.io/gkwreg/reference/update.gkwreg.md)
  : Update and refit a generalized Kumaraswamy regression model

## Datasets

- [`CarTask`](https://evandeilton.github.io/gkwreg/reference/CarTask.md)
  : Probability judgments in a car dealership task
- [`FoodExpenditure`](https://evandeilton.github.io/gkwreg/reference/FoodExpenditure.md)
  : Household food expenditure and income
- [`GasolineYield`](https://evandeilton.github.io/gkwreg/reference/GasolineYield.md)
  : Gasoline yield from crude oil
- [`ImpreciseTask`](https://evandeilton.github.io/gkwreg/reference/ImpreciseTask.md)
  : Imprecise probability judgments for two tasks
- [`LossAversion`](https://evandeilton.github.io/gkwreg/reference/LossAversion.md)
  : Investments of adolescents in a myopic loss aversion experiment
- [`MockJurors`](https://evandeilton.github.io/gkwreg/reference/MockJurors.md)
  : Confidence of mock jurors in their verdicts
- [`ReadingSkills`](https://evandeilton.github.io/gkwreg/reference/ReadingSkills.md)
  : Reading accuracy, dyslexia and IQ
- [`StressAnxiety`](https://evandeilton.github.io/gkwreg/reference/StressAnxiety.md)
  : Stress and anxiety scores
- [`WeatherTask`](https://evandeilton.github.io/gkwreg/reference/WeatherTask.md)
  : Probability judgments in a weather task with priming
- [`retinal`](https://evandeilton.github.io/gkwreg/reference/retinal.md)
  : Decay of intraocular gas after retinal surgery
- [`sdac`](https://evandeilton.github.io/gkwreg/reference/sdac.md) :
  Recovery rate of CD34+ cells in stem cell transplants
