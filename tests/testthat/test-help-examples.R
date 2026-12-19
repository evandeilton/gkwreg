# Models of the help page examples: convergence, finite standard errors and
# no warning

expect_clean_fit <- function(fit) {
  expect_true(fit$convergence)
  expect_false(fit$boundary)
  expect_false(any(fit$weak))
  expect_true(all(is.finite(fit$se)))
  expect_true(all(is.finite(fitted(fit))))
}

test_that("the gkwreg examples fit without warning", {
  expect_no_warning({
    fit_kw <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
    fit_beta <- gkwreg(yield ~ batch + temp | temp,
      data = GasolineYield, family = "beta"
    )
    fit_logit <- gkwreg(anxiety ~ stress | stress,
      data = StressAnxiety, family = "kw",
      link = list(alpha = "logit"), link_scale = list(alpha = 5)
    )
  })
  expect_clean_fit(fit_kw)
  expect_clean_fit(fit_beta)
  expect_clean_fit(fit_logit)
  expect_true(all(predict(fit_logit, type = "alpha") < 5))
})

test_that("the method examples fit without warning", {
  expect_no_warning({
    fit1 <- gkwreg(yield ~ temp, data = GasolineYield, family = "kw")
    fit2 <- update(fit1, . ~ . + batch)
    fit3 <- update(fit2, . ~ . | . + temp)
    fit4 <- gkwreg(yield ~ temp | temp, data = GasolineYield, family = "kw")
    fit5 <- gkwreg(yield ~ batch | temp, data = GasolineYield, family = "kw")
    fit6 <- gkwreg(yield ~ temp, data = GasolineYield, family = "ekw")
    fit7 <- gkwreg(I(food / income) ~ income + persons | persons,
      data = FoodExpenditure, family = "kw"
    )
    tab <- anova(fit1, fit2)
    tab_family <- anova(fit1, fit6)
    test <- lrtest(fit1, fit2)
  })
  for (fit in list(fit1, fit2, fit3, fit4, fit5, fit6, fit7)) {
    expect_clean_fit(fit)
  }
  expect_equal(format(formula(fit3)), "yield ~ temp + batch | temp")
  expect_equal(tab[2, "Pr(>Chi)"], test$p.value)
  expect_false(is.na(tab_family[2, "Pr(>Chi)"]))
})

test_that("the dataset examples fit without warning", {
  expect_no_warning({
    fits <- list(
      gkwreg(location ~ task * difference | task,
        data = ImpreciseTask, family = "kw"
      ),
      gkwreg(
        invest ~ grade * (arrangement + age) + male | arrangement + male + grade,
        data = LossAversion, subset = invest > 0 & invest < 1, family = "kw"
      ),
      gkwreg(confidence ~ verdict * conflict | verdict * conflict,
        data = MockJurors, family = "kw"
      ),
      gkwreg(accuracy ~ dyslexia * iq | dyslexia + iq,
        data = ReadingSkills, family = "kw"
      ),
      gkwreg(anxiety ~ stress | stress, data = StressAnxiety, family = "kw"),
      gkwreg(agreement ~ priming + eliciting | priming + eliciting,
        data = WeatherTask, family = "kw"
      ),
      gkwreg(probability ~ task + NFCCscale | task,
        data = CarTask, family = "kw"
      ),
      gkwreg(rcd ~ ageadj + chemo, data = sdac, family = "kw"),
      gkwreg(Gas ~ LogT + LogT2 + Level | LogT, data = retinal, family = "kw")
    )
  })
  for (fit in fits) expect_clean_fit(fit)
  expect_equal(nobs(fits[[2]]), 532L)
})
