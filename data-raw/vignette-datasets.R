# Cross-validated comparison of gkwreg and betareg on the package data sets.
#
# Writes vignettes/articles/gkwreg-vs-betareg-datasets.rds, read by the
# article vignettes/articles/gkwreg-vs-betareg.Rmd.
#
# Usage, from the package root, with gkwreg installed:
#     Rscript data-raw/vignette-datasets.R [output.rds]
# The number of worker processes is taken from GKWREG_SIM_CORES (default 4).
# Results do not depend on it: every data set sets its own seed.

library(gkwreg)
library(betareg)

args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  file.path("vignettes", "articles", "gkwreg-vs-betareg-datasets.rds")
}

# Design ----------------------------------------------------------------------

n_rep <- 20L
n_fold <- 10L
seed <- 4711L
families <- c("beta", "kw", "ekw", "mc")
methods <- c("betareg", families)

# One model per data set, the one of its help page, with the same formula for
# every method. GasolineYield also has a model without the batch effect.
models <- list(
  CarTask = probability ~ task + NFCCscale | task,
  FoodExpenditure = I(food / income) ~ income + persons | persons,
  `GasolineYield (batch)` = yield ~ batch + temp | 1,
  `GasolineYield (temp)` = yield ~ temp | temp,
  ImpreciseTask = location ~ task * difference | task,
  LossAversion = invest ~ grade * (arrangement + age) + male |
    arrangement + male + grade,
  MockJurors = confidence ~ verdict * conflict | verdict * conflict,
  ReadingSkills = accuracy ~ dyslexia * iq | dyslexia + iq,
  StressAnxiety = anxiety ~ stress | stress,
  WeatherTask = agreement ~ priming + eliciting | priming + eliciting,
  retinal = Gas ~ LogT + LogT2 + Level | LogT,
  sdac = rcd ~ ageadj + chemo | 1
)

get_data <- function(label) {
  d <- get(sub(" .*", "", label), envir = as.environment("package:gkwreg"))
  if (label == "LossAversion") d <- d[d$invest > 0 & d$invest < 1, ]
  d
}

# Fitting and scoring ---------------------------------------------------------

fit_one <- function(method, formula, data) {
  tryCatch(suppressWarnings(
    if (method == "betareg") {
      betareg(formula, data = data)
    } else {
      gkwreg(formula, data = data, family = method)
    }
  ), error = function(e) NULL)
}

# Log of the fitted probability of the interval (lo, hi]; 0 and 1 are the
# ends of the support
interval_score <- function(fit, method, newdata, lo, hi) {
  cdf <- if (method == "betareg") {
    mu <- predict(fit, newdata, type = "response")
    phi <- predict(fit, newdata, type = "precision")
    function(q) pbeta(q, mu * phi, (1 - mu) * phi)
  } else {
    function(q) {
      inside <- pmin(pmax(q, 1e-12), 1 - 1e-12)
      as.numeric(predict(fit, newdata,
        type = "probability", at = inside, elementwise = TRUE
      ))
    }
  }
  log(ifelse(hi >= 1, 1, cdf(hi)) - ifelse(lo <= 0, 0, cdf(lo)))
}

compare_one <- function(label) {
  formula <- models[[label]]
  data <- get_data(label)
  y <- eval(formula[[2L]], data)
  n <- length(y)

  # Interval of each response: midpoints between adjacent distinct values
  values <- sort(unique(y))
  mid <- (head(values, -1L) + tail(values, -1L)) / 2
  lo <- c(0, mid)[match(y, values)]
  hi <- c(mid, 1)[match(y, values)]

  # Eyes, not single measurements, are assigned to the folds in retinal
  unit <- if (label == "retinal") as.integer(data$ID) else seq_len(n)
  units <- unique(unit)

  full <- lapply(setNames(methods, methods), fit_one, formula, data)
  stopifnot(!vapply(full, is.null, logical(1)))
  warned <- vapply(full[families], function(f) {
    !isTRUE(f$convergence) || any(f$boundary) || any(f$weak)
  }, logical(1))

  set.seed(seed)
  score <- array(NA_real_, c(n, length(methods), n_rep),
                 list(NULL, methods, NULL))
  for (r in seq_len(n_rep)) {
    fold <- sample(rep_len(seq_len(n_fold), length(units)))[match(unit, units)]
    for (k in seq_len(n_fold)) {
      test <- fold == k
      for (m in methods) {
        fit <- fit_one(m, formula, data[!test, , drop = FALSE])
        if (is.null(fit)) next
        score[test, m, r] <- tryCatch(
          suppressWarnings(interval_score(
            fit, m, data[test, , drop = FALSE], lo[test], hi[test]
          )),
          error = function(e) NA_real_
        )
      }
    }
  }

  # Gain over betareg, averaged over the repetitions, and its standard error
  # over the independent units
  mean_score <- apply(score, 1:2, mean)
  gain <- rowsum(mean_score[, families] - mean_score[, "betareg"], unit)
  data.frame(
    data = label, n = n, distinct = length(values), method = families,
    d_aic = vapply(full[families], AIC, 0) - AIC(full$betareg),
    gain = colSums(gain) / n,
    se = apply(gain, 2L, sd) * sqrt(length(units)) / n,
    unusable = colSums(!is.finite(apply(score, 2L, identity)))[families] /
      (n * n_rep),
    warned = warned, row.names = NULL
  )
}

# Run and store ---------------------------------------------------------------

cores <- as.integer(Sys.getenv("GKWREG_SIM_CORES", "4"))
if (.Platform$OS.type == "windows") cores <- 1L
pieces <- parallel::mclapply(names(models), compare_one,
  mc.cores = cores, mc.preschedule = FALSE
)
stopifnot(vapply(pieces, is.data.frame, logical(1)))

out <- list(
  results = do.call(rbind, pieces),
  formulas = vapply(models, function(f) {
    paste(trimws(deparse(f)), collapse = " ")
  }, ""),
  n_rep = n_rep, n_fold = n_fold,
  gkwreg_version = as.character(packageVersion("gkwreg")),
  betareg_version = as.character(packageVersion("betareg"))
)
saveRDS(out, out_file, compress = "xz")
message(nrow(out$results), " comparisons; results in ", out_file)
