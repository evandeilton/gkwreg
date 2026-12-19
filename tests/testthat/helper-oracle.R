# Independent reference values for fitted gkwreg models. Everything is rebuilt
# from coef(), the formula and the data; the density comes from gkwdist and the
# derivatives from numDeriv.

# Model frame and one design matrix per modeled parameter. Formula part i
# belongs to the i-th modeled parameter; missing parts are intercept-only.
oracle_design <- function(fit, data = eval(fit$call$data, environment(fit$formula))) {
  f <- Formula::as.Formula(fit$formula)
  mf <- stats::model.frame(f, data = data)
  n_parts <- length(f)[2]
  modeled <- setdiff(fit$param_names, names(fit$fixed_params))
  X <- lapply(seq_along(modeled), function(i) {
    if (i <= n_parts) {
      stats::model.matrix(f, data = mf, rhs = i)
    } else {
      matrix(1, nrow(mf), 1, dimnames = list(NULL, "(Intercept)"))
    }
  })
  names(X) <- modeled
  list(y = as.numeric(stats::model.response(mf)), X = X)
}

# Inverse link: exp() for the log link; the bounded links are a distribution
# function of eta times the upper bound `scale`.
oracle_linkinv <- function(eta, link, scale) {
  switch(link,
    log = exp(eta),
    logit = scale / (1 + exp(-eta)),
    probit = scale * stats::pnorm(eta),
    cauchy = scale * (0.5 + atan(eta) / pi),
    cloglog = -scale * expm1(-exp(eta)),
    stop("oracle does not support the '", link, "' link")
  )
}

# n x 5 matrix of per-observation parameters at the coefficient vector `par`.
oracle_params <- function(fit, par = coef(fit), design = oracle_design(fit)) {
  n <- length(design$y)
  # Family-fixed values: delta = 0, every other parameter = 1.
  out <- cbind(alpha = rep(1, n), beta = 1, gamma = 1, delta = 0, lambda = 1)
  # Coefficients are ordered by parameter and named "<parameter>:<term>".
  owner <- sub(":.*$", "", names(coef(fit)))
  for (p in names(design$X)) {
    eta <- drop(design$X[[p]] %*% par[owner == p])
    out[, p] <- oracle_linkinv(eta, fit$link[[p]], fit$link_scale[[p]])
  }
  out
}

# Log-likelihood as the sum of gkwdist log-densities.
oracle_loglik <- function(fit, par = coef(fit), design = oracle_design(fit)) {
  p <- oracle_params(fit, par, design)
  sum(gkwdist::dgkw(design$y,
    alpha = p[, "alpha"], beta = p[, "beta"], gamma = p[, "gamma"],
    delta = p[, "delta"], lambda = p[, "lambda"], log = TRUE
  ))
}

# Numerical gradient of the negative log-likelihood at `par` (zero at an
# optimum).
oracle_grad <- function(fit, par = unname(coef(fit))) {
  design <- oracle_design(fit)
  numDeriv::grad(function(b) -oracle_loglik(fit, b, design), par)
}

# Coefficient vector that does not depend on the optimizer: 0.1 for every
# coefficient. With |x| <= 1 the log-link parameters lie in [1, 1.23],
# moderate values in every family.
oracle_par <- function(fit) {
  rep(0.1, length(coef(fit)))
}

# Modeled parameters of each family, in formula-part order.
oracle_modeled <- list(
  kw = c("alpha", "beta"),
  beta = c("gamma", "delta"),
  ekw = c("alpha", "beta", "lambda"),
  mc = c("gamma", "delta", "lambda"),
  kkw = c("alpha", "beta", "delta", "lambda"),
  bkw = c("alpha", "beta", "gamma", "delta"),
  gkw = c("alpha", "beta", "gamma", "delta", "lambda")
)

# A gkwreg object for y ~ x | x whose objective and gradient are evaluated at
# chosen coefficients: one optimizer iteration from zero, no standard errors.
oracle_object <- function(family, data, link = NULL, link_scale = NULL) {
  start <- stats::setNames(list(c(0, 0)), oracle_modeled[[family]][1L])
  suppressWarnings(gkwreg(y ~ x | x,
    data = data, family = family, link = link, link_scale = link_scale,
    control = gkw_control(start = start, maxit = 1, hessian = FALSE)
  ))
}

# The fit with its coefficients replaced by `par`: stored per-observation
# quantities are dropped or recomputed, so that every method evaluates at `par`.
oracle_at <- function(fit, par, data) {
  fit$coefficients[] <- par
  fit$parameter_vectors <- NULL
  fit$fitted.values <- predict(fit, newdata = data)
  fit
}

# Covariance matrix as the inverse numerical Hessian of the negative
# log-likelihood at the estimate.
oracle_vcov <- function(fit) {
  design <- oracle_design(fit)
  h <- numDeriv::hessian(function(b) -oracle_loglik(fit, b, design), unname(coef(fit)))
  solve(h)
}

# Standard errors from the oracle covariance matrix.
oracle_se <- function(fit) {
  sqrt(diag(oracle_vcov(fit)))
}

# Simulate n responses from `family` with alpha/gamma and beta/delta (the first
# two modeled parameters) depending on x through log-linear predictors.
oracle_sim <- function(family, n = 400, seed = 2026) {
  set.seed(seed)
  x <- runif(n, -1, 1)
  a <- exp(0.6 + 0.3 * x)
  b <- exp(0.9 - 0.4 * x)
  y <- switch(family,
    kw = gkwdist::rkw(n, alpha = a, beta = b),
    beta = gkwdist::rbeta_(n, gamma = a, delta = b),
    ekw = gkwdist::rekw(n, alpha = a, beta = b, lambda = 1.5),
    mc = gkwdist::rmc(n, gamma = a, delta = b, lambda = 1.5),
    kkw = gkwdist::rkkw(n, alpha = a, beta = b, delta = 1, lambda = 3),
    bkw = gkwdist::rbkw(n, alpha = a, beta = b, gamma = 1.5, delta = 1.5),
    gkw = gkwdist::rgkw(n, alpha = a, beta = b, gamma = 1.5, delta = 3, lambda = 2)
  )
  data.frame(y = y, x = x)
}

# Row-wise integral over (0, 1) of g(y) times the gkwdist density at the
# oracle parameters, by adaptive quadrature.
oracle_expect <- function(fit, g, params = oracle_params(fit)) {
  vapply(seq_len(nrow(params)), function(i) {
    p <- params[i, ]
    stats::integrate(
      function(y) {
        g(y, i) * gkwdist::dgkw(y, p[["alpha"]], p[["beta"]], p[["gamma"]],
          p[["delta"]], p[["lambda"]]
        )
      },
      lower = 0, upper = 1, rel.tol = 1e-12, subdivisions = 500L
    )$value
  }, numeric(1))
}

# Mean of the response: integral of y f(y).
oracle_mean <- function(fit) {
  oracle_expect(fit, function(y, i) y)
}

# Variance of the response: integral of (y - mean)^2 f(y).
oracle_var <- function(fit) {
  mu <- oracle_mean(fit)
  oracle_expect(fit, function(y, i) (y - mu[i])^2)
}

# d, p or q function of the family itself (dkw, pbeta_, qmc, ...) at the
# columns of `params` that the family uses.
oracle_dist <- function(prefix, family, x, params, ...) {
  arg_names <- oracle_modeled[[family]]
  fun <- getExportedValue(
    "gkwdist", paste0(prefix, if (family == "beta") "beta_" else family)
  )
  args <- lapply(arg_names, function(a) params[, a])
  names(args) <- arg_names
  do.call(fun, c(list(x), args, list(...)))
}

# Log-density of gkw and its gradient in the log-parameters from 400-digit
# arithmetic, at points with a large alpha and a small lambda.
# Columns: y, log-parameters (alpha, beta, gamma, delta, lambda),
# log-density, gradient
oracle_exact <- matrix(c(
  0.3, 30, 0, 0.5, 0.2, -30, 0.4110744099642147, -0.35478598442799714,
  1.052978638736273e-13, -0.25137380473230974, 0.3730239099558113,
  -0.35478598442799714,
  0.3, 50, 2, 0.5, -1, -51, 0.026739447359729859, 0.56215752204238005,
  7.0141834579536482e-23, 0.52651158174100956, -0.0012918210030499032,
  0.56215752204238005,
  0.9, 33, -3, -1, 1, -31, -0.28273820021716139, 2.5096963938547829,
  -6.6756541278565339e-14, 1.2194787713503035, -1.3782324731470309,
  2.5096963938549831,
  0.02, 40, 9, -20, -4, -20, 6.1280832541969618e-11, -2.912023005428146,
  4.248354255291589e-18, -2.9120230053668652, 6.0476352863189594e-11,
  -2.912023005428146,
  0.5, 60, 20, 1, 0.7, -60, 0.59474268873260355, 0.51165762616439695,
  6.1692168305695217e-27, 0.43013908199282332, 0.070409604279376453,
  0.51165762616439695,
  0.99, 45, 5, 0.3, 2, -41, -0.086514277193702614, 5.8055335628659971,
  -1.3687034258029494e-17, 2.4152510194605474, -5.203609264947283,
  5.805533562865997
), ncol = 12L, byrow = TRUE)

# Hessian at the points of `oracle_exact`, upper triangle by row
oracle_exact_hessian <- matrix(c(
  -2.4387563897445374, 8.4249298039684483e-14, -1.985015571836654,
  0.63022958740865685, -2.4387563897445374, -6.5480977943367806e-27,
  1.5428112031918878e-13, -4.8983256445561482e-14, 1.8954716191331178e-13,
  -1.6942732817413015, 0.59327326768111351, -1.985015571836654,
  -0.032065006952704389, 0.63022958740865685, -2.4387563897445374,
  -0.79976638112541041, 5.797977086369524e-23, -0.73024641928387929,
  0.29240394132625934, -0.79976638112541041, -9.2882890574047472e-45,
  1.1698459177061965e-22, -4.6842757191083165e-23, 1.2812160544323172e-22,
  -0.65059112390060935, 0.23799775046992739, -0.73024641928387929,
  -0.091384858584079135, 0.29240394132625934, -0.79976638112541041,
  -1.0753554603900599, 1.1430716898945384e-13, -0.28639957514974388,
  1.7960959690045267, -1.0753554603904028, -5.0544939208581153e-27,
  1.2664165549094176e-14, -7.9420706827659515e-14, 4.7550627710903659e-14,
  0.11378121120956074, 0.27708926098779825, -0.28639957514978187,
  -1.608876550151255, 1.796095969004765, -1.0753554603905455,
  -3.912023005428146, -1.7067336779066407e-280, -3.912023005428146,
  0.0, -3.912023005428146, 2.389427149069297e-279,
  4.248354255291589e-18, 0.0, 4.248354255291589e-18,
  -3.9120230053668652, 6.0476352774125756e-11, -3.912023005428146,
  5.8893490647604556e-11, 0.0, -3.912023005428146,
  -2.4233694890158603, 2.4445148498616954e-26, -1.8841693853637201,
  1.3958270115281171, -2.4233694890158603, -3.088149413677692e-52,
  2.3802664086944006e-26, -1.7633447256374484e-26, 3.0614365329186476e-26,
  -1.4399068698896426, 1.0430914782119221, -1.8841693853637201,
  -0.74983628812841068, 1.3958270115281171, -2.4233694890158603,
  -2.4008744646094157, 2.0525161724303861e-17, -0.74070767901470791,
  5.546241241880705, -2.4008744646094156, -5.8459396443086792e-35,
  2.109670288477501e-18, -1.5796704546506995e-17, 6.8381274662743668e-18,
  0.64922688712577305, 1.0785340562995149, -0.7407076790147079,
  -6.2113009892967701, 5.546241241880705, -2.4008744646094155
), ncol = 15L, byrow = TRUE)

# The same at points that reach the limit forms of src/likelihood.cpp: y, linear
# predictors, log-density, gradient and Hessian (upper triangle by row). The link
# is log, except for alpha in the last row (probit, with upper bound 1).
oracle_exact_limits <- matrix(c(
  # log(beta) far below alpha log(1 / y): V = x - log(beta)
  0.5, 10, 100, 0.3, 0.2, -9.6,
  0.45213323574710501, 0.30839613248075035, 4.5298845453676861e-5,
  0.28782605299854045, 0.15488711572592713, 0.31292601702611803,
  -1.8258420210178412, 7.4290618135628693e-5, -1.3958270115281171,
  0.70422314400886746, -1.8184129592042784, -4.8659057411796509e-9,
  9.1424231478173338e-5, -4.6125386024496477e-5, 0.00011910287301518759,
  -1.0870094113425146, 0.53224262472779103, -1.3866845883802998,
  -0.20811640539676296, 0.69961060540641782, -1.8065026719027596,
  # Large x with a small B
  0.3, 3.8, 46, 0.5, 0.3, -2,
  2.3942810829790425, -5.7701593513159593, 0.12579494298707954,
  0.050190814119217744, 0.27359464349962121, 0.014612839596559631,
  -65.703633948194115, 1.0950308097997386, -12.00623072928291,
  5.2252525125603025, -15.249698555316989, -0.020346542989579475,
  0.22308531183779224, -0.097089345730518402, 0.28335152258467458,
  -1.4217239693470153, 0.63191263820635009, -1.7447019039672844,
  -0.17209358089265978, 0.759314743563844, -2.2160308846553202,
  # log(delta) above 600
  0.4, 0.3, -0.2, 0.2, 650, 6.5,
  -341.62525561530037, -1037.2778130190384, 703.54818003903869,
  -349.14520006133132, 1.2214027581601698, -1142.3773031030987,
  -985.64397201622481, 152.77570291644712, -1038.2272087917119,
  4.6762235672454114e-122, -1038.2272087917119, -103.5491215592925,
  703.69511248875539, -3.1694754686741145e-122, 703.69511248875539,
  -350.98979662478139, 1.2214027581601698, -1143.3773031030987,
  -5.5012547489043699e-125, 5.1498244755564459e-122, -1143.3773031030987,
  # log(gamma) above 600
  0.4, 0.3, -0.2, 650, 0.2, -649,
  -0.046639254123609905, -1.415399511174255, 1.4558909681138024,
  -1.60429820287946, 0.95911726088506451, -1.60429820287946,
  -3.20765696068816, 1.2564858724118055, -3.4738723776238829,
  1.1090770937760927, -3.4738723776238829, -0.85162762046697748,
  2.3545395389787372, -0.75171612114823992, 2.3545395389787372,
  -3.8257009610396299, 1.2214027581601698, -3.8257009610396299,
  0.11452069743499781, 1.2214027581601698, -3.8257009610396299,
  # A tiny gamma
  0.4, 0.3, -0.2, -400, 0.4, -0.3,
  -399.69948379061483, 1.7183872163535589, -0.66814352555921471,
  1.0, -0.64846602498858979, 1.8468737435686081,
  -0.34979947347026352, 0.87556656284238719, -1.8131689430297737e-174,
  0.7689914436800237, -0.46931670023552704, -0.59344612211407988,
  1.2289392076435436e-174, -0.52121107584251988, 0.31809594794711866,
  4.4763340615727108e-175, 1.4065384510808217e-174, -1.9968039737317164e-174,
  -0.64846602498858979, 0.84687374356860807, -0.51684839163581937,
  # Left tail of the probit link of alpha
  0.4, -51, -0.2, 0.1, 0.4, -0.3,
  -2662.1302017430511, 104.08678099056154, -2662.2689731860317,
  1.7141970066120274, -1594.2640359040549, 2.4918246976412703,
  -2.0393509497851455, 104.08678099056154, -2.2850877093538987e-463,
  62.31547135987654, -3.8273605946314157e-463, -2663.2689731860317,
  5.8468550371279441e-462, -1594.466269806838, 9.793069421371581e-462,
  0.36631731880616211, 0.52789273905469852, -5.4704717892667751e-465,
  -1594.6470808204243, 1.4918246976412703, -9.1626540524356817e-465
), ncol = 27L, byrow = TRUE)
