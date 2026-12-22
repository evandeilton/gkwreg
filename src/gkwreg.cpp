// Negative log-likelihood of Generalized Kumaraswamy (GKw) regression.
//
// Density on (0, 1), with alpha, beta, gamma, lambda > 0 and delta >= 0:
//   f(y) = lambda alpha beta y^(alpha - 1) (1 - y^alpha)^(beta - 1)
//          v^(gamma lambda - 1) (1 - v^lambda)^delta / B(gamma, delta + 1),
//   v = 1 - (1 - y^alpha)^beta.
// The sub-families are the same density with constant parameters: their
// coefficients are held fixed from R.

#include <TMB.hpp>

namespace gkw {

// lgamma for the number types of the atomic functions below
using atomic::tiny_ad::lgamma;

// log(1 - exp(a)) for a < 0; each form is accurate on its side of -log(2).
template <class Float>
Float log1mexp(const Float &a) {
  return a > -M_LN2 ? log(-expm1(a)) : log1p(-exp(a));
}

// log(1 - exp(-exp(t))): log of the inverse cloglog. Below -37,
// 1 - exp(-u) = u (1 - u / 2 + ...) with u = exp(t) gives t - u / 2.
template <class Float>
Float log_invcloglog(const Float &t) {
  if (t < -37.) return t - 0.5 * exp(t);
  Float mu = -exp(t);
  return log1mexp(mu);
}

// cloglog(exp(a)) - a = log(-log(1 - exp(a))) - a for a < 0, and
// t - log_invcloglog(t). Both stay small where their two terms are large:
// below -37 the series -log(1 - e) = e (1 + e / 2 + ...) gives e / 2, with
// e = exp(a) or exp(t), to double precision.
template <class Float>
Float cloglog_exp_remainder(const Float &a) {
  if (a < -37.) return 0.5 * exp(a);
  return log(-log1mexp(a)) - a;
}

template <class Float>
Float log_invcloglog_remainder(const Float &t) {
  if (t < -37.) return 0.5 * exp(t);
  Float mu = -exp(t);
  return t - log1mexp(mu);
}

// cloglog(1 - p) at t = cloglog(p): log(-log(1 - exp(-exp(t)))). With
// u = exp(t): for t < -37 the inner log is t - u / 2; for u > 37 it is
// -exp(-u) (1 + exp(-u) / 2 + ...), whose log is -u + exp(-u) / 2.
template <class Float>
Float cloglog_complement(const Float &t) {
  if (t < -37.) return log(0.5 * exp(t) - t);
  Float mu = -exp(t);
  if (mu < -37.) return mu + 0.5 * exp(mu);
  return log(-log1mexp(mu));
}

// Stirling remainder for x >= 10:
//   lgamma(x) = (x - 1/2) log(x) - x + log(sqrt(2 pi)) + lgamma_remainder(x).
// The series in 1 / x^2 is truncated below 1e-16 at x = 10.
template <class Float>
Float lgamma_remainder(const Float &x) {
  Float r = 1. / (x * x);
  return (1. / 12. - r * (1. / 360. - r * (1. / 1260. - r * (1. / 1680. -
    r * (1. / 1188. - r * (691. / 360360. - r / 156.)))))) / x;
}

// log B(a, b) = lgamma(a) + lgamma(b) - lgamma(a + b). With p = min(a, b)
// and q = max(a, b), the Stirling form replaces the difference of large
// lgamma values when q >= 10, as in R's lbeta().
template <class Float>
Float log_beta_fn(const Float &a, const Float &b) {
  Float p = a < b ? a : b;
  Float q = a < b ? b : a;
  Float s = p + q;
  if (p >= 10.) {
    Float rem = lgamma_remainder(p) + lgamma_remainder(q) -
      lgamma_remainder(s);
    return -0.5 * log(q) + 0.918938533204672741780329736406 + rem +
      (p - 0.5) * log(p / s) + q * log1p(-p / s);
  }
  if (q >= 10.) {
    Float rem = lgamma_remainder(q) - lgamma_remainder(s);
    return lgamma(p) + rem + p - p * log(s) + (q - 0.5) * log1p(-p / s);
  }
  return lgamma(p) + lgamma(q) - lgamma(s);
}

// Atomic versions: the branches are taken at every evaluation, not once when
// the tape is recorded, and the derivatives are exact.
TMB_BIND_ATOMIC(cloglog_exp_remainder_atomic, 1, cloglog_exp_remainder(x[0]))
TMB_BIND_ATOMIC(log_invcloglog_atomic, 1, log_invcloglog(x[0]))
TMB_BIND_ATOMIC(
  log_invcloglog_remainder_atomic, 1, log_invcloglog_remainder(x[0]))
TMB_BIND_ATOMIC(cloglog_complement_atomic, 1, cloglog_complement(x[0]))
TMB_BIND_ATOMIC(log_beta_fn_atomic, 11, log_beta_fn(x[0], x[1]))

}  // namespace gkw

template <class Type>
Type cloglog_exp_remainder(Type a) {
  CppAD::vector<Type> tx(2);
  tx[0] = a;
  tx[1] = 0;  // derivative order
  return gkw::cloglog_exp_remainder_atomic(tx)[0];
}

template <class Type>
Type log_invcloglog(Type t) {
  CppAD::vector<Type> tx(2);
  tx[0] = t;
  tx[1] = 0;
  return gkw::log_invcloglog_atomic(tx)[0];
}

template <class Type>
Type log_invcloglog_remainder(Type t) {
  CppAD::vector<Type> tx(2);
  tx[0] = t;
  tx[1] = 0;
  return gkw::log_invcloglog_remainder_atomic(tx)[0];
}

template <class Type>
Type cloglog_complement(Type t) {
  CppAD::vector<Type> tx(2);
  tx[0] = t;
  tx[1] = 0;
  return gkw::cloglog_complement_atomic(tx)[0];
}

template <class Type>
Type log_beta_fn(Type a, Type b) {
  CppAD::vector<Type> tx(3);
  tx[0] = a;
  tx[1] = b;
  tx[2] = 0;
  return gkw::log_beta_fn_atomic(tx)[0];
}

// Cauchy distribution function, 1 / 2 + atan(eta) / pi, without cancellation
// in the tails: -atan(1 / eta) / pi below -1 and 1 - atan(1 / eta) / pi above
// 1, as in R's pcauchy(). `safe` keeps 1 / eta finite in the unused branch.
template <class Type>
Type pcauchy(Type eta) {
  Type one = Type(1);
  Type safe = CppAD::CondExpGt(
    eta, one, eta, CppAD::CondExpLt(eta, -one, eta, one));
  Type tail = atan(one / safe) / M_PI;
  Type center = Type(0.5) + atan(eta) / M_PI;
  return CppAD::CondExpGt(
    eta, one, one - tail, CppAD::CondExpLt(eta, -one, -tail, center));
}

// Log of the inverse link of one linear predictor. Code 1 is the log link,
// onto (0, Inf); the others map onto (0, scale): 2 logit, 3 probit,
// 4 cauchy, 5 cloglog. .inv_link() in R/gkwreg-utils.R is its exponential.
// The parameter is a positive double for eta in (-745, 709) under the log
// and cloglog links, for eta > -745 under the logit link, for eta > -37
// under the probit link and for every finite eta under the cauchy link.
template <class Type>
Type log_inv_link(Type eta, int code, Type scale) {
  switch (code) {
    case 1: return eta;
    // log(1 / (1 + exp(-eta))) = -log(1 + exp(-eta))
    case 2: return log(scale) - logspace_add(Type(0), -eta);
    case 3: return log(scale) + log(pnorm(eta));
    case 4: return log(scale) + log(pcauchy(eta));
    case 5: return log(scale) + log_invcloglog(eta);
    default: Rf_error("unknown link code %d", code);
  }
  return Type(0);  // not reached
}

template <class Type>
Type objective_function<Type>::operator()() {
  // Response in (0, 1) and one design matrix per distribution parameter, in
  // the order alpha, beta, gamma, delta, lambda
  DATA_VECTOR(y);
  DATA_MATRIX(X1);
  DATA_MATRIX(X2);
  DATA_MATRIX(X3);
  DATA_MATRIX(X4);
  DATA_MATRIX(X5);
  // Link code and link scale of each parameter
  DATA_IVECTOR(link);
  DATA_VECTOR(scale);
  // Case weights, used only when `weighted` is 1
  DATA_INTEGER(weighted);
  DATA_VECTOR(w);

  // Regression coefficients of each parameter
  PARAMETER_VECTOR(beta1);
  PARAMETER_VECTOR(beta2);
  PARAMETER_VECTOR(beta3);
  PARAMETER_VECTOR(beta4);
  PARAMETER_VECTOR(beta5);

  int n = y.size();
  if (X1.rows() != n || X2.rows() != n || X3.rows() != n || X4.rows() != n ||
      X5.rows() != n || link.size() != 5 || scale.size() != 5 ||
      (weighted && w.size() != n)) {
    Rf_error("the response, design matrices, links and scales do not conform");
  }

  // Linear predictors
  vector<Type> eta1 = X1 * beta1;
  vector<Type> eta2 = X2 * beta2;
  vector<Type> eta3 = X3 * beta3;
  vector<Type> eta4 = X4 * beta4;
  vector<Type> eta5 = X5 * beta5;

  Type nll = 0;
  for (int i = 0; i < n; i++) {
    // Parameters on the log scale; beta enters the density only through
    // log(beta), so that a large beta (with a small y^alpha) does not
    // overflow
    Type log_alpha = log_inv_link(eta1(i), link(0), scale(0));
    Type log_beta = log_inv_link(eta2(i), link(1), scale(1));
    Type log_lambda = log_inv_link(eta5(i), link(4), scale(4));
    Type alpha = exp(log_alpha);
    Type gamma = exp(log_inv_link(eta3(i), link(2), scale(2)));
    Type delta = exp(log_inv_link(eta4(i), link(3), scale(3)));
    Type lambda = exp(log_lambda);

    Type log_y = log(y(i));
    // On the cloglog scale, cloglog(p) = log(-log(1 - p)), powers of 1 - p
    // are sums, so no intermediate quantity rounds to 0 or 1:
    //   cloglog(y^alpha)             = alpha log(y) + r_ya
    //   cloglog(v)                   = log(beta) + cloglog(y^alpha)
    //   cloglog(1 - v^lambda)        = log(lambda) + cloglog(1 - v)
    Type r_ya = cloglog_exp_remainder(alpha * log_y);
    Type c_ya = alpha * log_y + r_ya;
    Type c_v = log_beta + c_ya;
    Type c_z = log_lambda + cloglog_complement(c_v);
    // log(v) and log(1 - v^lambda): finite, so a term with a zero exponent
    // (gamma lambda = 1, delta = 0) is zero
    Type log_v = log_invcloglog(c_v);
    Type log_z = log_invcloglog(c_z);
    // (beta - 1) log(1 - y^alpha), with log(1 - y^alpha) = -exp(c_ya) and
    // beta log(1 - y^alpha) = -exp(c_v); zero for beta = 1
    Type beta_term = exp(c_ya) - exp(c_v);

    // log(beta) + alpha log(y) - log(v). For a large alpha the last two
    // terms are large and cancel; the remainders keep the small result.
    Type ratio_term = log_invcloglog_remainder(c_v) - r_ya;

    // Log-density of the formula at the top, with the factors
    // beta y^alpha / v taken together
    if (weighted) {
      // Row i adds w(i) times its log-density
      nll -= w(i) * (log_lambda + log_alpha - log_y +
        ratio_term +
        beta_term +
        gamma * lambda * log_v +
        delta * log_z -
        log_beta_fn(gamma, delta + Type(1)));
    } else {
      nll -= log_lambda + log_alpha - log_y +
        ratio_term +
        beta_term +
        gamma * lambda * log_v +
        delta * log_z -
        log_beta_fn(gamma, delta + Type(1));
    }
  }

  return nll;
}

// Registered routines: those of TMB, the moments in moments.cpp and the
// log-likelihood in likelihood.cpp
extern "C" {

SEXP gkw_moments(SEXP log_params);
SEXP gkw_likelihood(SEXP y, SEXP w, SEXP X, SEXP link, SEXP log_scale,
                    SEXP fixed, SEXP b, SEXP order, SEXP want_scores);

static const R_CallMethodDef call_entries[] = {
  TMB_CALLDEFS,
  {"C_gkw_moments", (DL_FUNC) &gkw_moments, 1},
  {"C_gkw_likelihood", (DL_FUNC) &gkw_likelihood, 9},
  {NULL, NULL, 0}
};

void R_init_gkwreg(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_entries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  TMB_CCALLABLES("gkwreg");
}

}
