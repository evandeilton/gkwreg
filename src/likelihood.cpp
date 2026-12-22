// Value, gradient and Hessian of the negative log-likelihood of GKw
// regression in closed form.
//
// With t = -log(y) and phi(x) = -log(1 - exp(-x)), which is its own inverse,
// the density is a chain of scalings and applications of phi:
//   x = alpha t,  A = phi(x),  B = beta A,  V = phi(B) = -log(v),
//   W = lambda V = -log(w),    Z = phi(W) = -log(1 - w),
//   log f = log(alpha beta lambda) - x + t + (A - B) + V
//           - gamma W - delta Z - log B(gamma, delta + 1).
// The derivatives are taken in the log-parameters. For one application of phi
// at x let
//   q = x / (exp(x) - 1),  s = x + q - 1,  rho = q / phi(x),  e = rho - s,
//   d = (1 + s) (1 - q),   m = d - rho e.
// With the factors of the stages x and B marked by the argument:
//   L   = gamma W - delta q(W)
//   g_lambda = 1 - L,  g_beta = rho(B) L - s(B),
//   g_alpha  = e(x) - rho(x) g_beta,
//   g_gamma  = -gamma W + gamma (psi(gamma + delta + 1) - psi(gamma)),
//   g_delta  = -delta Z + delta (psi(gamma + delta + 1) - psi(delta + 1)),
//   H(alpha, beta, lambda) = k c c' + terms of alpha and beta alone, with
//   k = -gamma W - delta q(W) s(W) and c = (rho(x) rho(B), -rho(B), 1).

#include "likelihood.h"

#include <algorithm>
#include <cmath>

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

namespace gkwreg {
namespace {

// Arguments outside this range are handled through their logarithm
bool in_range(double x) { return x > 1e-290 && x < 650.; }

// ---- Gamma functions ----

// Remainder of Stirling's formula for lgamma(x), x >= 10
double lgamma_rest(double x) {
  double r = 1. / (x * x);
  return (1. / 12. - r * (1. / 360. - r * (1. / 1260. - r * (1. / 1680. -
    r * (1. / 1188. - r * (691. / 360360. - r / 156.)))))) / x;
}

// log B(a, b); the Stirling form avoids differences of large lgamma values
double log_beta(double a, double b) {
  double p = std::min(a, b), q = std::max(a, b), s = p + q;
  if (p >= 10.) {
    return -0.5 * std::log(q) + M_LN_SQRT_2PI +
      (lgamma_rest(p) + lgamma_rest(q) - lgamma_rest(s)) +
      (p - 0.5) * std::log(p / s) + q * std::log1p(-p / s);
  }
  if (q >= 10.) {
    return Rf_lgammafn(p) + (lgamma_rest(q) - lgamma_rest(s)) +
      p - p * std::log(s) + (q - 0.5) * std::log1p(-p / s);
  }
  return Rf_lgammafn(p) + Rf_lgammafn(q) - Rf_lgammafn(s);
}

// log(x) - 1 / (2 x) - digamma(x), x >= 10
double digamma_rest(double x) {
  double f = 1. / (x * x);
  return f * (1. / 12. - f * (1. / 120. - f * (1. / 252. - f * (1. / 240. -
    f * (1. / 132. - f * (691. / 32760. - f / 12.))))));
}

// trigamma(x) - 1 / x - 1 / (2 x^2), x >= 10
double trigamma_rest(double x) {
  double f = 1. / (x * x);
  return f / x * (1. / 6. - f * (1. / 30. - f * (1. / 42. - f * (1. / 30. -
    f * (5. / 66. - f * (691. / 2730. - f * 7. / 6.))))));
}

double trigamma_fn(double x) {
  double sum = 0.;
  for (; x < 10.; x += 1.) sum += 1. / (x * x);
  return sum + 1. / x + 0.5 / (x * x) + trigamma_rest(x);
}

// first  = x (digamma(x + h) - digamma(x)),
// second = x^2 (trigamma(x) - trigamma(x + h)), for x, h > 0.
// The recurrence is applied to the differences, so every term is positive,
// and the factors x and x^2, applied term by term, keep the results in
// range for a tiny or a huge x.
void polygamma_differences(double x, double h, double &first, double &second) {
  double x0 = x, s = x + h;
  first = second = 0.;
  for (; x < 10.; x += 1., s += 1.) {
    double a = x0 / x, b = 1. / s, u = h * b * a;
    first += u;
    second += u * (a + x0 * b);
  }
  double h_s = h / s, x_s = x / s, ratio = x0 / x;
  double log_term = h > x ? x * std::log(s / x) : x * std::log1p(h / x);
  first += ratio *
    (log_term + 0.5 * h_s - x * (digamma_rest(s) - digamma_rest(x)));
  second += ratio * ratio * (x * h_s + 0.5 * h_s * (1. + x_s) +
    x * (x * trigamma_rest(x)) - x_s * x_s * (s * (s * trigamma_rest(s))));
}

// Terms of log B(gamma, delta + 1) and its derivatives in log(gamma) and
// log(delta)
struct BetaTerms {
  double value;             // log B(gamma, delta + 1)
  double gamma_1, gamma_2;  // gradient and curvature terms of log(gamma)
  double delta_1, delta_2;  // the same for log(delta)
  double cross;

  BetaTerms(double log_gamma, double log_delta) {
    double g = std::exp(log_gamma), delta = std::exp(log_delta);
    double d = delta + 1., share = delta / d;
    double first, second, common;
    // When one shape is near the limit of double precision the other is
    // negligible next to it: limits with relative error below exp(-300)
    if (log_delta > 600. && log_gamma < 300.) {
      value = Rf_lgammafn(g) - g * log_delta;
      gamma_1 = g * (log_delta - Rf_digamma(g));
      // g^2 trigamma(g) tends to 1, and trigamma(g) overflows for a tiny g
      gamma_2 = g < 1e-100 ? 1. : g * g * Rf_trigamma(g);
      delta_1 = delta_2 = cross = g;
      return;
    }
    if (log_gamma > 600. && log_delta < 300.) {
      value = Rf_lgammafn(d) - d * log_gamma;
      gamma_1 = gamma_2 = d;
      first = d * (log_gamma - Rf_digamma(d));
      second = d * d * Rf_trigamma(d);
      common = d;
    } else {
      value = log_beta(g, d);
      polygamma_differences(g, d, gamma_1, gamma_2);
      polygamma_differences(d, g, first, second);
      common = g * (d * trigamma_fn(g + d));
    }
    // From log(delta + 1) to log(delta)
    delta_1 = share * first;
    delta_2 = share * share * second;
    cross = share * common;
  }
};

// ---- One application of phi ----

struct Phi {
  double value, log_value;     // phi(x); its logarithm only where needed
  double q, s, rho, e, d, m;   // derivative factors, see the top

  // x and log(x); the logarithm is used when x is out of range
  Phi(double x, double log_x) : log_value(NA_REAL) {
    if (in_range(x)) {
      double small = std::exp(-x), complement;  // exp(-x), 1 - exp(-x)
      if (x > M_LN2) {
        complement = 1. - small;
        value = -std::log1p(-small);
      } else {
        complement = -std::expm1(-x);
        small = 1. - complement;
        value = -std::log(complement);
      }
      q = x * small / complement;
      double one_q;                             // 1 - q
      if (x < 0.3) {
        // Series of s = x / 2 + x^2 / 12 - ..., where x + q - 1 cancels
        double z = x * x;
        s = x * (0.5 + x * (1. / 12. - z * (1. / 720. - z * (1. / 30240. -
          z * (1. / 1209600. - z / 47900160.)))));
        one_q = x - s;
      } else {
        one_q = 1. - q;
        s = x - one_q;
      }
      rho = q / value;
      d = (1. + s) * one_q;
      // For large x, rho and s are both close to x
      if (x > 36.) {
        e = one_q + 0.5 * x * small;
        m = 0.5 * x * small * (1. - x);
        log_value = -x + 0.5 * small;
      } else {
        e = rho - s;
        m = d - rho * e;
      }
    } else if (log_x < 0.) {                    // x -> 0: phi = -log(x)
      value = -log_x + 0.5 * x;
      q = 1. - 0.5 * x;
      s = d = 0.5 * x;
      rho = e = q / value;
      m = d - rho * e;
    } else {                                    // x -> Inf: phi = exp(-x)
      value = std::exp(-x);
      q = x < 1e300 ? x * value : 0.;
      s = x - 1. + q;
      rho = d = x;
      e = 1.;
      m = 0.;
      log_value = -x;
    }
  }
};

// ---- Links ----

// Log of the inverse link and its first two derivatives in eta
struct Link {
  double value, first, second;

  Link(double eta, int code, double log_scale) {
    switch (code) {
      case 1:                                   // log
        value = eta;
        first = 1.;
        second = 0.;
        break;
      case 2: {                                 // logit
        double log_p = eta < 0. ? eta - std::log1p(std::exp(eta)) :
          -std::log1p(std::exp(-eta));
        value = log_scale + log_p;
        first = eta > 0. ? std::exp(-eta) / (1. + std::exp(-eta)) :
          1. / (1. + std::exp(eta));
        second = -first * std::exp(log_p);
        break;
      }
      case 3: {                                 // probit
        double log_p = Rf_pnorm5(eta, 0., 1., 1, 1);
        value = log_scale + log_p;
        first = std::exp(Rf_dnorm4(eta, 0., 1., 1) - log_p);
        // eta + first cancels in the left tail: asymptotic series
        double z = 1. / (eta * eta);
        double sum = eta < -50. ? -(1. - z * (2. - z * (10. - z * 74.))) / eta :
          eta + first;
        second = -first * sum;
        break;
      }
      case 4: {                                 // cauchy
        double log_p = Rf_pcauchy(eta, 0., 1., 1, 1);
        value = log_scale + log_p;
        first = std::exp(-std::log(M_PI) - std::log1p(eta * eta) - log_p);
        second = -first * (2. * eta / (1. + eta * eta) + first);
        break;
      }
      case 5: {                                 // cloglog
        // log(1 - exp(-u)) = -phi(u) with u = exp(eta)
        Phi p(std::exp(eta), eta);
        value = log_scale - p.value;
        first = p.q;
        second = -p.q * p.s;
        break;
      }
      default:
        value = first = second = NA_REAL;
    }
  }
};

// ---- One observation ----

// Log-density without the terms in gamma and delta, and the factors of its
// derivatives
struct Chain {
  double base;                 // terms free of gamma and delta
  double W, log_W, Z, q, s;    // W, Z = phi(W) and its factors q, s
  double rho_x, e_x, m_x;      // stage x
  double rho_B, s_B, e_B, d_B; // stage B
  bool far;                    // V = x - log(beta) to double precision

  Chain(double t, double log_t, double log_alpha, double log_beta,
        double log_lambda) : log_W(NA_REAL), m_x(0.), s_B(0.), d_B(0.) {
    double x = std::exp(log_alpha) * t;
    far = x > 1e4 && log_beta < x - 800.;
    if (far) {
      // B < exp(-800), so V = -log(B) = x - log(beta), also if x overflows
      double ratio = log_beta / x;
      double V = x - log_beta;
      log_W = log_lambda + log_alpha + log_t + std::log1p(-ratio);
      W = std::exp(log_W);
      base = log_alpha + log_lambda + t;
      rho_x = 1. / (1. - ratio);               // x / V
      rho_B = e_B = 1. / V;
      e_x = 1.;
    } else {
      Phi first(x, log_alpha + log_t);
      double A = first.value, B = std::exp(log_beta) * A, log_B = 0.;
      if (!in_range(A) || !in_range(B)) {
        log_B = log_beta +
          (ISNAN(first.log_value) ? std::log(A) : first.log_value);
        B = std::exp(log_B);
      }
      Phi second(B, log_B);
      double V = second.value;
      W = std::exp(log_lambda) * V;
      if (!in_range(V) || !in_range(W)) {
        log_W = log_lambda +
          (ISNAN(second.log_value) ? std::log(V) : second.log_value);
        W = std::exp(log_W);
      }
      // log(beta) - x + V = log(B / (1 - exp(-B))) - log(A exp(x)): the
      // second form has no cancellation for a large x
      double ratio_term = log_beta - x + V;
      if (x > 36. && B < 1e-3) ratio_term = B * (0.5 - B / 24.);
      if (x > 36.) ratio_term -= 0.5 * std::exp(-x);
      base = log_alpha + log_lambda + t + (A - B) + ratio_term;
      rho_x = first.rho;
      e_x = first.e;
      m_x = first.m;
      rho_B = second.rho;
      s_B = second.s;
      e_B = second.e;
      d_B = second.d;
    }
    Phi third(W, log_W);
    Z = third.value;
    q = third.q;
    s = third.s;
  }
};

// exp(log_factor) * x, through the logarithm when the factor is huge
double scaled(double log_factor, double x) {
  return log_factor > 600. ? std::exp(log_factor + std::log(x)) :
    std::exp(log_factor) * x;
}

// Position of the pair (j, k), j <= k, among the 15 second derivatives
const int kPair[5][5] = {
  {0, 1, 2, 3, 4}, {1, 5, 6, 7, 8}, {2, 6, 9, 10, 11}, {3, 7, 10, 12, 13},
  {4, 8, 11, 13, 14}
};

// Sum of w[i] x[i] with four partial sums, which lets the compiler vectorize
double weighted_sum(const double *w, const double *x, int n) {
  double a = 0., b = 0., c = 0., d = 0.;
  int i = 0;
  for (; i + 3 < n; i += 4) {
    a += w[i] * x[i];
    b += w[i + 1] * x[i + 1];
    c += w[i + 2] * x[i + 2];
    d += w[i + 3] * x[i + 3];
  }
  for (; i < n; i++) a += w[i] * x[i];
  return (a + b) + (c + d);
}

}  // namespace

double negative_loglik(const Model &model, const double *b, int order,
                       std::vector<double> &gradient,
                       std::vector<double> &hessian,
                       std::vector<double> *scores) {
  const std::size_t n = model.n, p = model.ncoef();

  // Log-parameters and link derivatives; equal neighbors are computed once
  std::vector<Link> links[5];
  std::vector<double> eta(n);
  for (int k = 0; k < 5; k++) {
    if (!model.ncol[k]) {
      Link fixed(model.fixed[k], 1, 0.);
      links[k].assign(n, fixed);
      continue;
    }
    std::fill(eta.begin(), eta.end(), 0.);
    for (int j = 0; j < model.ncol[k]; j++) {
      const double *x = model.X[k] + j * n;
      double coef = b[model.offset[k] + j];
      for (std::size_t i = 0; i < n; i++) eta[i] += x[i] * coef;
    }
    links[k].reserve(n);
    for (std::size_t i = 0; i < n; i++) {
      links[k].push_back(i > 0 && eta[i] == eta[i - 1] ? links[k][i - 1] :
        Link(eta[i], model.link[k], model.log_scale[k]));
    }
  }

  // First and second derivatives of the log-density in the linear predictors
  std::vector<double> G(order > 0 ? 5 * n : 0), H(order > 1 ? 15 * n : 0);
  double nll = 0., last_gamma = NA_REAL, last_delta = NA_REAL;
  BetaTerms beta(0., 0.);

  for (std::size_t i = 0; i < n; i++) {
    double log_gamma = links[2][i].value, log_delta = links[3][i].value;
    Chain c(model.t[i], model.log_t[i], links[0][i].value, links[1][i].value,
            links[4][i].value);
    if (log_gamma != last_gamma || log_delta != last_delta) {
      beta = BetaTerms(log_gamma, log_delta);
      last_gamma = log_gamma;
      last_delta = log_delta;
    }

    // gamma W, delta Z and delta q(W)
    double gamma_W, delta_Z = 0., delta_q = 0.;
    if (in_range(c.W)) {
      gamma_W = scaled(log_gamma, c.W);
      if (log_delta > R_NegInf) {
        delta_Z = scaled(log_delta, c.Z);
        delta_q = scaled(log_delta, c.q);
      }
    } else {
      gamma_W = std::exp(log_gamma + c.log_W);
      if (log_delta > R_NegInf) {
        // For W -> Inf: Z = exp(-W) and q = W exp(-W)
        bool large = c.log_W > 0.;
        delta_Z = large ? std::exp(log_delta - c.W) :
          scaled(log_delta, c.Z);
        delta_q = large ? std::exp(log_delta + c.log_W - c.W) :
          scaled(log_delta, c.q);
      }
    }
    // Row i adds w[i] times its log-density; no product without weights
    if (model.w) {
      nll -= model.w[i] * (c.base - gamma_W - delta_Z - beta.value);
    } else {
      nll -= c.base - gamma_W - delta_Z - beta.value;
    }
    if (order < 1) continue;

    // Score in the log-parameters. The recursion from lambda back to alpha
    // keeps the relative accuracy for a large x
    double L = gamma_W - delta_q;
    double g[5];
    g[1] = c.rho_B * L - c.s_B;
    g[0] = c.far ? 1. - c.rho_x * L : c.e_x - c.rho_x * g[1];
    g[2] = beta.gamma_1 - gamma_W;
    g[3] = beta.delta_1 - delta_Z;
    g[4] = 1. - L;
    if (model.w) {
      for (int k = 0; k < 5; k++) {
        G[k * n + i] = model.w[i] * (g[k] * links[k][i].first);
      }
    } else {
      for (int k = 0; k < 5; k++) G[k * n + i] = g[k] * links[k][i].first;
    }
    if (order < 2) continue;

    // Second derivatives in the log-parameters
    double k_lambda = -gamma_W - (delta_q == 0. ? 0. : delta_q * c.s);
    double k_beta = c.rho_B * c.e_B * L - c.d_B;
    double c_alpha = c.far ? c.rho_x : c.rho_x * c.rho_B, c_beta = -c.rho_B;
    double h[15];
    h[5] = k_lambda * c_beta * c_beta + k_beta;
    if (c.far) {
      h[0] = c_alpha * (c_alpha * (k_lambda + L) - L);
      h[1] = -c_alpha * c.rho_B * (k_lambda + L);
    } else {
      h[0] = -c.m_x - c.rho_x * c.e_x * g[1] + c.rho_x * c.rho_x * h[5];
      h[1] = -c.rho_x * h[5];
    }
    h[2] = -gamma_W * c_alpha;
    h[3] = delta_q * c_alpha;
    h[4] = k_lambda * c_alpha;
    h[6] = -gamma_W * c_beta;
    h[7] = delta_q * c_beta;
    h[8] = k_lambda * c_beta;
    h[9] = g[2] - beta.gamma_2;
    h[10] = beta.cross;
    h[11] = -gamma_W;
    // log(delta) enters the beta function through log(delta + 1)
    h[12] = g[3] - beta.delta_2;
    h[13] = delta_q;
    h[14] = k_lambda;

    // Chain rule for the links
    for (int j = 0; j < 5; j++) {
      for (int k = j; k < 5; k++) {
        double value = h[kPair[j][k]] * links[j][i].first * links[k][i].first;
        if (j == k) value += g[j] * links[j][i].second;
        if (model.w) value *= model.w[i];
        H[kPair[j][k] * n + i] = value;
      }
    }
  }

  if (order > 0) {
    gradient.assign(p, 0.);
    for (int k = 0; k < 5; k++) {
      for (int j = 0; j < model.ncol[k]; j++) {
        gradient[model.offset[k] + j] =
          -weighted_sum(G.data() + k * n, model.X[k] + j * n, model.n);
      }
    }
  }
  if (order > 1) {
    hessian.assign(p * p, 0.);
    std::vector<double> w(n);
    for (int k = 0; k < 5; k++) {
      for (int j = 0; j < model.ncol[k]; j++) {
        const double *x = model.X[k] + j * n;
        std::size_t row = model.offset[k] + j;
        for (int l = k; l < 5; l++) {
          if (!model.ncol[l]) continue;
          const double *second = H.data() + kPair[k][l] * n;
          for (std::size_t i = 0; i < n; i++) w[i] = second[i] * x[i];
          for (int m = l == k ? j : 0; m < model.ncol[l]; m++) {
            std::size_t col = model.offset[l] + m;
            hessian[row + p * col] = hessian[col + p * row] =
              -weighted_sum(w.data(), model.X[l] + m * n, model.n);
          }
        }
      }
    }
  }
  if (order > 0 && scores) scores->swap(G);
  return R_FINITE(nll) ? nll : R_PosInf;
}

}  // namespace gkwreg

// Arguments: y, the response; w, the case weights or NULL; X, a list of five
// design matrices, NULL for a
// parameter fixed by the family; link and log_scale, the link codes and log
// link scales; fixed, the log values of the fixed parameters; b, the
// coefficients; order, 0 for the value, 1 for the gradient as well and 2 for
// the Hessian as well; want_scores, whether to return, with order 1 or 2, the
// n x 5 matrix of derivatives of each row in the linear predictors. Returns a
// list with the value, gradient, Hessian and scores.
extern "C" SEXP gkw_likelihood(SEXP y, SEXP w, SEXP X, SEXP link,
                               SEXP log_scale, SEXP fixed, SEXP b,
                               SEXP order, SEXP want_scores) {
  if (!Rf_isReal(y) || !Rf_isNewList(X) || Rf_length(X) != 5 ||
      !Rf_isInteger(link) || Rf_length(link) != 5 ||
      !Rf_isReal(log_scale) || Rf_length(log_scale) != 5 ||
      !Rf_isReal(fixed) || Rf_length(fixed) != 5 || !Rf_isReal(b)) {
    Rf_error("invalid arguments");
  }
  // All checks that can stop are done before any C++ object is created
  int n = Rf_length(y), p = 0, want = Rf_asInteger(order);
  bool rows = Rf_asLogical(want_scores) == TRUE && want > 0;
  for (int k = 0; k < 5; k++) {
    SEXP x = VECTOR_ELT(X, k);
    if (Rf_isNull(x)) continue;
    if (!Rf_isReal(x) || !Rf_isMatrix(x) || Rf_nrows(x) != n) {
      Rf_error("the response and the design matrices do not conform");
    }
    if (INTEGER(link)[k] < 1 || INTEGER(link)[k] > 5) {
      Rf_error("unknown link code %d", INTEGER(link)[k]);
    }
    p += Rf_ncols(x);
  }
  if (Rf_length(b) != p) Rf_error("'b' must have length %d", p);
  if (!Rf_isNull(w) && (!Rf_isReal(w) || Rf_length(w) != n)) {
    Rf_error("'w' must be NULL or a double vector of length %d", n);
  }

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP value = Rf_allocVector(REALSXP, 1);
  SET_VECTOR_ELT(out, 0, value);
  if (want > 0) SET_VECTOR_ELT(out, 1, Rf_allocVector(REALSXP, p));
  if (want > 1) SET_VECTOR_ELT(out, 2, Rf_allocMatrix(REALSXP, p, p));
  if (rows) SET_VECTOR_ELT(out, 3, Rf_allocMatrix(REALSXP, n, 5));
  bool failed = false;
  try {
    gkwreg::Model model;
    model.n = n;
    model.w = Rf_isNull(w) ? NULL : REAL(w);
    for (int i = 0; i < n; i++) {
      model.t.push_back(-std::log(REAL(y)[i]));
      model.log_t.push_back(std::log(model.t[i]));
    }
    model.offset[0] = 0;
    for (int k = 0; k < 5; k++) {
      SEXP x = VECTOR_ELT(X, k);
      model.X[k] = Rf_isNull(x) ? NULL : REAL(x);
      model.ncol[k] = Rf_isNull(x) ? 0 : Rf_ncols(x);
      model.offset[k + 1] = model.offset[k] + model.ncol[k];
      model.link[k] = INTEGER(link)[k];
      model.log_scale[k] = REAL(log_scale)[k];
      model.fixed[k] = REAL(fixed)[k];
    }
    std::vector<double> gradient, hessian, scores;
    REAL(value)[0] = gkwreg::negative_loglik(model, REAL(b), want, gradient,
                                             hessian, rows ? &scores : NULL);
    if (want > 0) {
      std::copy(gradient.begin(), gradient.end(), REAL(VECTOR_ELT(out, 1)));
    }
    if (want > 1) {
      std::copy(hessian.begin(), hessian.end(), REAL(VECTOR_ELT(out, 2)));
    }
    if (rows) {
      std::copy(scores.begin(), scores.end(), REAL(VECTOR_ELT(out, 3)));
    }
  } catch (...) {
    failed = true;
  }
  UNPROTECT(1);
  if (failed) Rf_error("the log-likelihood could not be computed");
  return out;
}
