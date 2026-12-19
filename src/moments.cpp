// Mean and variance of the Generalized Kumaraswamy (GKw) distribution.
//
// W = (1 - (1 - Y^alpha)^beta)^lambda has a Beta(gamma, delta + 1)
// distribution, and Y is an explicit increasing function of x = logit(W). The
// density of x is log-concave, so its mode and tails are easy to locate. The
// moments are integrals over x: by the trapezoidal rule with step halving when
// that converges, and by adaptive Gauss-Kronrod quadrature otherwise.

#include <algorithm>
#include <cmath>
#include <vector>

#include <R.h>
#include <Rinternals.h>

namespace {

// Relative error required of each moment, and the larger error above which a
// moment is reported as missing
const double kTolerance = 1e-11;
const double kMaxError = 1e-8;
// Smallest moment returned: below it the terms of the sums lose digits to
// underflow
const double kSmallest = 1e-290;
// Fall of the log-density, or of a weighted log-density, at the window ends
const double kWindowDrop = 41.;
// Bounds on the work for one row
const std::size_t kMaxPanels = 2000;
const int kMaxRounds = 30;

// 15-point Gauss-Kronrod rule on (-1, 1): nodes, weights and the weights of
// the embedded 7-point Gauss rule, whose nodes have odd index
const double kNode[8] = {
  0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
  0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
  0.586087235467691130294144258693, 0.405845151377397166906606412076961,
  0.207784955007898467600689403773245, 0.
};
const double kWeight[8] = {
  0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
  0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
  0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
  0.204432940075298892414161999234649, 0.209482141084727828012999174891714
};
const double kGauss[4] = {
  0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
  0.381830050505118944950369775488975, 0.417959183673469387755102040816327
};

// log(-log(1 - exp(-v))) for v > 0, given v and log(v). For small v,
// -log(1 - exp(-v)) = -log(v) + v / 2 + ...; for large v it is exp(-v).
double log_phi(double v, double log_v) {
  if (v < 1e-9) return std::log(-log_v + 0.5 * v);
  if (v > 37.) return -v;
  return std::log(v < M_LN2 ? -std::log(-std::expm1(-v)) :
                    -std::log1p(-std::exp(-v)));
}

// -log(1 - exp(-v)) for v > 0, given v and log(v)
double phi(double v, double log_v) {
  if (v < 1e-9) return -log_v + 0.5 * v;
  if (v > 37.) return std::exp(-v);
  return v < M_LN2 ? -std::log(-std::expm1(-v)) : -std::log1p(-std::exp(-v));
}

// Derivative of log_phi in log(v)
double slope_log_phi(double v, double log_v) {
  if (v < 1e-300) return 1. / log_v;
  if (v > 700.) return -v;
  return -v / std::expm1(v) / phi(v, log_v);
}

// One row of log-parameters; log_delta is -Inf where delta is 0. beta and
// lambda are used on the log scale only, so they may be outside the range of
// a double.
class Row {
public:
  Row(double log_alpha, double log_beta, double log_gamma, double log_delta,
      double log_lambda)
    : log_alpha_(log_alpha), alpha_(std::exp(log_alpha)), log_beta_(log_beta),
      gamma_(std::exp(log_gamma)), shape2_(std::exp(log_delta) + 1.),
      log_lambda_(log_lambda), mode_(log_gamma - std::log(shape2_)) {}

  // Positions are u = x - mode, where the log-density of x is largest
  double mode() const { return mode_; }

  // Approximate standard deviation of x
  double scale() const { return std::sqrt(1. / gamma_ + 1. / shape2_); }

  // -log(Y) at u
  double minus_log_y(double u) const {
    double x = mode_ + u;
    // -log(W), with W = 1 / (1 + exp(-x))
    double w = x > 0. ? std::log1p(std::exp(-x)) : -x + std::log1p(std::exp(x));
    double log_v = (x > 37. ? -x : std::log(w)) - log_lambda_;
    double log_a = log_phi(std::exp(log_v), log_v) - log_beta_;
    double a = std::exp(log_a);
    // phi(a) = exp(-a) can underflow where its ratio to alpha does not
    if (a > 700.) return std::exp(-a - log_alpha_);
    return phi(a, log_a) / alpha_;
  }

  // u at which -log(Y) = t
  double position(double t) const {
    double a = alpha_ * t;
    double log_b = log_phi(a, log_alpha_ + std::log(t)) + log_beta_;
    double log_w = log_phi(std::exp(log_b), log_b) + log_lambda_;
    double w = std::exp(log_w);
    double x = w < 1e-9 ? -log_w : w > 37. ? -w : -std::log(std::expm1(w));
    return x - mode_;
  }

  // Log-density of x at u minus its value at the mode:
  //   gamma u - (gamma + shape2) log(1 + r (exp(u) - 1)),
  // r = gamma / (gamma + shape2). It is written for the smaller shape, by the
  // reflection of u, so that one huge shape causes no cancellation; noise()
  // covers the case of two. `slope` receives the derivative.
  double log_density(double u, double *slope = 0) const {
    bool flip = gamma_ > shape2_;
    double small = flip ? shape2_ : gamma_;
    double v = flip ? -u : u;
    double total = gamma_ + shape2_;
    double r = small / total;
    double log_term, q;
    if (v > 30.) {
      double e = v + std::log(r);
      double exp_e = std::exp(e);
      log_term = exp_e < 1e15 ? std::log1p(exp_e - r) : e;
      q = std::exp(e - log_term);
    } else {
      log_term = std::log1p(r * std::expm1(v));
      q = r * std::exp(v - log_term);
    }
    if (slope) {
      *slope = small - total * q;
      if (flip) *slope = -*slope;
    }
    return small * v - total * log_term;
  }

  // Position on one side (-1 or 1) of the mode where the log-density has
  // fallen by about `drop`: doubling, then safeguarded Newton steps on the
  // logarithm of the fall
  double edge(double start, int side, double drop) const {
    double inside = 0., u = side * start, slope;
    for (int k = 0; k < 2000 && log_density(u) > -drop; k++) {
      inside = u;
      u *= 2.;
    }
    double outside = u;
    for (int k = 0; k < 80; k++) {
      double f = log_density(u, &slope);
      if (f > -drop) inside = u; else outside = u;
      double low = std::min(inside, outside), high = std::max(inside, outside);
      double next = f < 0. && slope != 0. ?
        u - std::log(-f / drop) * f / slope : low - 1.;
      if (!(next > low && next < high)) next = 0.5 * (low + high);
      bool done = std::fabs(next - u) < 1e-3 * std::fabs(next) ||
        high - low < 1e-3 * std::fabs(high);
      u = next;
      if (done) break;
    }
    return u;
  }

  // Rounding error of the moments of a concentrated distribution, relative to
  // its standard deviation `sd`: the error of Y or 1 - Y at the mode, from
  // the rounding of each step of minus_log_y(), plus that of the log-density
  double noise(double sd, bool upper) const {
    const double eps = 2.220446e-16;
    double x = mode_;
    double w = x > 0. ? std::log1p(std::exp(-x)) : -x + std::log1p(std::exp(x));
    double log_w = x > 37. ? -x : std::log(w);
    double log_v = log_w - log_lambda_, v = std::exp(log_v);
    double log_b = log_phi(v, log_v);
    double log_a = log_b - log_beta_, a = std::exp(log_a);
    // d log(w) / dx = -1 / ((1 + exp(x)) w), which tends to -1 for large x
    double slope_w = x > 37. ? 1. : 1. / ((1. + std::exp(x)) * w);
    double error_v = eps * (1. + std::fabs(x) * slope_w + std::fabs(log_w) +
      std::fabs(log_lambda_));
    double error_a = eps * (1. + std::fabs(log_b) + std::fabs(log_beta_)) +
      std::fabs(slope_log_phi(v, log_v)) * error_v;
    double t = minus_log_y(0.);
    double error_t = t * (eps + std::fabs(slope_log_phi(a, log_a)) * error_a);
    double y = std::exp(-t);
    double error_y = y > 0. ? y * (error_t + (upper ? 0. : eps)) : 0.;
    // The errors above are bounds for one node; they partly cancel in the sums
    return 0.5 * (error_y / sd +
      eps * std::sqrt(std::min(gamma_, shape2_)));
  }

private:
  double log_alpha_, alpha_, log_beta_, gamma_, shape2_, log_lambda_, mode_;
};

// Log of the density times Y^power, or times (1 - Y)^power if `upper`
double log_integrand(const Row &row, double u, int power, bool upper) {
  double t = row.minus_log_y(u);
  double log_factor = upper ?
    (t > 0. ? std::log(-std::expm1(-t)) : R_NegInf) : -t;
  return row.log_density(u) + power * log_factor;
}

// One panel of the integration range with the density (times the quadrature
// weight), Y and 1 - Y at its nodes
struct Panel {
  double low, high;
  double weight[15], y[15], z[15];

  Panel(const Row &row, double low_, double high_) : low(low_), high(high_) {
    double center = 0.5 * (low + high), half = 0.5 * (high - low);
    for (int j = 0; j < 15; j++) {
      int i = j < 8 ? j : 14 - j;
      double u = center + (j < 8 ? -half : half) * kNode[i];
      double t = row.minus_log_y(u);
      weight[j] = half * kWeight[i] * std::exp(row.log_density(u));
      y[j] = std::exp(-t);
      z[j] = -std::expm1(-t);
    }
  }

  // Integral of the density times `value`; `error` receives the difference
  // to the 7-point rule
  double integral(const double *value, double *error) const {
    double kronrod = 0., gauss = 0.;
    for (int j = 0; j < 15; j++) {
      int i = j < 8 ? j : 14 - j;
      double term = weight[j] * value[j];
      kronrod += term;
      if (i % 2 == 1) gauss += term * kGauss[i / 2] / kWeight[i];
    }
    *error = std::fabs(kronrod - gauss);
    return kronrod;
  }
};

// Relative error of the 15-point rule from the relative difference to the
// 7-point rule, as in QUADPACK: (200 d)^1.5 when that is below 1
double rule_error(double difference, double total) {
  double d = 200. * difference / total;
  return d < 1. ? d * std::sqrt(d) : d;
}

// Panel limits: the window that holds the density and its products with Y,
// Y^2, 1 - Y and (1 - Y)^2, split at their peaks and at fixed values of the
// fall of the density, of x and of Y
std::vector<double> panel_limits(const Row &row) {
  const double levels[] = {1e-12, 1e-6, 1e-3, 0.02, 0.1, 0.5, 1., 2., 4., 8.,
                           16., 40., 100., 300., 700.};
  double scale = row.scale();
  double far_low = row.edge(scale, -1, 1400.);
  double far_high = row.edge(scale, 1, 1400.);

  // Candidate positions for the peaks, which can be far in the tails
  std::vector<double> scan;
  scan.push_back(0.);
  scan.push_back(far_low);
  scan.push_back(far_high);
  for (double level : levels) {
    double u = row.position(level);
    if (u > far_low && u < far_high) scan.push_back(u);
  }
  double shrink = 1.;
  for (int k = 0; k < 24; k++) {
    shrink *= 0.6;
    scan.push_back(far_low * shrink);
    scan.push_back(far_high * shrink);
  }
  std::sort(scan.begin(), scan.end());

  std::vector<double> cuts;
  double fall[2] = {0., 0.};
  for (int upper = 0; upper < 2; upper++) {
    for (int power = 1; power <= 2; power++) {
      std::size_t best = 0;
      double peak = R_NegInf;
      for (std::size_t i = 0; i < scan.size(); i++) {
        double f = log_integrand(row, scan[i], power, upper == 1);
        if (f > peak) {
          peak = f;
          best = i;
        }
      }
      // Golden section search between the neighbors of the best position
      const double ratio = 0.6180339887498949;
      double low = scan[best > 0 ? best - 1 : 0];
      double high = scan[std::min(best + 1, scan.size() - 1)];
      double a = high - ratio * (high - low), b = low + ratio * (high - low);
      double fa = log_integrand(row, a, power, upper == 1);
      double fb = log_integrand(row, b, power, upper == 1);
      for (int k = 0; k < 40 && high - low > 1e-3 * scale; k++) {
        if (fa > fb) {
          high = b; b = a; fb = fa;
          a = high - ratio * (high - low);
          fa = log_integrand(row, a, power, upper == 1);
        } else {
          low = a; a = b; fa = fb;
          b = low + ratio * (high - low);
          fb = log_integrand(row, b, power, upper == 1);
        }
      }
      double top = 0.5 * (low + high);
      cuts.push_back(scan[best]);
      cuts.push_back(top);
      peak = std::max(peak, std::max(fa, fb));
      if (!R_FINITE(peak)) continue;
      fall[upper] = std::min(fall[upper], peak);

      // Limits at growing distances from the peak, down to a negligible
      // value: the peak can be much narrower than the window
      for (int side = -1; side <= 1; side += 2) {
        double level = 2.;
        double step = 0.01 * std::min(scale, 1.);
        for (int k = 0; k < 60 && level < kWindowDrop; k++, step *= 2.) {
          double u = top + side * step;
          if (u < far_low || u > far_high) break;
          double f = peak - log_integrand(row, u, power, upper == 1);
          if (f >= level) {
            cuts.push_back(u);
            while (level <= f && level < kWindowDrop) level *= 2.5;
          }
        }
      }
    }
  }

  // Y grows with u: the peaks of Y^k are on the right, those of (1 - Y)^k on
  // the left
  double low = row.edge(scale, -1, kWindowDrop - fall[1]);
  double high = row.edge(scale, 1, kWindowDrop - fall[0]);
  cuts.push_back(low);
  cuts.push_back(high);
  cuts.push_back(0.);
  for (double drop : {0.7, 4., 14.}) {
    cuts.push_back(row.edge(std::min(scale, -low), -1, drop));
    cuts.push_back(row.edge(std::min(scale, high), 1, drop));
  }
  // For a small gamma the density changes over a distance of about 1 next to
  // the mode inside a window that is much wider
  for (double u = 4.; u < high - low; u *= 4.) {
    cuts.push_back(-u);
    cuts.push_back(u);
  }
  for (double x : {-6., 0., 6.}) cuts.push_back(x - row.mode());
  for (double level : {1e-12, 1e-6, 1e-2, 0.2, 1., 3., 9., 40.}) {
    cuts.push_back(row.position(level));
  }

  std::vector<double> limits;
  for (double u : cuts) {
    if (R_FINITE(u) && u >= low && u <= high) limits.push_back(u);
  }
  std::sort(limits.begin(), limits.end());
  // Equal limits, up to rounding, are merged; both window ends are kept. The
  // comparison is local: panels of width 1 matter in a window of any width
  std::vector<double> out(1, limits.front());
  for (std::size_t i = 1; i + 1 < limits.size(); i++) {
    double tiny = 1e-15 * std::fabs(limits[i]);
    if (limits[i] - out.back() > tiny && high - limits[i] > tiny) {
      out.push_back(limits[i]);
    }
  }
  out.push_back(limits.back());
  return out;
}

// Trapezoidal rule in v, with u = width sinh(v), between the points where the
// density is negligible. It converges geometrically for analytic integrands
// that vanish at both ends. Returns false, and the row is left to the adaptive
// rule, unless two successive steps agree on every integral and the end terms
// are negligible. The error of a step is about the square of its difference to
// the previous one, so the differences allowed are larger than the error.
bool trapezoidal_moments(const Row &row, double *mean, double *variance) {
  const int kIntervals = 256, kFirstStride = 8;
  const double kAgreement = 1e-10, kNegligible = 1e-15;
  double scale = row.scale();
  double width = std::min(3. * scale, 2.);
  // The integrals of Y^2 and (1 - Y)^2 are at least about their values at the
  // mode, so the density has to fall further when one of these is small
  double t_mode = row.minus_log_y(0.);
  double z_mode = -std::expm1(-t_mode);
  if (!(t_mode < 300. && z_mode > 1e-150)) return false;
  double drop_low = kWindowDrop - 2. * std::log(z_mode);
  double drop_high = kWindowDrop + 2. * t_mode;
  double low = std::asinh(row.edge(scale, -1, drop_low) / width);
  double high = std::asinh(row.edge(scale, 1, drop_high) / width);
  double step = (high - low) / kIntervals;
  double f[kIntervals + 1], y[kIntervals + 1], z[kIntervals + 1];
  double previous[4] = {0., 0., 0., 0.};

  for (int stride = kFirstStride; stride >= 1; stride /= 2) {
    double mass = 0., sum_y = 0., sum_z = 0., sum_sq = 0.;
    for (int i = 0; i <= kIntervals; i += stride) {
      // Nodes of the previous step are kept
      if (stride == kFirstStride || (i / stride) % 2 == 1) {
        double v = low + i * step;
        double u = width * std::sinh(v), t = row.minus_log_y(u);
        f[i] = std::exp(row.log_density(u)) * std::cosh(v);
        y[i] = std::exp(-t);
        z[i] = -std::expm1(-t);
      }
      mass += f[i];
      sum_y += f[i] * y[i];
      sum_z += f[i] * z[i];
    }
    // Deviations on the scale of 1 - Y when the mass is next to 1
    double mean_y = sum_y / mass, mean_z = sum_z / mass;
    bool upper = mean_y > 0.5;
    double sq_ends = 0.;
    for (int i = 0; i <= kIntervals; i += stride) {
      double d = upper ? z[i] - mean_z : y[i] - mean_y;
      double sq = f[i] * d * d;
      sum_sq += sq;
      if (i == 0 || i == kIntervals) sq_ends += sq;
    }
    // Y is largest at the right end and 1 - Y at the left end
    if (!(f[kIntervals] * y[kIntervals] <= kNegligible * sum_y &&
          f[0] * z[0] <= kNegligible * sum_z &&
          sq_ends <= kNegligible * sum_sq && mean_y >= kSmallest &&
          sum_sq >= kSmallest * mass)) return false;

    double value[4] = {stride * mass, mean_y, mean_z, sum_sq / mass};
    bool agree = true;
    for (int k = 0; k < 4; k++) {
      if (!(std::fabs(value[k] - previous[k]) <= kAgreement * value[k])) {
        agree = false;
      }
      previous[k] = value[k];
    }
    if (agree) {
      *mean = mean_y;
      *variance = value[3];
      return true;
    }
  }
  return false;
}

// Adaptive Gauss-Kronrod rule; NA for a moment whose error estimate is above
// kMaxError or that is below kSmallest
void adaptive_moments(const Row &row, double *mean, double *variance) {
  *mean = *variance = NA_REAL;
  std::vector<double> limits = panel_limits(row);
  std::vector<Panel> panels;
  for (std::size_t i = 1; i < limits.size(); i++) {
    panels.push_back(Panel(row, limits[i - 1], limits[i]));
  }
  const std::vector<double> one(15, 1.);

  for (int round = 0; round < kMaxRounds; round++) {
    std::size_t n = panels.size();
    double mass = 0., sum_y = 0., sum_z = 0., sum_sq = 0., unused;
    for (const Panel &p : panels) {
      mass += p.integral(&one[0], &unused);
      sum_y += p.integral(p.y, &unused);
      sum_z += p.integral(p.z, &unused);
    }
    // Squared deviations from the mean, on the scale of 1 - Y when the mass
    // is next to 1, so that they keep their digits
    double mean_y = sum_y / mass, mean_z = sum_z / mass;
    bool upper = mean_y > 0.5;
    std::vector<double> sq_error(n);
    for (std::size_t i = 0; i < n; i++) {
      double sq[15];
      for (int j = 0; j < 15; j++) {
        double d = upper ? panels[i].z[j] - mean_z : panels[i].y[j] - mean_y;
        sq[j] = d * d;
      }
      sum_sq += panels[i].integral(sq, &sq_error[i]);
    }

    // Panels whose error is too large for a moment are halved
    double error_mean = 0., error_variance = 0.;
    std::vector<Panel> next;
    bool split = false;
    for (std::size_t i = 0; i < n; i++) {
      const Panel &p = panels[i];
      double e0, ey, ez;
      p.integral(&one[0], &e0);
      p.integral(p.y, &ey);
      p.integral(p.z, &ez);
      double em = std::max(rule_error(e0, mass),
        std::max(rule_error(ey, sum_y), rule_error(ez, sum_z)));
      double ev = std::max(em, rule_error(sq_error[i], sum_sq));
      error_mean += em;
      error_variance += ev;
      double tiny = 1e-15 * std::max(std::fabs(p.low), std::fabs(p.high));
      if (ev > kTolerance && p.high - p.low > tiny && n < kMaxPanels) {
        double middle = 0.5 * (p.low + p.high);
        next.push_back(Panel(row, p.low, middle));
        next.push_back(Panel(row, middle, p.high));
        split = true;
      } else {
        next.push_back(p);
      }
    }

    if (!split || round + 1 == kMaxRounds) {
      if (mean_y >= kSmallest && error_mean <= kMaxError) {
        *mean = mean_y;
        if (sum_sq / mass >= kSmallest && error_variance <= kMaxError) {
          *variance = sum_sq / mass;
        }
      }
      return;
    }
    panels.swap(next);
  }
}

// Mean and variance for one row; the variance is NA when its estimated
// rounding error is above kMaxError
void moments(const Row &row, double *mean, double *variance) {
  if (!trapezoidal_moments(row, mean, variance)) {
    adaptive_moments(row, mean, variance);
  }
  if (!ISNAN(*variance) &&
      !(row.noise(std::sqrt(*variance), *mean > 0.5) <= kMaxError)) {
    *variance = NA_REAL;
  }
}

}  // namespace

// log_params: n x 5 double matrix with the logarithms of alpha, beta, gamma,
// delta and lambda. Returns an n x 2 matrix: mean and variance.
extern "C" SEXP gkw_moments(SEXP log_params) {
  if (!Rf_isReal(log_params) || !Rf_isMatrix(log_params) ||
      Rf_ncols(log_params) != 5) {
    Rf_error("'log_params' must be a double matrix with 5 columns");
  }
  R_xlen_t n = Rf_nrows(log_params);
  const double *p = REAL(log_params);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, 2));
  double *value = REAL(out);
  for (R_xlen_t i = 0; i < n; i++) {
    // No C++ object is alive here, so an interrupt leaks no memory
    if (i % 100 == 0) R_CheckUserInterrupt();
    try {
      moments(Row(p[i], p[i + n], p[i + 2 * n], p[i + 3 * n], p[i + 4 * n]),
              &value[i], &value[i + n]);
    } catch (...) {
      value[i] = value[i + n] = NA_REAL;
    }
  }
  UNPROTECT(1);
  return out;
}
