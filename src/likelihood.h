// Negative log-likelihood of GKw regression with closed-form derivatives.
#ifndef GKWREG_LIKELIHOOD_H
#define GKWREG_LIKELIHOOD_H

#include <cstddef>
#include <vector>

namespace gkwreg {

// Data of a model. Index k = 0, ..., 4 is alpha, beta, gamma, delta, lambda.
struct Model {
  int n;                          // observations
  std::vector<double> t, log_t;   // -log(y) and its logarithm
  const double *X[5];             // n x ncol design, or NULL if k is fixed
  int ncol[5];                    // number of coefficients; 0 if k is fixed
  int offset[6];                  // position of the first coefficient
  int link[5];                    // link codes of log_inv_link()
  double log_scale[5];            // log link scale of the bounded links
  double fixed[5];                // log value of a fixed parameter
  const double *w;                // case weights, length n; NULL if unweighted

  int ncoef() const { return offset[5]; }
};

// Value at the coefficients b; Inf when it is not finite. With order >= 1
// also the gradient, with order 2 also the Hessian (both by column, sized by
// the function). With order >= 1, a non-null 'scores' gets the derivatives of
// the log-density of each row in the five linear predictors (n x 5, by column).
double negative_loglik(const Model &model, const double *b, int order,
                       std::vector<double> &gradient,
                       std::vector<double> &hessian,
                       std::vector<double> *scores = NULL);

}  // namespace gkwreg

#endif
