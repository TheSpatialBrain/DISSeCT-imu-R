// Kernel change point detection with PELT (penalized cost).
//
// Port of ruptures (https://github.com/deepcharles/ruptures, v1.1.10):
// src/ruptures/detection/_detection/ekcpd_pelt_computation.c and kernels.c,
// Copyright (c) 2017-2021 ENS Paris-Saclay, CNRS, BSD 2-Clause License (see
// inst/THIRD_PARTY_LICENSES.md). Same algorithm, step by step, so that the
// change points are the same as with ruptures.KernelCPD(...).fit_predict(X, pen).

#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {

// As in ruptures, the gaussian kernel clips gamma * d^2 in single precision.
inline float min_f(float a, float b) { return a > b ? b : a; }
inline float max_f(float a, float b) { return a > b ? a : b; }
inline float clip(float n, float lower, float upper) { return max_f(lower, min_f(n, upper)); }

enum Kernel { LINEAR = 0, GAUSSIAN = 1, COSINE = 2 };

inline double kernel_value(const double *x, const double *y, int n_dims, int kernel, double gamma) {
  if (kernel == LINEAR) {
    double v = 0.0;
    for (int d = 0; d < n_dims; d++) v = v + x[d] * y[d];
    return v;
  } else if (kernel == GAUSSIAN) {
    double sq = 0.0;
    for (int d = 0; d < n_dims; d++) sq = sq + (x[d] - y[d]) * (x[d] - y[d]);
    return std::exp(-clip(gamma * sq, 0.01, 100));
  } else {
    double dot = 0.0, dx = 0.0, dy = 0.0;
    for (int d = 0; d < n_dims; d++) {
      dot += x[d] * y[d];
      dx += x[d] * x[d];
      dy += y[d] * y[d];
    }
    return dot / (std::sqrt(dx) * std::sqrt(dy));
  }
}

}  // namespace

// signal: the samples one after the other (row-major: t(X) in R), length
// n_samples * n_dims. Returns the path vector M_path (length n_samples + 1).
// [[Rcpp::export(.ekcpd_pelt)]]
IntegerVector ekcpd_pelt(NumericVector signal, int n_samples, int n_dims, double beta, int min_size,
                         int kernel, double gamma) {
  const double *x = signal.begin();
  std::vector<double> D(n_samples + 1, 0.0), S(n_samples + 1, 0.0), M_V(n_samples + 1, 0.0),
      M_pruning(n_samples + 1, 0.0);
  IntegerVector M_path(n_samples + 1, 0);
  int t, s, s_min = 0;
  double c_cost, c_cost_sum, c_r, diag_element;

  // for t < 2 * min_size, there cannot be any change point
  for (t = 1; t < 2 * min_size && t < n_samples + 1; t++) {
    diag_element = kernel_value(&x[(t - 1) * n_dims], &x[(t - 1) * n_dims], n_dims, kernel, gamma);
    D[t] = D[t - 1] + diag_element;
    c_r = 0.0;
    for (s = t - 1; s >= 0; s--) {
      c_r += kernel_value(&x[s * n_dims], &x[(t - 1) * n_dims], n_dims, kernel, gamma);
      S[s] += 2 * c_r - diag_element;
    }
    c_cost = D[t] - D[0] - S[0] / t;
    M_V[t] = c_cost + beta;
  }

  for (t = 2 * min_size; t < n_samples + 1; t++) {
    if (t % 1024 == 0) Rcpp::checkUserInterrupt();
    diag_element = kernel_value(&x[(t - 1) * n_dims], &x[(t - 1) * n_dims], n_dims, kernel, gamma);
    D[t] = D[t - 1] + diag_element;
    c_r = 0.0;
    for (s = t - 1; s >= s_min; s--) {
      c_r += kernel_value(&x[s * n_dims], &x[(t - 1) * n_dims], n_dims, kernel, gamma);
      S[s] += 2 * c_r - diag_element;
    }
    // segmentation with the last change point at s
    s = s_min;
    c_cost = D[t] - D[s] - S[s] / (t - s);
    c_cost_sum = M_V[s] + c_cost;
    M_pruning[s] = c_cost_sum;
    c_cost_sum += beta;
    M_V[t] = c_cost_sum;
    M_path[t] = s;
    for (s = std::max(s_min + 1, min_size); s < t - min_size + 1; s++) {
      c_cost = D[t] - D[s] - S[s] / (t - s);
      c_cost_sum = M_V[s] + c_cost;
      M_pruning[s] = c_cost_sum;
      c_cost_sum += beta;
      if (M_V[t] > c_cost_sum) {
        M_V[t] = c_cost_sum;
        M_path[t] = s;
      }
    }
    // pruning
    while ((M_pruning[s_min] >= M_V[t]) && (s_min < t - min_size + 1)) {
      if (s_min == 0) {
        s_min += min_size;
      } else {
        s_min++;
      }
    }
  }
  return M_path;
}
