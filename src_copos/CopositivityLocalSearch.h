// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_COPOS_COPOSITIVITYLOCALSEARCH_H_
#define SRC_COPOS_COPOSITIVITYLOCALSEARCH_H_

// clang-format off
#include "MAT_Matrix.h"
#include <cmath>
#include <cstdint>
#include <optional>
#include <random>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_COPOSITIVITY_LOCAL_SEARCH
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_COPOSITIVITY_LOCAL_SEARCH
#endif

/*
  A continuous search for a violation of the copositivity, run before the
  tree on the matrices that the reductions leave.

  The minimum of x^T G x on the simplex {x >= 0, sum x_i = 1} is negative if
  and only if G is not copositive (zero with x a zero of G for the strict
  copositivity). Its local minima are searched in double precision by the
  replicator dynamics
      x_i <- x_i (c - (G x)_i) / (c - x^T G x),
  with c larger than every entry of G. It is the growth transformation of
  Baum and Eagon for the maximisation of x^T (c J - G) x, a matrix of
  positive entries, so the value x^T G x decreases at every step (Bomze,
  "Evolution towards the maximum clique", J. Global Optim. 10 (1997)). The
  starting points are the barycenter and random points of the interior.

  A point found is only a candidate, and the answer is decided in exact
  arithmetic, in two ways:
  - The support S of the point: at a local minimum, G_SS x_S is a multiple
    of the all-ones vector. So y = G_SS^{-1} 1 is computed exactly. If y < 0
    then x = -y is a violation, with x^T G x = 1^T y < 0. If G_SS is
    singular, a positive vector of its kernel is a zero of G, a violation of
    the strict copositivity.
  - The point rounded to integers at several scales, evaluated exactly.
  Nothing is concluded when no violation is found: the search is only a
  way to answer quickly on the matrices that are not copositive, and the
  tree is run after it.
 */

// The bounds of the search. The cost is
// O(n_start * n_iter * n^2) operations in double precision, with
// n_start = kLocalSearchStartsPerDimension * n + 1. The values make it
// negligible compared to the tree when that one is needed (about 0.1 s for
// n = 30), and on the instances of the hard tests (clique matrices, perturbed
// SPN matrices), a violation, when there is one, is found from the first
// starting points.
constexpr size_t kLocalSearchStartsPerDimension = 2;
constexpr size_t kLocalSearchIterations = 1000;

template <typename T>
bool IsCopositivityViolation(MyMatrix<T> const &G, MyVector<T> const &x,
                             bool const &strict) {
  int n = G.rows();
  bool is_zero = true;
  for (int i = 0; i < n; i++) {
    if (x(i) < 0)
      return false;
    if (x(i) != 0)
      is_zero = false;
  }
  if (is_zero)
    return false;
  T val = x.dot(G * x);
  if (strict)
    return val <= 0;
  return val < 0;
}

// The exact certification of a local minimum with support S.
template <typename T>
std::optional<MyVector<T>>
LocalMinimumSupportViolation(MyMatrix<T> const &G, std::vector<int> const &S,
                             bool const &strict) {
  int n = G.rows();
  int m = S.size();
  MyMatrix<T> Gs(m, m);
  for (int a = 0; a < m; a++)
    for (int b = 0; b < m; b++)
      Gs(a, b) = G(S[a], S[b]);
  auto lift = [&](MyVector<T> const &y) -> MyVector<T> {
    MyVector<T> x = ZeroVector<T>(n);
    for (int a = 0; a < m; a++)
      x(S[a]) = y(a);
    return x;
  };
  MyVector<T> ones(m);
  for (int a = 0; a < m; a++)
    ones(a) = 1;
  std::optional<MyVector<T>> opt = SolutionMat(Gs, ones);
  if (opt) {
    MyVector<T> x = lift(-(*opt));
    if (IsCopositivityViolation(G, x, strict))
      return x;
  }
  if (strict) {
    MyMatrix<T> K = NullspaceMat(Gs);
    if (K.rows() == 1) {
      MyVector<T> y = GetMatrixRow(K, 0);
      for (int sign : {1, -1}) {
        MyVector<T> x = lift(T(sign) * y);
        if (IsCopositivityViolation(G, x, strict))
          return x;
      }
    }
  }
  return {};
}

template <typename T>
std::optional<MyVector<T>>
ContinuousViolationSearch(MyMatrix<T> const &G, bool const &strict,
                          [[maybe_unused]] std::ostream &os) {
  int n = G.rows();
  if (n == 0)
    return {};
  std::vector<double> Gd(n * n);
  double max_entry = 0;
  double max_abs = 0;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      double v = UniversalScalarConversion<double, T>(G(i, j));
      Gd[i * n + j] = v;
      max_entry = std::max(max_entry, v);
      max_abs = std::max(max_abs, std::abs(v));
    }
  }
  if (max_abs == 0)
    return {};
  // c - (G x)_i >= c - max_entry > 0 on the simplex.
  double c = max_entry + max_abs;
  // A value below tol_value may be a zero or a violation.
  double tol_value = 1.0e-9 * max_abs;
  std::vector<double> x(n), y(n), Gx(n);
  auto eval = [&](std::vector<double> const &v) -> double {
    double val = 0;
    for (int i = 0; i < n; i++) {
      double s = 0;
      for (int j = 0; j < n; j++)
        s += Gd[i * n + j] * v[j];
      Gx[i] = s;
      val += s * v[i];
    }
    return val;
  };
  auto certify = [&]() -> std::optional<MyVector<T>> {
    double x_max = 0;
    for (int i = 0; i < n; i++)
      x_max = std::max(x_max, x[i]);
    std::vector<int> S;
    for (int i = 0; i < n; i++)
      if (x[i] > 1.0e-7 * x_max)
        S.push_back(i);
    std::optional<MyVector<T>> opt = LocalMinimumSupportViolation(G, S, strict);
    if (opt)
      return opt;
    for (double scale = 1.0e3; scale <= 1.0e9; scale *= 100) {
      MyVector<T> xr(n);
      for (int i = 0; i < n; i++) {
        int64_t v = std::llround(scale * x[i] / x_max);
        xr(i) = UniversalScalarConversion<T, int64_t>(v);
      }
      if (IsCopositivityViolation(G, xr, strict))
        return xr;
    }
    return {};
  };
  // A fixed seed, so that the runs are reproducible.
  std::mt19937 gen(1);
  std::exponential_distribution<double> dist(1.0);
  size_t n_start = kLocalSearchStartsPerDimension * n + 1;
  for (size_t i_start = 0; i_start < n_start; i_start++) {
    double sum = 0;
    for (int i = 0; i < n; i++) {
      x[i] = (i_start == 0) ? 1.0 : dist(gen);
      sum += x[i];
    }
    for (int i = 0; i < n; i++)
      x[i] /= sum;
    double val = eval(x);
    // The value below which the next exact certification is attempted. It
    // is halved after each failure, the point being then closer to the
    // local minimum.
    double val_try = -tol_value;
    std::optional<MyVector<T>> opt;
    for (size_t iter = 0; iter < kLocalSearchIterations; iter++) {
      double den = c - val;
      for (int i = 0; i < n; i++)
        y[i] = x[i] * (c - Gx[i]) / den;
      double new_val = eval(y);
      std::swap(x, y);
      bool stalled = val - new_val <= 1.0e-15 * max_abs;
      val = new_val;
      if (val < val_try || (stalled && val < tol_value)) {
        opt = certify();
        if (opt)
          break;
        val_try = 2 * std::min(val, val_try);
      }
      if (stalled)
        break;
    }
    if (opt) {
#ifdef DEBUG_COPOSITIVITY_LOCAL_SEARCH
      os << "COP_LS: violation found at start " << i_start << " / "
         << n_start << " val=" << val << "\n";
#endif
#ifdef SANITY_CHECK_COPOSITIVITY_LOCAL_SEARCH
      if (!IsCopositivityViolation(G, *opt, strict)) {
        std::cerr << "COP_LS: the returned vector is not a violation\n";
        throw TerminalException{1};
      }
#endif
      return opt;
    }
  }
#ifdef DEBUG_COPOSITIVITY_LOCAL_SEARCH
  os << "COP_LS: no violation found with " << n_start << " starts, n=" << n
     << "\n";
#endif
  return {};
}

// clang-format off
#endif  // SRC_COPOS_COPOSITIVITYLOCALSEARCH_H_
// clang-format on
