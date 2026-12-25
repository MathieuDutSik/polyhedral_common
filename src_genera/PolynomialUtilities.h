// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_POLYNOMIALUTILITIES_H_
#define SRC_GENERA_POLYNOMIALUTILITIES_H_

// clang-format off
#include "ScalarPolynomialModQ.h"
#include "MAT_Matrix.h"
#include <algorithm>
#include <vector>
// clang-format on

/*
  Utilities on the integral polynomials PolyZ (coefficients by increasing
  degree).

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Section 4.3, Proposition 4.3.3: Newton's formulas for
    the power sums of the roots; Section 4.4, Propositions 4.4.1 and 4.4.4:
    the discriminant as the determinant of the trace form)
 */

// Tr(theta^k), k = 0, ..., kmax, theta a root of the monic f, from the
// coefficients of f by Newton's identities. The power sums of the roots of
// a monic integral polynomial are integers.
template <typename Tint>
inline std::vector<Tint> PowerTraces(PolyZ<Tint> const &f, int kmax) {
  int deg = UniversalScalarConversion<int, size_t>(f.size()) - 1;
  // f = x^deg + c_{deg-1} x^{deg-1} + ... + c_0
  std::vector<Tint> p(kmax + 1, Tint(0));
  p[0] = UniversalScalarConversion<Tint, int>(deg);
  for (int k = 1; k <= kmax; k++) {
    Tint s(0);
    // Newton: p_k + c_{deg-1} p_{k-1} + ... = -k c_{deg-k} for k <= deg
    for (int i = 1; i <= std::min(k - 1, deg); i++) {
      s += f[deg - i] * p[k - i];
    }
    if (k <= deg) {
      s += UniversalScalarConversion<Tint, int>(k) * f[deg - k];
    }
    p[k] = -s;
  }
  return p;
}

// The trace form on the powers of theta: the matrix (Tr(theta^{a + b}))
// for 0 <= a, b < deg f, of determinant disc(f).
template <typename Tint>
inline MyMatrix<Tint> PowerTraceMatrix(PolyZ<Tint> const &f) {
  int deg = UniversalScalarConversion<int, size_t>(f.size()) - 1;
  std::vector<Tint> pt = PowerTraces(f, 2 * deg);
  MyMatrix<Tint> M(deg, deg);
  for (int a = 0; a < deg; a++) {
    for (int b = 0; b < deg; b++) {
      M(a, b) = pt[a + b];
    }
  }
  return M;
}

// clang-format off
#endif  // SRC_GENERA_POLYNOMIALUTILITIES_H_
// clang-format on
