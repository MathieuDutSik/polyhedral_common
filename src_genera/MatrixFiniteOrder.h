// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MATRIXFINITEORDER_H_
#define SRC_GENERA_MATRIXFINITEORDER_H_

// clang-format off
#include "FiniteMatrixGroupFund.h"
#include "factorizations.h"
#include <optional>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_MATRIX_FINITE_ORDER
#endif

// The divisors of the order m of a matrix of finite order of GL_n(Z) are
// listed by DivisorsOf (factorizations.h, which takes a size_t). m, the lcm
// of the d with Phi_d dividing the minimal polynomial (phi(d) <= n), can be
// far beyond int for large n; the d, for which phi(d) >= sqrt(d / 2),
// cannot.

// The order of the integral matrix P, finite (IntegralMatrixFiniteOrder:
// the crystallographic bound of GL_n(Z)).
template <typename T> size_t FiniteMatrixOrder(MyMatrix<T> const &P) {
  std::optional<size_t> order = IntegralMatrixFiniteOrder(P);
#ifdef SANITY_CHECK_MATRIX_FINITE_ORDER
  if (!order) {
    std::cerr << "MATRIX_FINITE_ORDER: the matrix is not of finite order\n";
    throw TerminalException{1};
  }
#endif
  return *order;
}

// clang-format off
#endif  // SRC_GENERA_MATRIXFINITEORDER_H_
// clang-format on
