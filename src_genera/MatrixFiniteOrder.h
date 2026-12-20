// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MATRIXFINITEORDER_H_
#define SRC_GENERA_MATRIXFINITEORDER_H_

// clang-format off
#include "FiniteMatrixGroupFund.h"
#include <optional>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_MATRIX_FINITE_ORDER
#endif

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
