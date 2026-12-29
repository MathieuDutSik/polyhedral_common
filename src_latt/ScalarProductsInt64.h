// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_LATT_SCALARPRODUCTSINT64_H_
#define SRC_LATT_SCALARPRODUCTSINT64_H_

// clang-format off
#include "MAT_Matrix.h"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <type_traits>
#include <vector>
// clang-format on

/*
  The entries read by ScalarProductsFitInt64 are converted to int64_t below
  this bound, where the 1-norm of a row of n of them stays below 2^62 for
  n < 2^31. Above it the test fails, which only means that the caller keeps
  its own integer type.
 */
inline constexpr int64_t SCALAR_PRODUCT_ENTRY_MAX = int64_t(1) << 31;

/*
  Whether the scalar products v A w of the rows of X for the integral
  matrices A of ListMat, and the partial sums that form them, fit in int64_t:
  with a = max |A_ij| and s = max_v |v|_1 they are bounded by a s^2, the
  entries of X A by a s. The entries are only compared with
  SCALAR_PRODUCT_ENTRY_MAX in their own type, so that the test itself cannot
  overflow whatever the type (an unbounded integer, or the int64_t with
  deferred overflow of NumberTheoryTryInt.h), and a s^2 is formed in 128
  bits.
 */
template <typename T1, typename T2>
bool ScalarProductsFitInt64(std::vector<MyMatrix<T1>> const &ListMat,
                            MyMatrix<T2> const &X) {
  auto bounded_abs = [](auto const &x, int64_t &out) -> bool {
    using Tx = std::decay_t<decltype(x)>;
    Tx const bound = UniversalScalarConversion<Tx, int64_t>(SCALAR_PRODUCT_ENTRY_MAX);
    if (x > bound || x < -bound) {
      return false;
    }
    out = std::abs(UniversalScalarConversion<int64_t, Tx>(x));
    return true;
  };
  int64_t s = 0;
  for (int i = 0; i < X.rows(); i++) {
    int64_t norm1 = 0;
    for (int j = 0; j < X.cols(); j++) {
      int64_t v;
      if (!bounded_abs(X(i, j), v)) {
        return false;
      }
      norm1 += v;
    }
    s = std::max(s, norm1);
  }
  int64_t a = 0;
  for (auto const &A : ListMat) {
    for (int i = 0; i < A.rows(); i++) {
      for (int j = 0; j < A.cols(); j++) {
        int64_t v;
        if (!bounded_abs(A(i, j), v)) {
          return false;
        }
        a = std::max(a, v);
      }
    }
  }
  __int128 bound = static_cast<__int128>(a) * s * s;
  return bound <= static_cast<__int128>(std::numeric_limits<int64_t>::max());
}

// clang-format off
#endif  // SRC_LATT_SCALARPRODUCTSINT64_H_
// clang-format on
