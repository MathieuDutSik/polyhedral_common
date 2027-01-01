// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MATRIXFINITEORDER_H_
#define SRC_GENERA_MATRIXFINITEORDER_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "CyclotomicArithmetic.h"
#include "MAT_MatrixPolynomial.h"
#include "factorizations.h"
#include <cstdint>
#include <limits>
#include <numeric>
#include <set>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_MATRIX_FINITE_ORDER
#endif

// Phi_d with coefficients in T (CyclotomicPolynomial of
// CyclotomicArithmetic.h).
template <typename T> std::vector<T> CyclotomicPolynomialCoeffs(int d) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  std::vector<T> res =
      UniversalStdVectorScalarConversion<T, Tint>(CyclotomicPolynomial<Tint>(d));
#ifdef SANITY_CHECK_MATRIX_FINITE_ORDER
  // of degree phi(d), and prod_{e | d} Phi_e = x^d - 1
  if (UniversalScalarConversion<int, size_t>(res.size()) - 1 != EulerPhi(d)) {
    std::cerr << "MATRIX_FINITE_ORDER: Phi_" << d << " is not of degree phi(d)\n";
    throw TerminalException{1};
  }
  std::vector<T> prod{T(1)};
  for (int e : DivisorsOf(d)) {
    std::vector<T> phi_e = UniversalStdVectorScalarConversion<T, Tint>(
        CyclotomicPolynomial<Tint>(e));
    prod = PolyProductCoeffs(prod, phi_e);
  }
  std::vector<T> target(d + 1, T(0));
  target[0] = -1;
  target[d] = 1;
  if (prod != target) {
    std::cerr << "MATRIX_FINITE_ORDER: the Phi_e, e | " << d
              << ", do not multiply to x^d - 1\n";
    throw TerminalException{1};
  }
#endif
  return res;
}

/*
  A bound on the n with phi(n) <= deg: phi(n) >= sqrt(n / 2), so n <= 2
  deg^2; the bound is taken with a margin.
 */
inline int CyclotomicIndexBound(int deg) { return 4 * deg * deg + 6; }

/*
  The cyclotomic factors of the minimal polynomial mu of an element of
  finite order (a product of distinct cyclotomic polynomials): the n with
  Phi_n | mu, by trial division.
 */
template <typename T> std::set<int> CyclotomicFactorsOf(std::vector<T> mu) {
  std::set<int> res;
  int deg = UniversalScalarConversion<int, size_t>(mu.size()) - 1;
  int n_max = CyclotomicIndexBound(deg);
  for (int n = 1; deg > 0 && n <= n_max; n++) {
    std::vector<T> phi = CyclotomicPolynomialCoeffs<T>(n);
    int dphi = UniversalScalarConversion<int, size_t>(phi.size()) - 1;
    if (dphi > deg) {
      continue;
    }
    // the division of mu by the monic phi
    std::vector<T> rem = mu;
    std::vector<T> quo(deg - dphi + 1, T(0));
    for (int k = deg - dphi; k >= 0; k--) {
      T q = rem[k + dphi];
      quo[k] = q;
      for (int i = 0; i <= dphi; i++) {
        rem[k + i] -= q * phi[i];
      }
    }
    bool zero = true;
    for (int i = 0; i < dphi; i++) {
      zero = zero && rem[i] == 0;
    }
    if (zero) {
      res.insert(n);
      mu = quo;
      deg -= dphi;
    }
  }
#ifdef SANITY_CHECK_MATRIX_FINITE_ORDER
  if (deg != 0) {
    std::cerr << "MATRIX_FINITE_ORDER: a minimal polynomial is not a product of "
                 "cyclotomic polynomials\n";
    throw TerminalException{1};
  }
#endif
  return res;
}

// n with Phi_n = mu (mu cyclotomic), by trying the n up to a bound.
template <typename T> int CyclotomicIndexOf(std::vector<T> const &mu) {
  int deg = UniversalScalarConversion<int, size_t>(mu.size()) - 1;
  int n_max = CyclotomicIndexBound(deg);
  for (int n = 1; n <= n_max; n++) {
    if (EulerPhi(n) == deg && CyclotomicPolynomialCoeffs<T>(n) == mu) {
      return n;
    }
  }
#ifdef SANITY_CHECK_MATRIX_FINITE_ORDER
  std::cerr << "MATRIX_FINITE_ORDER: a minimal polynomial is not cyclotomic\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

/*
  The cyclotomic polynomials of a matrix P of finite order: the n with Phi_n
  dividing its minimal polynomial, all at most CyclotomicIndexBound(n_rows),
  so that they are int whatever the order of P (their lcm).
 */
template <typename T>
std::set<int> CyclotomicFactorsOfMatrix(MyMatrix<T> const &P) {
  return CyclotomicFactorsOf(MinimalPolynomialCoeffs(P));
}

/*
  The order of the matrix P of finite order of GL_n(Z): the lcm of the d
  with Phi_d dividing its minimal polynomial. It is an int for the ranks
  met: the largest order of an element of GL_n(Z) is 60 for n = 8, 32760
  for n = 32, and reaches 2^31 only around n = 100 (2677114440 there, the
  lcm of prime powers q with sum phi(q) <= 100). Beyond, a case not done.
 */
template <typename T> int FiniteMatrixOrder(MyMatrix<T> const &P) {
  int64_t order = 1;
  for (int d : CyclotomicFactorsOfMatrix(P)) {
    // order <= 2^31 and d <= CyclotomicIndexBound(n): the product fits
    order = order / std::gcd(order, static_cast<int64_t>(d)) * d;
    if (order > std::numeric_limits<int>::max()) {
      std::cerr << "MATRIX_FINITE_ORDER: a matrix of order beyond 2^31, a "
                   "case not done\n";
      throw TerminalException{1};
    }
  }
  return static_cast<int>(order);
}

// clang-format off
#endif  // SRC_GENERA_MATRIXFINITEORDER_H_
// clang-format on
