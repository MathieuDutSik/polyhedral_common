// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICISOTROPY_H_
#define SRC_GENERA_QUADRATICISOTROPY_H_

// clang-format off
#include "QuadraticGenera.h"
#include "QuadraticDyadicSymbol.h"
#include "NumberFieldSquareRoot.h"
#include "FieldGram.h"
#include "PrimeIdeal.h"
#include "ExceptionsFunc.h"
#include <cstddef>
#include <iostream>
#include <map>
#include <optional>
#include <string>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_ISOTROPY
#endif

/*
  Whether a quadratic space over a number field K has an isotropic vector,
  by the theorem of Hasse-Minkowski: it has one iff it has one over every
  completion K_v. The form, of dimension n, is diagonalized as
  <a_1, ..., a_n> (DiagonalizeKInfo), with d = a_1 ... a_n and the Hasse
  invariant c_v = prod_{i < j} (a_i, a_j)_v. It is isotropic over K_v iff
  (J.-P. Serre, A Course in Arithmetic, Chapter IV, Theorem 6, whose proof
  holds over every local field; O'Meara 63:11):
    n = 2: -d is a square of K_v,
    n = 3: c_v = (-1, -d)_v,
    n = 4: d is not a square of K_v, or c_v = (-1, -1)_v,
    n >= 5: always at a finite place.
  At a real place the form is isotropic iff it is indefinite, at a complex
  place always (n >= 2). A zero diagonal entry met during the
  diagonalization is an isotropic vector, and a degenerate form has one in
  its radical.

  For n = 3, 4 only finitely many places are checked: the real ones, the
  primes over 2 and those at which some a_i has an odd valuation. At any
  other prime P the a_i are units up to squares, their Hilbert symbols and
  (-1, a_i)_P are 1 (P odd), so the conditions hold. The a_i are made
  integral by squares, the square classes at P are those of
  QuadGeneraPlaceBits and the Hilbert symbols those of
  QuadGeneraPlaceHilbert (QuadraticGenera.h, odd and dyadic primes).

  For n = 2 the local condition is not automatic at the other primes (-d
  may be a unit non square there): the form is isotropic iff -d is a
  square of K, decided globally by NumberFieldSquareRoot. For n >= 5 only
  the real places matter (Meyer's theorem over K).

  References:
  - J.-P. Serre, A Course in Arithmetic, GTM 7, Springer, 1973. (Chapter
    IV, Theorems 6 and 8)
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (63:11 and 63:19, the local isotropy; 66:1, the
    theorem of Hasse-Minkowski)
 */

// The answer and its reason: the place at which the form is anisotropic,
// or how the isotropy was found.
struct QuadIsotropyResult {
  bool isotropic;
  std::string reason;
};

// The element x of K times a square of an integer, in O_K (coordinates on
// e): the square class of x in O_K.
template <typename T, typename Tint>
MyVector<Tint> QuadIsotropyIntegralRepresentative(
    NumberFieldOrder<T, Tint> const &ord, ElemE<T> const &x) {
  MyVector<T> a = ord.to_e(x);
  Tint den(1);
  for (int k = 0; k < ord.deg; k++) {
    den = LCMpair(den, UniversalScalarConversion<Tint, T>(GetDenominator(a(k))));
  }
  T den2 = UniversalScalarConversion<T, Tint>(den * den);
  return UniversalVectorConversion<Tint, T>(MyVector<T>(den2 * a));
}

/*
  The rational primes of the norms of the y and, for each, the indices of
  the primes P above it at which some y has an odd valuation, as the
  valuations dv_of of QuadGeneraPlacesSetup.
 */
template <typename T, typename Tint>
std::map<QuadGeneraPrimeKey<Tint>, int>
QuadIsotropyOddValuationPrimes(NumberFieldOrder<T, Tint> const &ord,
                               std::vector<MyVector<Tint>> const &l_y) {
  std::map<QuadGeneraPrimeKey<Tint>, int> dv_of;
  std::map<Tint, std::vector<PrimeIdeal<Tint>>> primes_above;
  Tint limit = QuadGeneraPrimeLimit<Tint>();
  for (auto const &y : l_y) {
    MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
    for (Tint const &ell : QuadGeneraNormPrimes(ord, y)) {
      if (ell == 2) {
        continue;
      }
      if (ell > limit) {
        std::cerr << "QISO: a prime " << ell << " above 2^"
                  << QUAD_GENERA_MAX_PRIME_BITS
                  << " in the diagonal is not done\n";
        throw TerminalException{1};
      }
      auto iter = primes_above.find(ell);
      if (iter == primes_above.end()) {
        iter = primes_above.emplace(ell, PrimeIdealsAbove(ord, ell)).first;
      }
      std::vector<PrimeIdeal<Tint>> const &l_prime = iter->second;
      for (size_t k = 0; k < l_prime.size(); k++) {
        if (PrimeIdealVal(ord, l_prime[k], y_T) % 2 != 0) {
          dv_of[{ell, k}] = 1;
        }
      }
    }
  }
  return dv_of;
}

template <typename T, typename Tint>
QuadIsotropyResult QuadIsotropyOverK(NumberFieldOrder<T, Tint> const &ord,
                                     FieldGram<T> const &G) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  if (n == 0) {
    return {false, "dimension_zero"};
  }
  KDiagonalization<T> kd = DiagonalizeKInfo(G, K, false);
  if (kd.degenerate) {
    return {true, "degenerate"};
  }
  if (kd.isotropic_vector) {
    return {true, "zero_vector"};
  }
  if (n == 1) {
    return {false, "rank_one"};
  }
  // the real places, by increasing real root of the polynomial of theta
  RealPlaceSigns<T> signs(K);
  std::vector<size_t> n_neg(signs.n_real(), 0);
  for (auto const &x : kd.diag) {
    std::vector<bool> neg = signs.negative(x);
    for (size_t v = 0; v < neg.size(); v++) {
      if (neg[v]) {
        n_neg[v]++;
      }
    }
  }
  for (size_t v = 0; v < n_neg.size(); v++) {
    if (n_neg[v] == 0 || n_neg[v] == n) {
      return {false, "real_place:" + std::to_string(v + 1)};
    }
  }
  if (n >= 5) {
    return {true, "indefinite"};
  }
  std::vector<MyVector<Tint>> l_y;
  for (auto const &x : kd.diag) {
    l_y.push_back(QuadIsotropyIntegralRepresentative(ord, x));
  }
  if (n == 2) {
    MyVector<Tint> c = ENeg(EMul(l_y[0], l_y[1], ord), ord);
    if (NumberFieldSquareRoot(ord, c)) {
      return {true, "square"};
    }
    return {false, "not_a_square"};
  }
  QuadGeneraGlobalData<T, Tint> gd =
      QuadGeneraPlacesSetup(ord, QuadIsotropyOddValuationPrimes(ord, l_y));
  MyVector<T> minus_one = UniversalVectorConversion<T, Tint>(
      MyVector<Tint>(-EOne(ord)));
  for (auto &pl : gd.places) {
    std::vector<uint64_t> bits;
    uint64_t d = 0;
    for (auto const &y : l_y) {
      uint64_t b =
          QuadGeneraPlaceBits(gd, pl, UniversalVectorConversion<T, Tint>(y));
      bits.push_back(b);
      d ^= b;
    }
    int c_v = 1;
    for (size_t i = 0; i < n; i++) {
      for (size_t j = i + 1; j < n; j++) {
        c_v *= QuadGeneraPlaceHilbert(pl, bits[i], bits[j]);
      }
    }
    uint64_t m1 = QuadGeneraPlaceBits(gd, pl, minus_one);
    bool local_iso = (n == 3)
                         ? c_v == QuadGeneraPlaceHilbert(pl, m1, m1 ^ d)
                         : (d != 0 || c_v == QuadGeneraPlaceHilbert(pl, m1, m1));
    if (!local_iso) {
      return {false, "prime:" + pl.name};
    }
  }
  return {true, "local"};
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICISOTROPY_H_
// clang-format on
