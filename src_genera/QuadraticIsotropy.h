// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICISOTROPY_H_
#define SRC_GENERA_QUADRATICISOTROPY_H_

// clang-format off
#include "QuadraticGenera.h"
#include "QuadraticDyadicSymbol.h"
#include "NumberFieldSquareRoot.h"
#include "FieldGram.h"
#include "PrimeIdeal.h"
#include "PrimeIdealLarge.h"
#include "ExceptionsFunc.h"
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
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
  The odd primes above an ell beyond QuadGeneraPrimeLimit, whose residue
  fields are beyond the machine residues of PrimeIdeal.h, are those of
  PrimeIdealLarge.h, in Tint: the valuation, the square class of the unit
  part (by its norm to F_ell) and (pi, pi)_P from ell^f mod 4; an ell
  dividing disc(Phi) there is not done.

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
  return UniversalVectorConversion<Tint, T>(den2 * a);
}

/*
  The odd rational primes of the norms of the y: for those below
  QuadGeneraPrimeLimit, the indices of the primes P above them at which
  some y has an odd valuation, as the valuations dv_of of
  QuadGeneraPlacesSetup; the others, whose primes are those of
  PrimeIdealLarge.h, as a list.
 */
template <typename Tint> struct QuadIsotropyOddPrimes {
  std::map<QuadGeneraPrimeKey<Tint>, int> dv_of;
  std::set<Tint> large;
};

template <typename T, typename Tint>
QuadIsotropyOddPrimes<Tint>
QuadIsotropyOddValuationPrimes(NumberFieldOrder<T, Tint> const &ord,
                               std::vector<MyVector<Tint>> const &l_y) {
  QuadIsotropyOddPrimes<Tint> res;
  std::unordered_map<Tint, std::vector<PrimeIdeal<Tint>>> primes_above;
  Tint limit = QuadGeneraPrimeLimit<Tint>();
  for (auto const &y : l_y) {
    MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
    for (Tint const &ell : QuadGeneraNormPrimes(ord, y)) {
      if (ell == 2) {
        continue;
      }
      if (ell > limit) {
        res.large.insert(ell);
        continue;
      }
      auto iter = primes_above.find(ell);
      if (iter == primes_above.end()) {
        iter = primes_above.emplace(ell, PrimeIdealsAbove(ord, ell)).first;
      }
      std::vector<PrimeIdeal<Tint>> const &l_prime = iter->second;
      for (size_t k = 0; k < l_prime.size(); k++) {
        // y is nonzero (a prime of its norm)
        if (PrimeIdealVal(ord, l_prime[k], y_T).value() % 2 != 0) {
          res.dv_of[{ell, k}] = 1;
        }
      }
    }
  }
  return res;
}

// The square class of the nonzero y of O_K at a prime of PrimeIdealLarge.h,
// as the bits of QuadGeneraPlaceBits: the parity of v_P(y), and whether its
// unit part is a non square.
template <typename T, typename Tint>
uint64_t QuadIsotropyLargeBits(NumberFieldOrder<T, Tint> const &ord,
                               PrimeIdealLarge<Tint> const &P,
                               MyVector<Tint> const &y) {
  PrimeIdealLargeValuation<Tint> vu = PrimeIdealLargeVal(ord, P, y);
  bool square = PrimeIdealLargeIsSquare(ord, P, vu.unit);
  return ((vu.val % 2 != 0) ? uint64_t(1) : uint64_t(0)) |
         (square ? uint64_t(0) : uint64_t(2));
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
  QuadIsotropyOddPrimes<Tint> odd = QuadIsotropyOddValuationPrimes(ord, l_y);
  QuadGeneraGlobalData<T, Tint> gd = QuadGeneraPlacesSetup(ord, odd.dv_of);
  MyVector<Tint> minus_one_e = -EOne(ord);
  MyVector<T> minus_one = UniversalVectorConversion<T, Tint>(minus_one_e);
  // the local isotropy at the place pl, from the square classes of the a_i
  // and of -1
  auto local_isotropic = [&](QuadGeneraPlace<T, Tint> const &pl,
                             std::vector<uint64_t> const &bits,
                             uint64_t m1) -> bool {
    uint64_t d = 0;
    for (uint64_t b : bits) {
      d ^= b;
    }
    int c_v = 1;
    for (size_t i = 0; i < n; i++) {
      for (size_t j = i + 1; j < n; j++) {
        c_v *= QuadGeneraPlaceHilbert(pl, bits[i], bits[j]);
      }
    }
    return (n == 3) ? c_v == QuadGeneraPlaceHilbert(pl, m1, m1 ^ d)
                    : (d != 0 || c_v == QuadGeneraPlaceHilbert(pl, m1, m1));
  };
  for (auto &pl : gd.places) {
    std::vector<uint64_t> bits;
    for (auto const &y : l_y) {
      bits.push_back(
          QuadGeneraPlaceBits(gd, pl, UniversalVectorConversion<T, Tint>(y)));
    }
    if (!local_isotropic(pl, bits, QuadGeneraPlaceBits(gd, pl, minus_one))) {
      return {false, "prime:" + pl.name};
    }
  }
  for (Tint const &ell : odd.large) {
    std::optional<std::vector<PrimeIdealLarge<Tint>>> opt =
        PrimeIdealsAboveLarge(ord, ell);
    if (!opt) {
      std::cerr << "QISO: the prime " << ell << " above 2^"
                << QUAD_GENERA_MAX_PRIME_BITS
                << " divides the discriminant of the polynomial of theta:"
                   " not done\n";
      throw TerminalException{1};
    }
    for (auto const &P : *opt) {
      std::vector<uint64_t> bits;
      bool any_odd = false;
      for (auto const &y : l_y) {
        uint64_t b = QuadIsotropyLargeBits(ord, P, y);
        any_odd = any_odd || (b & 1) != 0;
        bits.push_back(b);
      }
      if (!any_odd) {
        continue;
      }
      // the offset and the index are those of a place of V, unused here
      QuadGeneraPlace<T, Tint> pl =
          QuadGeneraOddPlace<T, Tint>(ell, 0, P.name, 1, 0, P.f);
      if (!local_isotropic(pl, bits,
                           QuadIsotropyLargeBits(ord, P, minus_one_e))) {
        return {false, "prime:" + P.name};
      }
    }
  }
  return {true, "local"};
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICISOTROPY_H_
// clang-format on
