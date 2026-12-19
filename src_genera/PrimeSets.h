// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PRIMESETS_H_
#define SRC_GENERA_PRIMESETS_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "NumberTheory.h"
#include "ResidueArithmetic.h"
#include <set>
// clang-format on

// The primes of the numerator and of the denominator of the nonzero x. They
// are of type Tint, as all the primes (see CLAUDE.md): only the residue
// arithmetic converts them, with UniversalScalarConversion<T_small_prime,
// Tint>.
template <typename T, typename Tint> std::set<Tint> PrimesOfRational(T const &x) {
  std::set<Tint> primes;
  for (Tint const &y : {Tint(GetNumerator_z(x)), Tint(GetDenominator_z(x))}) {
    for (Tint const &p : PrimeDivisors(y)) {
      primes.insert(p);
    }
  }
  return primes;
}

// Whether x is a prime, by trial division in 64 bits: for the small primes
// that a search goes through, or that are given as input.
template <typename Tint> bool IsSmallPrime(Tint const &x) {
  if (x < Tint(2)) {
    return false;
  }
  T_small_prime x_u = UniversalScalarConversion<T_small_prime, Tint>(x);
  for (T_small_prime d = 2; d <= x_u / d; d++) {
    if (x_u % d == 0) {
      return false;
    }
  }
  return true;
}

// The smallest prime above x.
template <typename Tint> Tint NextPrime(Tint const &x) {
  Tint cand = (x < Tint(2)) ? Tint(2) : Tint(x + Tint(1));
  while (!IsSmallPrime(cand)) {
    cand += Tint(1);
  }
  return cand;
}

// clang-format off
#endif  // SRC_GENERA_PRIMESETS_H_
// clang-format on
