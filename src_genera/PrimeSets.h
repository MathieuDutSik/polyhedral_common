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

// The smallest prime above x (IsPrime of factorizations.h).
template <typename Tint> Tint NextPrime(Tint const &x) {
  Tint cand = (x < Tint(2)) ? Tint(2) : Tint(x + Tint(1));
  while (!IsPrime(cand)) {
    cand += Tint(1);
  }
  return cand;
}

// clang-format off
#endif  // SRC_GENERA_PRIMESETS_H_
// clang-format on
