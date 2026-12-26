// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PRIMESETS_H_
#define SRC_GENERA_PRIMESETS_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "NumberTheory.h"
#include <set>
// clang-format on

// The primes of the numerator and of the denominator of the nonzero x. They
// are of type Tint, as all the primes (see CLAUDE.md): only the residue
// arithmetic converts them, with UniversalScalarConversion<T_small_prime,
// Tint>.
template <typename T, typename Tint> std::set<Tint> PrimesOfRational(T const &x) {
  using Tz = typename underlying_z_ring<T>::ring_type;
  std::set<Tint> primes;
  for (Tint const &y : {UniversalScalarConversion<Tint, Tz>(GetNumerator_z(x)),
                        UniversalScalarConversion<Tint, Tz>(GetDenominator_z(x))}) {
    for (Tint const &p : PrimeDivisors(y)) {
      primes.insert(p);
    }
  }
  return primes;
}

// clang-format off
#endif  // SRC_GENERA_PRIMESETS_H_
// clang-format on
