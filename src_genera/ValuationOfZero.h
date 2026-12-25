// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_VALUATIONOFZERO_H_
#define SRC_GENERA_VALUATIONOFZERO_H_

// The valuation given to 0, above that of any nonzero element met (the
// valuations at the primes of E, of the norms, of the norm ideals, and the
// order of the quadratic defect of a square). 2^28, so that sums of a few
// of them stay in int.
inline constexpr int VALUATION_OF_ZERO = 1 << 28;

// clang-format off
#endif  // SRC_GENERA_VALUATIONOFZERO_H_
// clang-format on
