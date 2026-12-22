// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_CHECKEDARITHMETIC_H_
#define SRC_GENERA_CHECKEDARITHMETIC_H_

// clang-format off
#include "ExceptionsFunc.h"
#include <iostream>
#include <type_traits>
// clang-format on

/*
  Powers in a machine integer type: the size of a list of p^k objects, a
  modulus p^k. MyPow wraps around silently when the result does not fit;
  CheckedPow ends with an error (a case not done, see CLAUDE.md), so no
  guard. The numbers that have no reason to be small (determinants, orders of
  groups, masses) are not for this function but for T or Tint.
 */
template <typename Tmach> Tmach CheckedPow(Tmach base, int expo) {
  static_assert(std::is_integral_v<Tmach>,
                "CheckedPow is for the machine integers, MyPow for the others");
  Tmach res = 1;
  for (int i = 0; i < expo; i++) {
    if (__builtin_mul_overflow(res, base, &res)) {
      std::cerr << "CHECKED: " << base << "^" << expo
                << " does not fit in a machine integer\n";
      throw TerminalException{1};
    }
  }
  return res;
}

// The product a b in a machine integer type, ending with an error when it
// does not fit (as CheckedPow).
template <typename Tmach> Tmach CheckedMul(Tmach a, Tmach b) {
  static_assert(std::is_integral_v<Tmach>,
                "CheckedMul is for the machine integers");
  Tmach res;
  if (__builtin_mul_overflow(a, b, &res)) {
    std::cerr << "CHECKED: " << a << " * " << b
              << " does not fit in a machine integer\n";
    throw TerminalException{1};
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_CHECKEDARITHMETIC_H_
// clang-format on
