// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SCALARNUMBERFIELD_PARSING_H_
#define SRC_GENERA_SCALARNUMBERFIELD_PARSING_H_

// clang-format off
#include "ScalarNumberField.h"
#include "parsing.h"
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of a number field with an involution (ScalarNumberField.h).
 */

/*
  The field read from the strings of the coefficients of Phi (deg + 1 of
  them, by increasing degree) and of the image of theta (deg of them), as
  written in the input files. A parsing function: it checks its input
  completely and throws with a message naming the input.
 */
template <typename T>
NumberField<T> ParseNumberField(std::vector<std::string> const &l_poly,
                                std::vector<std::string> const &l_conj,
                                std::string const &input) {
  using Tint = typename NumberField<T>::Tint;
  PolyZ<Tint> Phi;
  for (auto const &s : l_poly) {
    Phi.push_back(ParseScalar<Tint>(s));
  }
  int deg = static_cast<int>(Phi.size()) - 1;
  if (deg < 1 || Phi[deg] != 1) {
    std::cerr << input << ": the polynomial of theta must be monic of "
              << "degree at least 1\n";
    throw TerminalException{1};
  }
  if (static_cast<int>(l_conj.size()) != deg) {
    std::cerr << input << ": the image of theta needs " << deg
              << " coordinates, " << l_conj.size() << " given\n";
    throw TerminalException{1};
  }
  NumberField<T> K;
  K.d = 0;
  K.Phi = Phi;
  K.deg = deg;
  K.conj = ElemE<T>(deg, T(0));
  for (int k = 0; k < deg; k++) {
    K.conj[k] = ParseScalar<T>(l_conj[k]);
  }
  // the checks of NumberFieldOfPolynomial, on the input
  ElemE<T> val(deg, T(0));
  for (int i = deg; i >= 0; i--) {
    val = EMul(val, K.conj, K);
    val[0] += UniversalScalarConversion<T, Tint>(Phi[i]);
  }
  if (!val.is_zero() || !(EConj(K.conj, K) == EZetaPower(1, K))) {
    std::cerr << input << ": the image of theta does not define an "
              << "involution of the field\n";
    throw TerminalException{1};
  }
  return K;
}

// clang-format off
#endif  // SRC_GENERA_SCALARNUMBERFIELD_PARSING_H_
// clang-format on
