// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SCALARNUMBERFIELD_PARSING_H_
#define SRC_GENERA_SCALARNUMBERFIELD_PARSING_H_

// clang-format off
#include "ScalarNumberField.h"
#include "parsing.h"
#include <optional>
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
    Phi.push_back(ParseCheckedScalar<Tint>(s, input + ": a coefficient of the polynomial of theta"));
  }
  int deg = UniversalScalarConversion<int, size_t>(Phi.size()) - 1;
  if (deg < 1 || Phi[deg] != 1) {
    std::cerr << input << ": the polynomial of theta must be monic of "
              << "degree at least 1\n";
    throw TerminalException{1};
  }
  if (UniversalScalarConversion<int, size_t>(l_conj.size()) != deg) {
    std::cerr << input << ": the image of theta needs " << deg
              << " coordinates, " << l_conj.size() << " given\n";
    throw TerminalException{1};
  }
  NumberField<T> K;
  K.d = 0;
  K.Phi = Phi;
  K.deg = deg;
  ElemE<T> conj(deg, T(0));
  for (int k = 0; k < deg; k++) {
    conj[k] = ParseCheckedScalar<T>(l_conj[k], input + ": a coordinate of the image of theta");
  }
  // the checks of NumberFieldOfPolynomial, on the input
  std::optional<FieldAutomorphism<T>> opt = FieldAutomorphismOfThetaImage(conj, K);
  if (!opt) {
    std::cerr << input << ": the image of theta is not a root of the "
              << "polynomial of theta\n";
    throw TerminalException{1};
  }
  K.conj = *opt;
  if (!EAutIsInvolution(K.conj, K)) {
    std::cerr << input << ": the image of theta does not define an "
              << "involution of the field\n";
    throw TerminalException{1};
  }
  return K;
}

// clang-format off
#endif  // SRC_GENERA_SCALARNUMBERFIELD_PARSING_H_
// clang-format on
