// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_NUMBERFIELDORDER_PARSING_H_
#define SRC_GENERA_NUMBERFIELDORDER_PARSING_H_

// clang-format off
#include "NumberFieldOrder.h"
#include "RealifiedRing_parsing.h"
#include "ScalarNumberField_parsing.h"
#include <optional>
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of the ring of a description file over a number field
  (NumberFieldOrder.h).
 */

/*
  The description of a lattice over a CM field, as read_realified_ring
  for Z and the quadratic rings:

    ring NumberField deg c_0 ... c_deg conj t_0 ... t_{deg-1}
    dimension m
    form [h_0] ... [h_{deg-1}]

  with theta a root of c_0 + c_1 x + ... + c_deg x^deg (c_deg = 1), conj(theta)
  = t_0 + t_1 theta + ..., and h = sum_k theta^k h_k (m x m matrices).
  O_E is the maximal order. The other rings are passed to
  read_realified_ring.
 */
template <typename T, typename Tint> struct RealifiedRingAndOrder {
  RealifiedRing<T, Tint> ring;
  // the order O_E, for a ring given as a NumberField
  std::optional<NumberFieldOrder<T, Tint>> ord;
};

template <typename T, typename Tint>
RealifiedRingAndOrder<T, Tint>
read_number_field_realified_ring(DescriptionTokenReader<Tint> &tr, std::ostream &os,
                                 bool allow_complex_places = false) {
  size_t pos0 = tr.pos;
  tr.expect("ring");
  std::string ring_name = tr.next();
  if (ring_name != "NumberField") {
    tr.pos = pos0;
    return {read_realified_ring<T, Tint>(tr), {}};
  }
  int deg = tr.next_int();
  std::vector<std::string> l_poly, l_conj;
  for (int k = 0; k <= deg; k++) {
    l_poly.push_back(tr.next());
  }
  tr.expect("conj");
  for (int k = 0; k < deg; k++) {
    l_conj.push_back(tr.next());
  }
  NumberField<T> K = ParseNumberField<T>(l_poly, l_conj, "the ring NumberField");
  tr.expect("dimension");
  int m = tr.next_int();
  tr.expect("form");
  std::vector<MyMatrix<T>> h;
  for (int k = 0; k < K.deg; k++) {
    h.push_back(UniversalMatrixConversion<T, Tint>(tr.next_matrix()));
  }
  std::string error;
  std::optional<NumberFieldOrder<T, Tint>> opt_ord =
      NumberFieldOrderOfInput<T, Tint>(K, os, error, allow_complex_places);
  if (!opt_ord) {
    std::cerr << "the ring NumberField: " << error << "\n";
    throw TerminalException{1};
  }
  NumberFieldOrder<T, Tint> ord = *opt_ord;
  std::optional<std::string> form_error =
      NumberFieldOrderRealifiedRingError(ord, m, h);
  if (form_error) {
    std::cerr << "the ring NumberField: " << *form_error << "\n";
    throw TerminalException{1};
  }
  return {NumberFieldOrderRealifiedRing<T, Tint>(ord, m, h), ord};
}

/*
  The maximal order of the field K = Q(theta), theta a root of the monic
  integral c_0 + c_1 x + ... + c_d x^d given by its coefficients, with the
  identity involution (the quadratic lattices over K): K totally real, or
  any number field with allow_complex_places; name names the input in the
  messages. An input that is not such a field is an error
  (NumberFieldOrderOfInput).
 */
template <typename T, typename Tint>
NumberFieldOrder<T, Tint>
QuadraticOrderOfPolynomial(std::vector<std::string> const &l_poly,
                           std::string const &name,
                           bool allow_complex_places = false) {
  int d = UniversalScalarConversion<int, size_t>(l_poly.size()) - 1;
  if (d < 1) {
    std::cerr << name << " needs at least 2 coefficients\n";
    throw TerminalException{1};
  }
  std::vector<std::string> l_conj(d, "0");
  if (d > 1) {
    l_conj[1] = "1";
  } else {
    l_conj[0] = l_poly[0][0] == '-' ? l_poly[0].substr(1) : "-" + l_poly[0];
  }
  NumberField<T> K = ParseNumberField<T>(l_poly, l_conj, name);
  std::string error;
  std::optional<NumberFieldOrder<T, Tint>> opt_ord =
      NumberFieldOrderOfInput<T, Tint>(K, std::cerr, error, allow_complex_places);
  if (!opt_ord) {
    std::cerr << name << ": " << error << "\n";
    throw TerminalException{1};
  }
  return *opt_ord;
}

/*
  The maximal order of the field E = Q(theta), theta a root of the monic
  integral c_0 + c_1 x + ... + c_d x^d given by its coefficients, with the
  involution theta -> conj(theta) given by its coordinates on the powers of
  theta, not the identity: any number field (not only a CM field with its
  complex conjugation), for the Hermitian spaces of GENUS_Isotropy; name
  names the input in the messages. An input that is not such a field is an
  error (NumberFieldOrderOfInput).
 */
template <typename T, typename Tint>
NumberFieldOrder<T, Tint>
HermitianOrderOfPolynomial(std::vector<std::string> const &l_poly,
                           std::vector<std::string> const &l_conj,
                           std::string const &name) {
  NumberField<T> K = ParseNumberField<T>(l_poly, l_conj, name);
  std::string error;
  std::optional<NumberFieldOrder<T, Tint>> opt_ord =
      NumberFieldOrderOfInput<T, Tint>(K, std::cerr, error, true);
  if (!opt_ord) {
    std::cerr << name << ": " << error << "\n";
    throw TerminalException{1};
  }
  if (EAutIsIdentity(opt_ord->conj, *opt_ord)) {
    std::cerr << name << ": the involution is the identity\n";
    throw TerminalException{1};
  }
  return *opt_ord;
}

// clang-format off
#endif  // SRC_GENERA_NUMBERFIELDORDER_PARSING_H_
// clang-format on
