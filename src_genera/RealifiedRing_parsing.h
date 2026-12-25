// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_REALIFIEDRING_PARSING_H_
#define SRC_GENERA_REALIFIEDRING_PARSING_H_

// clang-format off
#include "RealifiedRing.h"
#include "parsing.h"
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of the realified rings (RealifiedRing.h): the head of a
  description file and the names of ring elements.
 */

/*
  The ring and the form, the head of a description file:

    ring Z                     or   ring QuadraticImag s p
    dimension m
    form [m x m matrix]        or   form [h_a] [h_b]     (h = h_a + omega h_b)
 */
template <typename T, typename Tint>
RealifiedRing<T, Tint> read_realified_ring(DescriptionTokenReader<Tint> &tr) {
  RealifiedRing<T, Tint> ring;
  tr.expect("ring");
  std::string ring_name = tr.next();
  if (ring_name == "Z") {
    ring.d = 1;
  } else if (ring_name == "QuadraticImag") {
    ring.d = 2;
    ring.s = ParseCheckedScalar<Tint>(tr.next(), "the s of the ring QuadraticImag");
    ring.p = ParseCheckedScalar<Tint>(tr.next(), "the p of the ring QuadraticImag");
  } else {
    std::cerr << "RING: the ring should be Z or QuadraticImag, not "
              << ring_name << "\n";
    throw TerminalException{1};
  }
  tr.expect("dimension");
  ring.m = tr.next_int();
  int n = ring.n();
  tr.expect("form");
  if (ring.d == 1) {
    ring.B = tr.next_matrix();
  } else {
    MyMatrix<Tint> h_a = tr.next_matrix();
    MyMatrix<Tint> h_b = tr.next_matrix();
    ring.B = get_real_form<T, Tint>(ring.m, ring.s, ring.p, h_a, h_b);
  }
  if (ring.B.rows() != n || ring.B.cols() != n) {
    std::cerr << "RING: the form should be of dimension " << n << "\n";
    throw TerminalException{1};
  }
  MyMatrix<Tint> id = IdentityMat<Tint>(n);
  ring.l_ring_basis.push_back(id);
  if (ring.d == 1) {
    ring.l_unit = {id, MyMatrix<Tint>(-id)};
  } else {
    ring.W = get_omega_matrix<Tint>(ring.m, ring.s, ring.p);
    ring.l_ring_basis.push_back(ring.W);
    ImagQuadRing<T> iq = ring.quad();
    for (auto &u : iq.units()) {
      MyMatrix<Tint> U = UniversalScalarConversion<Tint, T>(u.first) * id +
                         UniversalScalarConversion<Tint, T>(u.second) * ring.W;
      ring.l_unit.push_back(U);
    }
  }
  return ring;
}

/*
  Elements of R named in a comma separated list: an integer N or, over
  O_K, a + b omega written "a+bw", "a-bw", "bw" (w = omega). Used for the
  levels (a generator of the ideal) and the primes; a and b in Tint.
 */
template <typename Tint> struct RingElementName {
  std::string name;
  Tint a;
  Tint b;
};

template <typename Tint>
std::vector<RingElementName<Tint>> parse_ring_elements(std::string const &str) {
  std::vector<RingElementName<Tint>> l;
  for (auto &s : STRING_Split(str, ",")) {
    size_t pos_w = s.find('w');
    if (pos_w == std::string::npos) {
      l.push_back({s, ParseCheckedScalar<Tint>(s, "the ring element " + s), Tint(0)});
      continue;
    }
    // The position of the sign separating a and b (not the leading one).
    size_t pos_sign = std::string::npos;
    for (size_t i = 1; i < pos_w; i++) {
      if (s[i] == '+' || s[i] == '-') {
        pos_sign = i;
      }
    }
    Tint a(0);
    std::string str_b;
    if (pos_sign == std::string::npos) {
      str_b = s.substr(0, pos_w);
    } else {
      a = ParseCheckedScalar<Tint>(s.substr(0, pos_sign), "the a of the ring element " + s);
      str_b = s.substr(pos_sign, pos_w - pos_sign);
      if (str_b[0] == '+') {
        str_b = str_b.substr(1);
      }
    }
    Tint b(1);
    if (str_b == "-") {
      b = Tint(-1);
    } else if (!str_b.empty()) {
      b = ParseCheckedScalar<Tint>(str_b, "the b of the ring element " + s);
    }
    l.push_back({s, a, b});
  }
  return l;
}

// clang-format off
#endif  // SRC_GENERA_REALIFIEDRING_PARSING_H_
// clang-format on
