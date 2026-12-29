// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSSYMBOL_PARSING_H_
#define SRC_GENERA_HERMITIANGENUSSYMBOL_PARSING_H_

// clang-format off
#include "HermitianGenusSymbol.h"
#include "NumberFieldOrder_parsing.h"
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of a Hermitian lattice of a description file
  (HermitianGenusSymbol.h).
 */

/*
  The Z-basis (rows, realified coordinates) of the lattice given after the
  ring of a description file (read_number_field_realified_ring of NumberFieldOrder.h): O_E^m
  when nothing follows, the O_E-span of the r rows of g = sum_k theta^k g_k
  (r x m matrices, rational entries) for

    generators r [g_0] ... [g_{deg-1}]

  A lattice of rank m that is not free is given by m + 1 generators.
 */
template <typename T, typename Tint>
MyMatrix<T> read_herm_lattice_basis(DescriptionTokenReader<Tint> &tr,
                                    NumberFieldOrder<T, Tint> const &ord,
                                    RealifiedRing<T, Tint> const &ring) {
  int d = ord.deg;
  int m = ring.m;
  int n = ring.n();
  MyMatrix<T> A = IdentityMat<T>(n);
  if (!tr.at_end()) {
    tr.expect("generators");
    int r = tr.next_int();
    // the matrices g_k, read with rational entries
    std::vector<MyMatrix<T>> l_g;
    for (int k = 0; k < d; k++) {
      int n_row = tr.next_int();
      int n_col = tr.next_int();
      if (n_row != r || n_col != m) {
        std::cerr << "HERMSYM: the generator matrices must be " << r << " x "
                  << m << "\n";
        throw TerminalException{1};
      }
      MyMatrix<T> g(r, m);
      for (int i = 0; i < r; i++) {
        for (int j = 0; j < m; j++) {
          g(i, j) = ParseScalar<T>(tr.next());
        }
      }
      l_g.push_back(g);
    }
    // a generator in the realified coordinates (e_a times the i-th unit
    // vector at a m + i), then its multiples by the basis e of O_E
    MyMatrix<T> const &Binv = ord.basis_theta_inv;
    std::vector<MyMatrix<T>> l_mult =
        UniversalStdVectorMatrixConversion<T, Tint>(ring.l_ring_basis);
    MyMatrix<T> Gens(r * d, n);
    for (int i = 0; i < r; i++) {
      MyVector<T> v = ZeroVector<T>(n);
      for (int j = 0; j < m; j++) {
        MyVector<T> c(d);
        for (int k = 0; k < d; k++) {
          c(k) = l_g[k](i, j);
        }
        MyVector<T> x = Binv.transpose() * c;
        for (int a = 0; a < d; a++) {
          v(a * m + j) = x(a);
        }
      }
      for (int b = 0; b < d; b++) {
        MyVector<T> w = l_mult[b].transpose() * v;
        for (int k = 0; k < n; k++) {
          Gens(i * d + b, k) = w(k);
        }
      }
    }
    A = GetZbasis(Gens);
    if (A.rows() != n) {
      std::cerr << "HERMSYM: the generators span a lattice of rank "
                << A.rows() / d << ", not " << m << "\n";
      throw TerminalException{1};
    }
  }
  return A;
}

/*
  The generators of the lattice of Z-basis A (rows, realified coordinates)
  in the format read by read_herm_lattice_basis: the matrices g_0, ...,
  g_{deg-1}, n x m for the n rows of A, of the coefficients on the powers
  of theta.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>> herm_lattice_generators(NumberFieldOrder<T, Tint> const &ord,
                                                 RealifiedRing<T, Tint> const &ring,
                                                 MyMatrix<T> const &A) {
  int d = ord.deg;
  int m = ring.m;
  std::vector<MyMatrix<T>> l_g(d, MyMatrix<T>(A.rows(), m));
  for (int i = 0; i < A.rows(); i++) {
    for (int j = 0; j < m; j++) {
      MyVector<T> x(d);
      for (int a = 0; a < d; a++) {
        x(a) = A(i, a * m + j);
      }
      ElemE<T> c = ord.to_theta(x);
      for (int k = 0; k < d; k++) {
        l_g[k](i, j) = c[k];
      }
    }
  }
  return l_g;
}

/*
  The quadratic lattice (the involution being the identity) of the
  description file, passed to f: the ring, then the lattice as read by
  read_herm_lattice_basis, its form checked to be nondegenerate. prog
  names the program in the messages. The field may have complex places.
 */
template <typename T, typename Tint, typename F>
void with_quad_lattice_of_file(std::string const &file, std::string const &prog, F f) {
  DescriptionTokenReader<Tint> tr{read_description_tokens(file)};
  auto [ring, opt_ord] = read_number_field_realified_ring<T, Tint>(tr, std::cerr, true);
  if (!opt_ord) {
    std::cerr << prog << ": the ring of " << file
              << " must be given as a NumberField\n";
    throw TerminalException{1};
  }
  NumberFieldOrder<T, Tint> const &ord = *opt_ord;
  if (!EAutIsIdentity(ord.conj, ord)) {
    std::cerr << prog << ": the involution of " << file
              << " is not the identity\n";
    throw TerminalException{1};
  }
  MyMatrix<T> A = read_herm_lattice_basis<T, Tint>(tr, ord, ring);
  OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, A);
  if (DeterminantMat(UniversalMatrixConversion<T, Tint>(L.G)) == 0) {
    std::cerr << prog << ": the form of " << file << " is degenerate\n";
    throw TerminalException{1};
  }
  f(ring, A, L);
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENUSSYMBOL_PARSING_H_
// clang-format on
