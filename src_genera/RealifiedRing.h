// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_REALIFIEDRING_H_
#define SRC_GENERA_REALIFIEDRING_H_

// clang-format off
#include "ImagQuadRing.h"
#include "MAT_Matrix.h"
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_REALIFIED_RING
#endif

/*
  A lattice over R = Z or R = O_K = Z[omega] (omega^2 = s omega - p, K
  imaginary quadratic) with a form h, realified (the order O_E of any CM
  field, of degree d, is in NumberFieldOrder.h, with the same layout): the vector (x_1, ..., x_m)
  of R^m, x_j = a_j + b_j omega, is the row vector (a_1, ..., a_m, b_1, ...,
  b_m) of Z^{d m} (d = 1 for Z, 2 for O_K), a matrix of GL_m(R) is the
  matrix of the induced Z-linear map, acting on the right, and the form is
  replaced by the real form B = Tr_{K/Q} h. The group of h is then

    G = { g in GL_{d m}(Z) : g W = W g and g B g^T = B },

  W the matrix of the multiplication by omega. The form h is sesquilinear,
  linear in the first argument: h(u, v) = u h v^* on the row vectors.

  This is shared by src_projective_systems (the cell complexes) and
  src_genera (the genera of Hermitian lattices and the algebraic modular
  forms).
 */

template <typename T, typename Tint> struct RealifiedRing {
  int d = 1;
  int m = 0;
  // omega^2 = s omega - p: the trace and the norm of omega, unbounded
  Tint s{0};
  Tint p{0};
  MyMatrix<Tint> W;
  // the complex conjugation on the realified E^m (NumberFieldOrder.h); empty for the
  // rings of the description files
  MyMatrix<Tint> Conj;
  // the units of R acting on the realified E^m: the roots of unity (+-1
  // when d = 1), used by the cell complexes of src_projective_systems
  // (projective_complex.h)
  std::vector<MyMatrix<Tint>> l_unit;
  std::vector<MyMatrix<Tint>> l_ring_basis;
  MyMatrix<Tint> B;
  int n() const { return d * m; }
  ImagQuadRing<T> quad() const {
    return ImagQuadRing<T>{UniversalScalarConversion<T, Tint>(s),
                           UniversalScalarConversion<T, Tint>(p)};
  }
  // Whether g is in G: integral, R-linear and preserving B (used by
  // src_projective_systems/projective_complex.h).
  template <typename Tf> bool in_group(MyMatrix<Tf> const &g) const {
    if (!IsIntegralMatrix(g)) {
      return false;
    }
    MyMatrix<Tf> B_f = UniversalMatrixConversion<Tf, Tint>(B);
    if (d == 2) {
      MyMatrix<Tf> W_f = UniversalMatrixConversion<Tf, Tint>(W);
      if (g * W_f != W_f * g) {
        return false;
      }
    }
    return g * B_f * g.transpose() == B_f;
  }
  // The element a + b omega of O_K for the coordinate j of v.
  std::pair<T, T> entry(MyVector<Tint> const &v, int const &j) const {
    return {UniversalScalarConversion<T, Tint>(v(j)), UniversalScalarConversion<T, Tint>(v(m + j))};
  }
  /*
    The primitive vector of the line of v: v divided by the gcd of its
    entries (over R).
   */
  MyVector<Tint> primitive(MyVector<T> const &v_in) const {
    MyVector<T> v = RemoveFractionVector(v_in);
    if (d == 1) {
      return UniversalVectorConversion<Tint, T>(v);
    }
    ImagQuadRing<T> ring = quad();
    std::vector<std::pair<T, T>> l_x;
    for (int j = 0; j < m; j++) {
      std::pair<T, T> x{v(j), v(m + j)};
      if (!EIsZero(x, ring)) {
        l_x.push_back(x);
      }
    }
    std::optional<std::pair<T, T>> opt = ring.gcd(l_x);
    if (!opt) {
      // a case not done: R not principal, and the ideal of the entries not
      // principal, so that the line has no primitive vector
      std::cerr << "RING: primitive, the gcd of the entries is not principal\n";
      throw TerminalException{1};
    }
    MyVector<Tint> w(n());
    for (int j = 0; j < m; j++) {
      std::pair<T, T> y = EMul({v(j), v(m + j)}, EInv(*opt, ring), ring);
      w(j) = UniversalScalarConversion<Tint, T>(y.first);
      w(m + j) = UniversalScalarConversion<Tint, T>(y.second);
    }
    return w;
  }
};

/*
  The matrix W of the multiplication by omega on the realified R^m:
  (a, b) -> omega (a + b omega) = -p b + (a + s b) omega.
 */
template <typename Tint>
MyMatrix<Tint> get_omega_matrix(int const &m, Tint const &s, Tint const &p) {
  MyMatrix<Tint> W = ZeroMatrix<Tint>(2 * m, 2 * m);
  for (int j = 0; j < m; j++) {
    W(j, m + j) = 1;
    W(m + j, j) = -p;
    W(m + j, m + j) = s;
  }
  return W;
}

/*
  The real form B: for R = Z the form h itself, for R = O_K the trace form
  Tr_{K/Q} h(e, f) on the real basis e_j, omega e_j of O_K^m, h = h_a +
  omega h_b.
 */
template <typename T, typename Tint>
MyMatrix<Tint> get_real_form(int const &m, Tint const &s, Tint const &p,
                             MyMatrix<Tint> const &h_a,
                             MyMatrix<Tint> const &h_b) {
  ImagQuadRing<T> ring{UniversalScalarConversion<T, Tint>(s),
                       UniversalScalarConversion<T, Tint>(p)};
  std::vector<std::pair<T, T>> l_basis{{T(1), T(0)}, {T(0), T(1)}};
  MyMatrix<Tint> B(2 * m, 2 * m);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      std::pair<T, T> h_ij{UniversalScalarConversion<T, Tint>(h_a(i, j)), UniversalScalarConversion<T, Tint>(h_b(i, j))};
      for (int ki = 0; ki < 2; ki++) {
        for (int kj = 0; kj < 2; kj++) {
          std::pair<T, T> val =
              EMul(EMul(l_basis[ki], h_ij, ring), EApply(ring.conj, l_basis[kj], ring), ring);
          B(ki * m + i, kj * m + j) =
              UniversalScalarConversion<Tint, T>(ring.trace(val));
        }
      }
    }
  }
  return B;
}

// clang-format off
#endif  // SRC_GENERA_REALIFIEDRING_H_
// clang-format on
