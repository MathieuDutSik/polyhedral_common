// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ORDERLATTICE_H_
#define SRC_GENERA_ORDERLATTICE_H_

// clang-format off
#include "PrimeIdeal.h"
#include "RealifiedRing.h"
#include "MAT_MatrixInt.h"
#include "MAT_MatrixInverse.h"
#include "Valuation.h"
#include <algorithm>
#include <functional>
#include <type_traits>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_ORDER_LATTICE
#endif

/*
  The lattices over the order O_E of a number field with an involution
  (NumberFieldOrder.h): Hermitian lattices over a CM field, quadratic
  lattices over a totally real field (the identity involution), and the
  Z-lattices as the case of the order Z. A lattice is a Z-lattice, its
  trace form, with the action of O_E on it; the line spaces
  (LineSpaceOrbits.h), the neighbors (OrderLatticeNeighbor.h) and the
  enumeration (GenusEnumeration.h) take it in this form.
 */

/*
  A lattice L over the order O_E of NumberFieldOrder.h, with its form h
  (Hermitian for a CM field, symmetric bilinear for the identity
  involution), in the coordinates of a Z-basis: the trace form G = Tr_{E/Q}
  h and the multiplication matrices Omega_a of the basis e of O_E (y -> y
  Omega_a). h(y, x) on e is the solution z of Tr(e_a z) = y Omega_a G x^T
  (form). A Z-lattice is the case O_E = Z (NumberFieldOrderRationals),
  Omega = {Id} and h = G (OrderLatticeOfGram).
 */
template <typename T, typename Tint> struct OrderLattice {
  std::reference_wrapper<NumberFieldOrder<T, Tint> const> ord;
  MyMatrix<Tint> G;
  std::vector<MyMatrix<Tint>> Omega;
  MyMatrix<T> tr_inv;
  int n() const { return G.rows(); }
  MyMatrix<Tint> mult_of(MyVector<Tint> const &a) const {
    MyMatrix<Tint> M = ZeroMatrix<Tint>(n(), n());
    for (int k = 0; k < a.size(); k++) {
      if (a(k) != 0) {
        M += a(k) * Omega[k];
      }
    }
    return M;
  }
  MyVector<T> form(MyVector<Tint> const &y, MyVector<Tint> const &x) const {
    int d = ord.get().deg;
    MyVector<Tint> Gx = G * x;
    MyVector<T> t(d);
    for (int a = 0; a < d; a++) {
      MyVector<Tint> yO = Omega[a].transpose() * y;
      t(a) = UniversalScalarConversion<T, Tint>(yO.dot(Gx));
    }
    return tr_inv * t;
  }
};

// The inverse of the matrix Tr(e_a e_b) of the trace form of O_E.
template <typename T, typename Tint>
MyMatrix<T> OrderTraceFormInverse(NumberFieldOrder<T, Tint> const &ord) {
  int d = ord.deg;
  MyMatrix<T> Tr(d, d);
  for (int a = 0; a < d; a++) {
    for (int b = 0; b < d; b++) {
      MyVector<Tint> ea = ZeroVector<Tint>(d), eb = ZeroVector<Tint>(d);
      ea(a) = 1;
      eb(b) = 1;
      Tr(a, b) = UniversalScalarConversion<T, Tint>(
          ord.trace_of(EMul(ea, eb, ord)));
    }
  }
  return Inverse(Tr);
}

// The lattice of trace form G and multiplication matrices Omega.
template <typename T, typename Tint>
OrderLattice<T, Tint>
OrderLatticeOfForms(NumberFieldOrder<T, Tint> const &ord,
                    MyMatrix<Tint> const &G,
                    std::vector<MyMatrix<Tint>> const &Omega) {
  return OrderLattice<T, Tint>{std::cref(ord), G, Omega,
                               OrderTraceFormInverse(ord)};
}

// The Z-lattice of Gram matrix G over the order Z of ord_Z
// (NumberFieldOrderRationals).
template <typename T, typename Tint>
OrderLattice<T, Tint> OrderLatticeOfGram(NumberFieldOrder<T, Tint> const &ord_Z,
                                         MyMatrix<Tint> const &G) {
#ifdef SANITY_CHECK_ORDER_LATTICE
  if (ord_Z.deg != 1) {
    std::cerr << "ORDLAT: the order of a Z-lattice is not of degree 1\n";
    throw TerminalException{1};
  }
#endif
  std::vector<MyMatrix<Tint>> Omega{IdentityMat<Tint>(G.rows())};
  return OrderLatticeOfForms(ord_Z, G, Omega);
}

/*
  The lattice of basis A (rows, rational, in the coordinates of the Z-basis
  of L) in the space of L: G = A G_L A^T and Omega_a = A Omega_a A^{-1},
  which are integral when A spans an O_E-module on which the trace form is
  integral.
 */
template <typename T, typename Tint>
OrderLattice<T, Tint> OrderSublatticeOfBasis(OrderLattice<T, Tint> const &L,
                                             MyMatrix<T> const &A) {
  MyMatrix<T> G_T = UniversalMatrixConversion<T, Tint>(L.G);
  OrderLattice<T, Tint> res{
      L.ord,
      UniversalMatrixConversion<Tint, T>(A * G_T * A.transpose()),
      {},
      L.tr_inv};
  MyMatrix<T> Ainv = Inverse(A);
  for (auto const &R : L.Omega) {
    MyMatrix<T> O = A * UniversalMatrixConversion<T, Tint>(R) * Ainv;
#ifdef SANITY_CHECK_ORDER_LATTICE
    if (!IsIntegralMatrix(O)) {
      std::cerr << "ORDLAT: the lattice is not an O_E-module\n";
      throw TerminalException{1};
    }
#endif
    res.Omega.push_back(UniversalMatrixConversion<Tint, T>(O));
  }
  return res;
}

/*
  The lattice of basis A (rows) in the realified space of ring: the
  sublattice of O_E^m (the trace form ring.B, the multiplication matrices
  R_a of the basis of O_E) of basis A.
 */
template <typename T, typename Tint>
OrderLattice<T, Tint>
OrderLatticeOfBasis(NumberFieldOrder<T, Tint> const &ord,
                    RealifiedRing<T, Tint> const &ring, MyMatrix<T> const &A) {
  return OrderSublatticeOfBasis(
      OrderLatticeOfForms(ord, ring.B, ring.l_ring_basis), A);
}

// The lattice O_E of rank 1 with the form h(x, y) = x conj(y).
template <typename T, typename Tint>
OrderLattice<T, Tint>
OrderLatticeOfUnitForm(NumberFieldOrder<T, Tint> const &ord) {
  int d = ord.deg;
  std::vector<MyMatrix<T>> h(d, ZeroMatrix<T>(1, 1));
  h[0](0, 0) = T(1);
  RealifiedRing<T, Tint> ring = NumberFieldOrderRealifiedRing<T, Tint>(ord, 1, h);
  return OrderLatticeOfBasis(ord, ring, IdentityMat<T>(d));
}

/*
  The pair (G, G Omega^T) of the lattice of basis A (rows in the ambient
  space): G its trace form, Omega the multiplication by theta on the basis.
  The integral matrices preserving both are the unitary isometries, so the
  automorphism group, the canonical form and the isometries of the pair are
  those of the lattice over O_E (OrderLattice.h, NumberFieldOrder.h).
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>>
OrderPairOfBasis_field(RealifiedRing<T, Tint> const &ring,
                       MyMatrix<T> const &A) {
  MyMatrix<T> G = A * UniversalMatrixConversion<T, Tint>(ring.B) * A.transpose();
  MyMatrix<T> Om = A * UniversalMatrixConversion<T, Tint>(ring.W) * Inverse(A);
  MyMatrix<T> GOm = G * Om.transpose();
  std::vector<MyMatrix<T>> pair;
  pair.push_back(std::move(G));
  pair.push_back(std::move(GOm));
  return pair;
}

/*
  Over the rationals the products are done over the integers, with
  A = A_r / m (one common denominator): G = A_r B A_r^T / m^2 and, A^{-1} =
  m adj(A_r) / det(A_r), Omega = A_r W adj(A_r) / det(A_r), so that G
  Omega^T = G_r Omega_r^T / (m^2 det(A_r)). Over the field, with the
  normalization of a fraction at every operation, it was 9% of the
  enumeration of the identity of rank 4 over the cubic field of
  discriminant 229.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>>
OrderPairOfBasis(RealifiedRing<T, Tint> const &ring,
                 MyMatrix<std::type_identity_t<T>> const &A) {
  if constexpr (is_implementation_of_Q<T>::value) {
    using Tring = typename underlying_ring<T>::ring_type;
    FractionMatrixRing<T> fa = RemoveFractionMatrixPlusCoeffRing(A);
    MyMatrix<Tring> const &A_r = fa.TheMat;
    MyMatrix<Tring> G_r =
        A_r * UniversalMatrixConversion<Tring, Tint>(ring.B) * A_r.transpose();
    std::pair<MyMatrix<Tring>, Tring> adj = AdjugateDeterminant(A_r);
    MyMatrix<Tring> Om_r =
        A_r * UniversalMatrixConversion<Tring, Tint>(ring.W) * adj.first;
    MyMatrix<Tring> GOm_r = G_r * Om_r.transpose();
    T m2 = fa.TheMult * fa.TheMult;
    T det_T = UniversalScalarConversion<T, Tring>(adj.second);
    std::vector<MyMatrix<T>> pair;
    pair.push_back(UniversalMatrixConversion<T, Tring>(G_r) / m2);
    pair.push_back(UniversalMatrixConversion<T, Tring>(GOm_r) / (m2 * det_T));
#ifdef SANITY_CHECK_ORDER_LATTICE
    if (pair != OrderPairOfBasis_field(ring, A)) {
      std::cerr << "ORDLAT: the pair over the ring differs from the one over "
                   "the field\n";
      throw TerminalException{1};
    }
#endif
    return pair;
  } else {
    return OrderPairOfBasis_field(ring, A);
  }
}

/*
  Whether L is unimodular at every prime above ell: the volume of L is a unit
  at ell and h(L, L) is in O_E at ell. The volume alone is not enough, the
  scales of the Jordan blocks may cancel: (-1,2)(1,2) at a ramified prime, or
  -1 and 1 at two primes above ell.
 */
template <typename T, typename Tint>
bool OrderLatticeIsUnimodularAt(OrderLattice<T, Tint> const &L, Tint const &ell) {
  int d = L.ord.get().deg;
  int m = L.n() / d;
  Tint det = DeterminantMat(L.G);
  Tint disc = DeterminantMat(L.ord.get().trace_norm_form());
  int v_det = (det == 0) ? 0 : IntegerValuation(det, ell);
  if (v_det != m * IntegerValuation(disc, ell)) {
    return false;
  }
  // The row i of Omega_a G is (Tr(e_a h(y_i, x_j)))_j, see form: the
  // coordinates of the h(y_i, x_j) on e have no ell in their denominators.
  std::vector<MyMatrix<T>> l_tr;
  for (auto const &O : L.Omega) {
    l_tr.push_back(UniversalMatrixConversion<T, Tint>(O * L.G));
  }
  T ell_frac = UniversalScalarConversion<T, Tint>(ell);
  for (int c = 0; c < d; c++) {
    MyMatrix<T> H = ZeroMatrix<T>(L.n(), L.n());
    for (int a = 0; a < d; a++) {
      H += L.tr_inv(c, a) * l_tr[a];
    }
    for (int i = 0; i < L.n(); i++) {
      for (int j = 0; j < L.n(); j++) {
        // x is integral at ell iff ell does not divide its denominator
        T den = GetDenominator(H(i, j));
        T quot = den / ell_frac;
        if (IsInteger(quot)) {
          return false;
        }
      }
    }
  }
  return true;
}

// The Z-basis (rows, in the coordinates of L) of I L, I given by a Z-basis.
template <typename T, typename Tint>
MyMatrix<Tint> OrderIdealTimesLattice(OrderLattice<T, Tint> const &L,
                                     MyMatrix<Tint> const &I) {
  int n = L.n();
  MyMatrix<Tint> Gen(I.rows() * n, n);
  for (int r = 0; r < I.rows(); r++) {
    MyMatrix<Tint> M = L.mult_of(GetMatrixRow(I, r));
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        Gen(r * n + i, j) = M(i, j);
      }
    }
  }
  return GetZbasis(Gen);
}

/*
  The P-valuation of the norm ideal at a prime P of the lattice of basis B
  (rows, rational, in the coordinates of L): the values of the quadratic
  form x -> h(x, x) on the Z-span of a Z-basis z are spanned by the h(z_k,
  z_k) and the Tr_{E/K_0} h(z_k, z_l), computed on the D z_k, D a common
  denominator, and divided by D^2.
 */
template <typename T, typename Tint>
int OrderLatticeNormValOfBasis(OrderLattice<T, Tint> const &L,
                               PrimeIdeal<Tint> const &P,
                               MyMatrix<T> const &B) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  T D = MatrixDenominator(B);
  T D2 = D * D;
  MyMatrix<T> C = UniversalMatrixConversion<T, Tint>(ord.conj.on_basis).transpose();
  std::vector<MyVector<Tint>> l_b;
  for (int i = 0; i < B.rows(); i++) {
    l_b.push_back(
        UniversalVectorConversion<Tint, T>(D * GetMatrixRow(B, i)));
  }
  Valuation best = Valuation::infinite();
  for (size_t k = 0; k < l_b.size(); k++) {
    MyVector<T> hkk = L.form(l_b[k], l_b[k]) / D2;
    best = std::min(best, PrimeIdealVal(ord, P, hkk));
    for (size_t l = k + 1; l < l_b.size(); l++) {
      MyVector<T> h = L.form(l_b[k], l_b[l]);
      best = std::min(best, PrimeIdealVal(ord, P, (h + C * h) / D2));
    }
  }
  // B spans a nondegenerate lattice, of a nonzero norm
  return best.value();
}

// The P-valuation of the norm ideal n(L) at a prime P.
template <typename T, typename Tint>
int OrderLatticeNormValAt(OrderLattice<T, Tint> const &L,
                          PrimeIdeal<Tint> const &P) {
  return OrderLatticeNormValOfBasis(L, P, IdentityMat<T>(L.n()));
}

// clang-format off
#endif  // SRC_GENERA_ORDERLATTICE_H_
// clang-format on
