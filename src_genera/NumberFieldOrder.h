// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_NUMBERFIELDORDER_H_
#define SRC_GENERA_NUMBERFIELDORDER_H_

// clang-format off
#include "RealifiedRing.h"
#include "MatrixUtilities.h"
#include "ScalarNumberField.h"
#include "MaximalOrders.h"
#include "Shvec_exact.h"
#include "RingDescription.h"
#include "RingAutomorphism.h"
#include "PrimeDecomposition.h"
#include "PolynomialRealRoots.h"
#include <optional>
#include <string>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_NUMBER_FIELD_ORDER
#endif

/*
  The order O_E of a number field E = Q(theta) with an involution, and the
  lattices over it realified (RealifiedRing.h) for any degree d = [E : Q].
  The involution is the complex conjugation of a CM field (Hermitian
  lattices) or the identity (quadratic lattices). The trace form
  Tr(x conj(y)) is then positive definite when E is CM or totally real,
  and the roots of unity are its vectors of norm d. A field with a complex
  place and the identity (quadratic lattices over it) has an indefinite
  form: its roots of unity are +-1 when it has a real place (a root of
  unity of order n > 2 has no real conjugate), and they are not computed
  when it is totally complex; the searches of elements then use the
  coordinates on e (search_form).

  E is given by the NumberField of ScalarNumberField.h: the minimal
  polynomial of theta, monic and integral, and the image of theta by the
  involution on the powers of theta. O_E is the maximal
  order (Round 2 of MaximalOrders.h, from Z[theta]), or Z[theta] itself
  when asked, as the quadratic rings Z[omega] of the description files
  are. The elements are coordinate row vectors on a Z-basis e_0, ..., e_{d-1}
  of O_E with e_0 = 1, and an element acts by its multiplication matrix on
  the right, x -> x M, as in ScalarNumberField.h. The roots of unity are
  the x of O_E with Tr(x conj(x)) = d: that sum of the |sigma(x)|^2 is at
  least d for a nonzero integer (for the identity on a totally real field,
  the roots of unity are +-1), with equality exactly when every
  |sigma(x)| = 1 (Kronecker).

  The realified lattice: the vector (x_1, ..., x_m) of E^m, x_j = sum_a
  c_{a, j} e_a, is the row vector with c_{a, j} at the position a m + j,
  which is the layout of RealifiedRing.h for O_K = Z[omega] (e_0 = 1, e_1 =
  omega). The form is B = Tr_{E/Q} h. A Z-linear map is O_E-linear iff it
  commutes with the multiplication by theta, which generates E, so the
  pair (B, B W^T), W the multiplication by theta, is the family whose
  canonical forms and automorphism groups are those of the Hermitian
  lattice: an E-linear map preserving Tr h preserves h, the trace form
  being nondegenerate.

  The order is a ring description (RingDescription.h) on these coordinate
  vectors: EAdd(x, y, ord), EMul(x, y, ord), ... Its automorphisms
  (RingAutomorphism.h) are the OrderAutomorphism, the restrictions of the
  automorphisms of E that preserve O_E (all of them for the maximal
  order); the involution conj is the restriction of that of E.

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Section 6.1: Definition 6.1.1, the p-radical and
    p-maximality; Theorem 6.1.3 (Pohst-Zassenhaus); Algorithm 6.1.8, Round 2)
 */

/*
  An automorphism s of the order: the row a of on_basis is s(e_a) on the
  basis e, so that s(x) is x on_basis, the row vector x, as the
  multiplications. Built by OrderAutomorphismOfField.
 */
template <typename Tint> struct OrderAutomorphism {
  MyMatrix<Tint> on_basis;
};

template <typename T, typename Tint> struct NumberFieldOrder {
  using Elt = MyVector<Tint>;
  using Aut = OrderAutomorphism<Tint>;
  static constexpr bool is_field = false;
  NumberField<T> field;
  int deg;
  // the rows: the basis e_a of O_E on the powers of theta, and its inverse
  MyMatrix<T> basis_theta;
  MyMatrix<T> basis_theta_inv;
  // the multiplication by e_a on the basis e, and the involution
  std::vector<MyMatrix<Tint>> mult;
  OrderAutomorphism<Tint> conj;
  // theta on the basis e
  MyVector<Tint> theta;
  // the trace of e_a
  std::vector<Tint> trace;
  // the number of real places of E
  int n_real = 0;
  // whether Tr(x conj(y)) is positive definite: a CM field with its
  // complex conjugation or a totally real field with the identity (not a
  // field with a complex place and the identity, nor one whose involution
  // fixes a real place or is not the complex conjugation)
  bool trace_pos_def = false;
  // the roots of unity; not computed for a totally complex field whose
  // Tr(x conj(y)) is not definite (only the Hermitian lattices, over a CM
  // field, need them)
  std::optional<std::vector<MyVector<Tint>>> roots_of_unity;
  // The multiplication matrix of the element x (on the basis e).
  MyMatrix<Tint> mult_matrix(MyVector<Tint> const &x) const {
    MyMatrix<Tint> M = ZeroMatrix<Tint>(deg, deg);
    for (int a = 0; a < deg; a++) {
      if (x(a) != 0) {
        M += x(a) * mult[a];
      }
    }
    return M;
  }
  Tint trace_of(MyVector<Tint> const &x) const {
    Tint t(0);
    for (int a = 0; a < deg; a++) {
      t += x(a) * trace[a];
    }
    return t;
  }
  // The element of coordinates a_e on the basis e, on the powers of theta
  // (the ElemE of the field), and back.
  ElemE<T> to_theta(MyVector<T> const &a_e) const {
    MyVector<T> th = basis_theta.transpose() * a_e;
    ElemE<T> x(deg, T(0));
    for (int k = 0; k < deg; k++) {
      x[k] = th(k);
    }
    return x;
  }
  MyVector<T> to_e(ElemE<T> const &x) const {
    MyVector<T> th(deg);
    for (int k = 0; k < deg; k++) {
      th(k) = x[k];
    }
    return basis_theta_inv.transpose() * th;
  }
  bool trace_definite() const { return trace_pos_def; }
  // A positive definite form on O_E for the searches of elements:
  // Tr(x conj(y)) when it is definite, otherwise the sum of the squares of
  // the coordinates on e.
  MyMatrix<Tint> search_form() const {
    if (trace_definite()) {
      return trace_norm_form();
    }
    return IdentityMat<Tint>(deg);
  }
  // The form Tr(x conj(y)) on the basis e, positive definite when
  // trace_definite().
  MyMatrix<Tint> trace_norm_form() const {
    MyMatrix<Tint> Q(deg, deg);
    for (int a = 0; a < deg; a++) {
      for (int b = 0; b < deg; b++) {
        MyVector<Tint> ea = ZeroVector<Tint>(deg), eb = ZeroVector<Tint>(deg);
        ea(a) = 1;
        eb(b) = 1;
        Q(a, b) = trace_of(EMul(ea, EApply(conj, eb, *this), *this));
      }
    }
    return Q;
  }
};

template <typename T, typename Tint>
MyVector<Tint> EZero(NumberFieldOrder<T, Tint> const &ord) {
  return ZeroVector<Tint>(ord.deg);
}
// e_0 = 1
template <typename T, typename Tint>
MyVector<Tint> EOne(NumberFieldOrder<T, Tint> const &ord) {
  MyVector<Tint> x = ZeroVector<Tint>(ord.deg);
  x(0) = 1;
  return x;
}
template <typename T, typename Tint>
MyVector<Tint> EAdd(MyVector<Tint> const &x, MyVector<Tint> const &y,
                    NumberFieldOrder<T, Tint> const &) {
  return x + y;
}
template <typename T, typename Tint>
MyVector<Tint> ESub(MyVector<Tint> const &x, MyVector<Tint> const &y,
                    NumberFieldOrder<T, Tint> const &) {
  return x - y;
}
template <typename T, typename Tint>
MyVector<Tint> ENeg(MyVector<Tint> const &x,
                    NumberFieldOrder<T, Tint> const &) {
  return -x;
}
template <typename T, typename Tint>
MyVector<Tint> EMul(MyVector<Tint> const &x, MyVector<Tint> const &y,
                    NumberFieldOrder<T, Tint> const &ord) {
  return ord.mult_matrix(x).transpose() * y;
}
template <typename T, typename Tint>
bool EIsZero(MyVector<Tint> const &x, NumberFieldOrder<T, Tint> const &) {
  return IsZeroVector(x);
}
template <typename T, typename Tint>
bool EEqual(MyVector<Tint> const &x, MyVector<Tint> const &y,
            NumberFieldOrder<T, Tint> const &) {
  return x == y;
}

static_assert(RingDescription<NumberFieldOrder<mpq_class, mpz_class>>);

template <typename T, typename Tint>
MyVector<Tint> EApply(OrderAutomorphism<Tint> const &s, MyVector<Tint> const &x,
                      NumberFieldOrder<T, Tint> const &) {
  return s.on_basis.transpose() * x;
}
template <typename T, typename Tint>
OrderAutomorphism<Tint> EAutIdentity(NumberFieldOrder<T, Tint> const &ord) {
  return {IdentityMat<Tint>(ord.deg)};
}
// s o t: x -> (x t.on_basis) s.on_basis
template <typename T, typename Tint>
OrderAutomorphism<Tint> EAutCompose(OrderAutomorphism<Tint> const &s,
                                    OrderAutomorphism<Tint> const &t,
                                    NumberFieldOrder<T, Tint> const &) {
  return {t.on_basis * s.on_basis};
}
template <typename T, typename Tint>
bool EAutEqual(OrderAutomorphism<Tint> const &s,
               OrderAutomorphism<Tint> const &t,
               NumberFieldOrder<T, Tint> const &) {
  return s.on_basis == t.on_basis;
}

static_assert(RingWithAutomorphisms<NumberFieldOrder<mpq_class, mpz_class>>);

// The basis e_0, ..., e_{d-1} of the order.
template <typename T, typename Tint>
std::vector<MyVector<Tint>> OrderBasis(NumberFieldOrder<T, Tint> const &ord) {
  std::vector<MyVector<Tint>> res;
  for (int a = 0; a < ord.deg; a++) {
    MyVector<Tint> ea = ZeroVector<Tint>(ord.deg);
    ea(a) = 1;
    res.push_back(ea);
  }
  return res;
}

/*
  The restriction to the order of the automorphism s of its field, if s
  preserves the order: the matrix of s on the basis e is that on the powers
  of theta conjugated by the change of basis, integral iff s(O) = O (s(O)
  is an order of the same discriminant, so s(O) in O is s(O) = O).
 */
template <typename T, typename Tint>
std::optional<OrderAutomorphism<Tint>>
OrderAutomorphismOfField(FieldAutomorphism<T> const &s,
                         NumberFieldOrder<T, Tint> const &ord) {
  NumberField<T> const &K = ord.field;
  int d = ord.deg;
  MyMatrix<T> S(d, d);
  for (int j = 0; j < d; j++) {
    ElemE<T> c = EApply(s, EZetaPower(j, K), K);
    for (int i = 0; i < d; i++) {
      S(j, i) = c[i];
    }
  }
  MyMatrix<T> M = ord.basis_theta * S * ord.basis_theta_inv;
  if (!IsIntegralMatrix(M)) {
    return {};
  }
  OrderAutomorphism<Tint> res{UniversalMatrixConversion<Tint, T>(M)};
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
  if (!RingMorphismOnElements(res, OrderBasis(ord), ord)) {
    std::cerr << "NFORDER: the restriction of an automorphism of the field "
                 "is not a ring morphism\n";
    throw TerminalException{1};
  }
#endif
  return res;
}

/*
  A Z-basis of the lattice spanned by the rows of A (full rank, rational)
  whose first vector is v, a primitive vector of it: the coordinates of v
  on the rows are completed to a unimodular matrix.
 */
template <typename T, typename Tint>
MyMatrix<T> NumberFieldOrderBasisStartingWith(MyMatrix<T> const &A,
                                     MyVector<T> const &v) {
  int n = A.rows();
  std::optional<MyVector<T>> opt = SolutionMat(A, v);
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
  if (!opt || !IsIntegralVector(*opt)) {
    std::cerr << "NFORDER: 1 is not in the order\n";
    throw TerminalException{1};
  }
#endif
  MyVector<Tint> c = UniversalVectorConversion<Tint, T>(*opt);
  // the coordinates of v, then n - 1 vectors completing them to a basis
  MyMatrix<Tint> compl_c = ComplementToBasis(c);
  MyMatrix<Tint> U(n, n);
  for (int j = 0; j < n; j++) {
    U(0, j) = c(j);
  }
  for (int i = 0; i < n - 1; i++) {
    for (int j = 0; j < n; j++) {
      U(i + 1, j) = compl_c(i, j);
    }
  }
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
  if (T_abs(DeterminantMat(U)) != 1) {
    std::cerr << "NFORDER: 1 is not primitive in the order\n";
    throw TerminalException{1};
  }
#endif
  return UniversalMatrixConversion<T, Tint>(U) * A;
}

template <typename T, typename Tint>
NumberFieldOrder<T, Tint> NumberFieldOrderOfField(NumberField<T> const &K, bool maximal,
                                std::ostream &os) {
  int d = K.deg;
  NumberFieldOrder<T, Tint> ord;
  ord.field = K;
  ord.deg = d;
  // Z[theta]: the multiplication matrices of the powers of theta
  std::vector<MyMatrix<T>> O0;
  for (int k = 0; k < d; k++) {
    O0.push_back(EMulMatrix(EZetaPower(k, K), K));
  }
  std::vector<MyMatrix<T>> O = maximal ? CommutativeMaximalOrder<T, Tint>(O0)
                                       : O0;
  MyMatrix<T> A(d, d);
  for (int a = 0; a < d; a++) {
    // 1 * M is the element of the matrix M
    for (int i = 0; i < d; i++) {
      A(a, i) = O[a](0, i);
    }
  }
  MyVector<T> one = ZeroVector<T>(d);
  one(0) = 1;
  ord.basis_theta = NumberFieldOrderBasisStartingWith<T, Tint>(A, one);
  MyMatrix<T> Binv = Inverse(ord.basis_theta);
  ord.basis_theta_inv = Binv;
  auto to_int = [&](MyMatrix<T> const &M) -> MyMatrix<Tint> {
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
    if (!IsIntegralMatrix(M)) {
      std::cerr << "NFORDER: the basis is not that of an order\n";
      throw TerminalException{1};
    }
#endif
    return UniversalMatrixConversion<Tint, T>(M);
  };
  for (int a = 0; a < d; a++) {
    ElemE<T> e_a(d, T(0));
    for (int i = 0; i < d; i++) {
      e_a[i] = ord.basis_theta(a, i);
    }
    MyMatrix<T> M = EMulMatrix(e_a, K);
    ord.mult.push_back(to_int(ord.basis_theta * M * Binv));
  }
  std::optional<OrderAutomorphism<Tint>> opt_conj =
      OrderAutomorphismOfField(K.conj, ord);
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
  if (!opt_conj) {
    std::cerr << "NFORDER: the involution does not preserve the order\n";
    throw TerminalException{1};
  }
#endif
  ord.conj = *opt_conj;
  MyVector<T> theta_t = ZeroVector<T>(d);
  if (d > 1) {
    theta_t(1) = 1;
  } else {
    theta_t(0) = -UniversalScalarConversion<T, typename NumberField<T>::Tint>(K.Phi[0]);
  }
  MyVector<T> theta_e = Binv.transpose() * theta_t;
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
  if (!IsIntegralVector(theta_e)) {
    std::cerr << "NFORDER: theta is not in the order\n";
    throw TerminalException{1};
  }
#endif
  ord.theta = UniversalVectorConversion<Tint, T>(theta_e);
  for (int a = 0; a < d; a++) {
    ord.trace.push_back(ord.mult[a].trace());
  }
  {
    using TintF = typename NumberField<T>::Tint;
    std::vector<T> poly = UniversalStdVectorScalarConversion<T, TintF>(K.Phi);
    ord.n_real = UniversalScalarConversion<int, size_t>(real_roots_approximation(poly, T(1)).size());
  }
  MyMatrix<Tint> Q = ord.trace_norm_form();
  MyMatrix<T> Q_T = UniversalMatrixConversion<T, Tint>(Q);
  ord.trace_pos_def = IsPositiveDefinite(Q_T, os);
  if (ord.trace_definite()) {
    // the roots of unity: Tr(x conj(x)) = d, one of each pair x, -x
    CVPSolver<T, Tint> solver(Q_T, os);
    std::vector<MyVector<Tint>> l_root;
    for (auto &v : solver.fixed_norm_vectors(UniversalScalarConversion<T, int>(d))) {
      l_root.push_back(v);
      l_root.push_back(-v);
    }
    ord.roots_of_unity = l_root;
  } else if (ord.n_real > 0) {
    MyVector<Tint> one = ZeroVector<Tint>(d);
    one(0) = 1;
    ord.roots_of_unity = std::vector<MyVector<Tint>>{one, -one};
  }
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
  for (int a = 0; a < d; a++) {
    for (int b = 0; b < d; b++) {
      if (ord.mult[a] * ord.mult[b] != ord.mult[b] * ord.mult[a]) {
        std::cerr << "NFORDER: the order is not commutative\n";
        throw TerminalException{1};
      }
    }
  }
  if (!EAutIsInvolution(ord.conj, ord)) {
    std::cerr << "NFORDER: the conjugation is not an involution\n";
    throw TerminalException{1};
  }
  if (ord.roots_of_unity &&
      (ord.roots_of_unity->size() % 2 != 0 || ord.roots_of_unity->empty())) {
    std::cerr << "NFORDER: the roots of unity are not closed under -1\n";
    throw TerminalException{1};
  }
#endif
  return ord;
}

/*
  The order Z of Q = Q(theta), theta = 1 (the polynomial x - 1) with the
  identity: the Z-lattices are the lattices over it (OrderLattice.h).
 */
template <typename T, typename Tint>
NumberFieldOrder<T, Tint> NumberFieldOrderRationals(std::ostream &os) {
  PolyZ<typename NumberField<T>::Tint> Phi{-1, 1};
  ElemE<T> conj(1, T(1));
  return NumberFieldOrderOfField<T, Tint>(NumberFieldOfPolynomial<T>(Phi, conj),
                                          true, os);
}

/*
  The maximal order of a field given as input, or the reason why the input
  is not a field that NumberFieldOrderOfField handles, for the program to
  report:
  - Tr(x conj(y)) must be positive definite on Z[theta]. Then Q[x] / (Phi)
    is reduced (a nilpotent x has Tr(x conj(x)) = 0), and each of its
    factor fields is CM with the involution acting as the complex
    conjugation, or totally real with the identity. A field with a complex
    place and the identity, or a CM field with another involution, has an
    indefinite form. This is checked first, the order needing the form to
    be definite (the roots of unity are its vectors of norm d). With
    allow_complex_places (the quadratic lattices over a field with a
    complex place, the Hermitian spaces of GENUS_Isotropy over any field
    with an involution) an indefinite form is accepted, the
    irreducibility being then tested by IsIrreducibleOverQ
    (PrimeDecomposition.h); the roots of unity are then +-1 when E has a
    real place and are not computed otherwise.
  - Phi must be irreducible. In a field Tr(x conj(x)) >= d for every
    nonzero x of O_E (the arithmetic-geometric mean of the |sigma(x)|^2,
    with |N(x)| >= 1), while a product of fields has a nontrivial
    idempotent e in its maximal order, with Tr(e conj(e)) = Tr(e) < d.
 */
template <typename T, typename Tint>
std::optional<NumberFieldOrder<T, Tint>>
NumberFieldOrderOfInput(NumberField<T> const &K, std::ostream &os,
                        std::string &error, bool allow_complex_places = false) {
  int d = K.deg;
  MyMatrix<T> Q0(d, d);
  for (int i = 0; i < d; i++) {
    for (int j = 0; j < d; j++) {
      ElemE<T> x = EMul(EZetaPower(i, K), EApply(K.conj, EZetaPower(j, K), K), K);
      Q0(i, j) = EMulMatrix(x, K).trace();
    }
  }
  if (!IsPositiveDefinite(Q0, os)) {
    if (!allow_complex_places) {
      error = "Tr(x conj(x)) is not positive definite: the field is not CM "
              "with its complex conjugation or totally real with the "
              "identity, or the polynomial is not squarefree";
      return {};
    }
    if (!IsIrreducibleOverQ<T>(K.Phi)) {
      error = "the polynomial of theta is not irreducible";
      return {};
    }
    return NumberFieldOrderOfField<T, Tint>(K, true, os);
  }
  NumberFieldOrder<T, Tint> ord = NumberFieldOrderOfField<T, Tint>(K, true, os);
  MyMatrix<T> Q_T = UniversalMatrixConversion<T, Tint>(ord.trace_norm_form());
  CVPSolver<T, Tint> solver(Q_T, os);
  for (auto const &v : solver.at_most_norm_vectors(UniversalScalarConversion<T, int>(d - 1))) {
    if (!IsZeroVector(v)) {
      error = "the polynomial of theta is not irreducible";
      return {};
    }
  }
  return ord;
}

/*
  The trace form of E^m with the Hermitian form h = sum_k theta^k h_k (h_k
  on the powers of theta, k < d): B(a m + i, b m + j) = Tr(e_a h_ij
  conj(e_b)), over Q.
 */
template <typename T, typename Tint>
MyMatrix<T> NumberFieldOrderTraceForm(NumberFieldOrder<T, Tint> const &ord,
                                      int m,
                                      std::vector<MyMatrix<T>> const &h) {
  int d = ord.deg;
  // the entries h_ij on the basis e, and the multiplications by e_a and
  // conj(e_b) and the traces of the e_c in T
  MyMatrix<T> const &Binv = ord.basis_theta_inv;
  std::vector<MyMatrix<T>> l_Ma, l_Mcb;
  for (int a = 0; a < d; a++) {
    MyVector<Tint> ea = ZeroVector<Tint>(d);
    ea(a) = 1;
    l_Ma.push_back(UniversalMatrixConversion<T, Tint>(ord.mult[a]));
    l_Mcb.push_back(
        UniversalMatrixConversion<T, Tint>(ord.mult_matrix(EApply(ord.conj, ea, ord))));
  }
  std::vector<T> trace_T = UniversalStdVectorScalarConversion<T, Tint>(ord.trace);
  MyMatrix<T> B_T(d * m, d * m);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      MyVector<T> h_theta = ZeroVector<T>(d);
      for (int k = 0; k < UniversalScalarConversion<int, size_t>(h.size()); k++) {
        h_theta(k) = h[k](i, j);
      }
      MyVector<T> h_e = Binv.transpose() * h_theta;
      // Tr(e_a h conj(e_b)) = Tr(h conj(e_b) e_a), over Q
      for (int a = 0; a < d; a++) {
        MyVector<T> ah = l_Ma[a].transpose() * h_e;
        for (int b = 0; b < d; b++) {
          MyVector<T> prod = l_Mcb[b].transpose() * ah;
          T tr(0);
          for (int c = 0; c < d; c++) {
            tr += prod(c) * trace_T[c];
          }
          B_T(a * m + i, b * m + j) = tr;
        }
      }
    }
  }
  return B_T;
}

/*
  The reason why h cannot be the Hermitian form of
  NumberFieldOrderRealifiedRing (m < 1, more than d matrices h_k or one
  that is not m x m, a trace form that is not integral), for the programs
  to check their input before it; empty when it can.
 */
template <typename T, typename Tint>
std::optional<std::string>
NumberFieldOrderRealifiedRingError(NumberFieldOrder<T, Tint> const &ord, int m,
                                   std::vector<MyMatrix<T>> const &h) {
  if (m < 1) {
    return "the dimension m = " + std::to_string(m) + " is not positive";
  }
  if (UniversalScalarConversion<int, size_t>(h.size()) > ord.deg) {
    return "the form has " + std::to_string(h.size()) +
           " matrices h_k, more than the degree " + std::to_string(ord.deg);
  }
  for (auto const &hk : h) {
    if (hk.rows() != m || hk.cols() != m) {
      return "a matrix h_k of the form is not " + std::to_string(m) + " x " +
             std::to_string(m);
    }
  }
  if (!IsIntegralMatrix(NumberFieldOrderTraceForm(ord, m, h))) {
    return "the trace form of h is not integral";
  }
  return {};
}

/*
  The realified ring of E^m with the Hermitian form h = sum_k theta^k h_k
  (h_k on the powers of theta): B(a m + i, b m + j) = Tr(e_a h_ij
  conj(e_b)) (NumberFieldOrderTraceForm), which must be integral (the
  programs check it by NumberFieldOrderRealifiedRingError). W is the
  multiplication by theta, the units are the roots of unity; for d = 2, s
  and p are the trace and the norm of e_1, so that O_E = Z[e_1] is the
  ring of RealifiedRing.h. The
  multiplication M_x by x in O_E acts on E^m as M_x (x) I_m (the entry (a m
  + j, b m + j) is M_x(a, b), KroneckerWithIdentity).
 */
template <typename T, typename Tint>
RealifiedRing<T, Tint> NumberFieldOrderRealifiedRing(NumberFieldOrder<T, Tint> const &ord, int m,
                                            std::vector<MyMatrix<T>> const &h) {
  int d = ord.deg;
  RealifiedRing<T, Tint> ring;
  ring.d = d;
  ring.m = m;
  if (d == 2) {
    MyVector<Tint> e1 = ZeroVector<Tint>(2);
    e1(1) = 1;
    ring.s = ord.trace_of(e1);
    ring.p = ord.trace_of(EMul(e1, EApply(ord.conj, e1, ord), ord)) / Tint(2);
  }
  ring.W = KroneckerWithIdentity(ord.mult_matrix(ord.theta), m);
  for (int a = 0; a < d; a++) {
    ring.l_ring_basis.push_back(KroneckerWithIdentity(ord.mult[a], m));
  }
  ring.Conj = KroneckerWithIdentity(ord.conj.on_basis, m);
  // not computed for a totally complex field with the identity involution
  if (ord.roots_of_unity) {
    for (auto const &u : *ord.roots_of_unity) {
      ring.l_unit.push_back(KroneckerWithIdentity(ord.mult_matrix(u), m));
    }
  }
#ifdef SANITY_CHECK_NUMBER_FIELD_ORDER
  std::optional<std::string> error =
      NumberFieldOrderRealifiedRingError(ord, m, h);
  if (error) {
    std::cerr << "NFORDER: NumberFieldOrderRealifiedRing: " << *error << "\n";
    throw TerminalException{1};
  }
#endif
  ring.B =
      UniversalMatrixConversion<Tint, T>(NumberFieldOrderTraceForm(ord, m, h));
  return ring;
}

// clang-format off
#endif  // SRC_GENERA_NUMBERFIELDORDER_H_
// clang-format on
