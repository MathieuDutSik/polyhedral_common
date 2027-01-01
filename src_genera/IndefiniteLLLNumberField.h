// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_INDEFINITELLLNUMBERFIELD_H_
#define SRC_GENERA_INDEFINITELLLNUMBERFIELD_H_

// clang-format off
#include "NumberFieldOrder.h"
#include "NumberFieldSquareRoot.h"
#include "QuadraticIsotropy.h"
#include "FieldGram.h"
#include "ExceptionsFunc.h"
#include "Shvec_exact.h"
#include "MAT_MatrixInt.h"
#include "Basic_random.h"
#include <random>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <optional>
#include <string>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_INDEFINITE_LLL_NUMBER_FIELD
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_INDEFINITE_LLL_NUMBER_FIELD
#endif

/*
  The indefinite LLL of D. Simon (src_isotropy/Indefinite_LLL.h) over the
  ring of integers O_K of a number field, on the free module O_K^n (or a
  pseudo-basis of it) with a nondegenerate symmetric form G over K (not
  necessarily definite). An
  experiment: no such algorithm is known in the literature (C. Fieker,
  D. Stehle, Short bases of lattices over number fields, ANTS-IX (2010),
  reduce O_K-modules through the Z-lattice of rank nd instead).

  The Gram-Schmidt orthogonalization is over K, from the Gram matrix: the
  values r_i = q(b*_i) and the coefficients mu_ij in K. A zero r_i (the
  first one) gives the isotropic vector b*_i, as over Q. The size reduction
  subtracts from b_i an element r of O_K close to mu_ij times b_j. The
  exchange of b_{k-1} and b_k is done when

      |N(r_k + mu_{k,k-1}^2 r_{k-1})| < c |N(r_{k-1})|,

  N the norm of K / Q: the new r_{k-1} is the left-hand side, so the norm
  of the leading minor d_{k-1} of the Gram matrix is multiplied by less
  than c and the others are unchanged. The form being first scaled by an
  integer so that its entries are in O_K, the d_i are in O_K, of norm at
  least 1 in absolute value: the algorithm ends, for any K.

  What is not carried over from Q is the quality of the output. Over Q the
  size reduction gives |mu| <= 1/2, so the exchange condition fails only
  when |r_k| >= (c - 1/4) |r_{k-1}|, and |r_1| is bounded by the
  determinant. Over K the bound needs |sigma(mu - r)| small at every
  archimedean place sigma: for an imaginary quadratic field, |N(mu - r)|
  < 1 for every mu (norm-Euclidean), which fails for Q(sqrt(-5)); with
  several places, the units let |sigma(r_k)| / |sigma(r_{k-1})| differ
  from place to place, which no norm condition controls. The result
  records the largest |N(mu - r)| left by the size reduction
  (max_residual_norm) to measure the first point.

  The remedies, each an option of KIndefiniteLLLOptions:
  - the balancing of the b_i by units of small size (the second point);
  - the generalized exchange with a multiplier y (the first point for the
    rings of class number 1 that are not Euclidean): the runs that fail
    without it end on bases far from reduced, where every exchange that
    would reduce needs a direction x b_{k-1} + y b_k with y != 1;
  - the pseudo-bases (the first point when the class group is not
    trivial): the direction needed has (x, y) not principal.
  Measured by GENUS_Isotropy quadratic_vector on the forms H + <a_3, ...>
  (a_i in {+-1, +-2, +-3}) in random bases of GL_n(O_K), 96 per field
  (dimensions 3 to 6), the zero is found in one run
    Q 95, Q(i) 96, Q(sqrt(-5)) 78 -> 96, Q(sqrt(-6)) 79 -> 94,
    Q(sqrt(-19)) 84 -> 92, Q(sqrt(3)) 69 -> 96, Q(sqrt(10)) 79 -> 94,
    the cubic x^3 - x - 1 74 -> 85
  (closest rounding alone -> all the remedies), and in all the 1344 cases
  with at most 8 runs in random bases (KIndefiniteLLLRestarts), 1.0 to
  1.2 runs on average. As over Q, no run is certain to succeed: the
  measure is the success probability.
 */

// How the coefficient mu in K is rounded to an element of O_K.
enum class KRounding {
  // the coordinates on the integral basis e of O_K, rounded
  Coordinates,
  // then steps of +-e_a as long as |N(mu - r)| decreases
  NormGreedy,
  // the closest element of O_K (CVPSolver) for the form of KRoundingForm
  Closest
};

/*
  The constant c of the exchange condition, on the norms: any c < 1 makes
  the algorithm end; 3/4 is the classical value of LLL, (7/8 on |.| in
  Indefinite_LLL.h over Q), taken here on |N| for a first experiment.
 */
inline constexpr int K_INDEFINITE_LLL_C_NUM = 3;
inline constexpr int K_INDEFINITE_LLL_C_DEN = 4;

// A fractional ideal: the Z-basis of its rows, on the integral basis e.
template <typename T> using KFracIdeal = MyMatrix<T>;

template <typename T> struct KIndefiniteLLLResult {
  // the reduced Gram matrix and the basis (rows, on the input basis)
  FieldGram<T> Gred;
  FieldGram<T> B;
  // an isotropic vector met by the Gram-Schmidt process (on the input basis)
  std::optional<std::vector<ElemE<T>>> isotropic;
  size_t n_swap;
  // the generalized exchanges (with a multiplier y)
  size_t n_generalized_swap;
  // the coefficient ideals a_i of the end that are not O_K (pseudo-basis)
  size_t n_nontrivial_ideal;
  size_t n_size_reduction;
  // the largest |N(mu - r)| left by the size reductions
  T max_residual_norm;
  // the coefficient ideals a_i of the rows of B (the module is the sum of
  // the a_i b_i)
  std::vector<KFracIdeal<T>> ideals = {};
};

/*
  The units balancing the b_i: with several archimedean places the norm
  conditions above do not see how |sigma(r_i)| is spread over the places,
  and b_i -> u b_i (u a unit) changes r_i into u^2 r_i and the mu_ij into
  u mu_ij, so that their rounding differs. The size of x is measured by
  F(x) = ||M_x||_F^2, the squared Frobenius norm of the multiplication
  matrix of x on the integral basis e: a positive definite quadratic form
  on K (x R), within factors depending on K of T2(x) = sum |sigma(x)|^2, and
  exact for any field, complex places included (T2 is only rational for a
  totally real or CM field). b_i is multiplied by the units u of the list
  as long as F(r_i) decreases (r_i u^2 has a fixed norm). The units are
  those of small F: a subgroup of finite index is enough to balance.
 */
template <typename T> struct KIndefiniteLLLOptions {
  KRounding rounding;
  // the units (with their inverses); empty: no balancing
  std::vector<ElemE<T>> units;
  // the multipliers y of the generalized exchange (KSmallMultipliers);
  // empty: only the exchange of b_{k-1} and b_k
  std::vector<ElemE<T>> multipliers;
  // a pseudo-basis (KFracIdeal): the generalized exchange then takes any
  // direction x b_{k-1} + y b_k, not only those with x, y coprime
  bool pseudo_basis = false;
};

/*
  The pseudo-bases. The lattice is L = a_1 b_1 + ... + a_n b_n, the a_i
  fractional ideals of K (all O_K at the start). The size of b_i is
  measured by N_i = |N(r_i)| N(a_i)^2, invariant under b_i -> l b_i,
  a_i -> l^-1 a_i, and the leading minors d_i normalized in the same way
  are norms of integral ideals (the Gram matrix being integral on L), so
  they are positive integers and the termination argument holds.
  - The size reduction b_i <- b_i - r b_j needs r in a_j a_i^-1, the
    rounding is done in that ideal.
  - The exchange at k: for w = x b_{k-1} + y b_k (x, y in O_K, y != 0),
    the coefficient ideal of w in L is c_w = a_{k-1} x^-1 cap a_k y^-1, and
    the block is c_w w + a_{k-1} a_k c_w^-1 z for z = v b_{k-1} + u b_k,
    u in c_w a_{k-1}^-1, v in c_w a_k^-1, x u - y v = 1 (the pseudo-bases
    of a module, H. Cohen, Advanced topics in computational number theory,
    chapter 1). w is taken when |N(q*(w))| N(c_w)^2 < c N_{k-1}, the
    projection q* being r_{k-1} (x + y mu)^2 + r_k y^2.
  - Then each new pair is rescaled by a short element g of a_i:
    a_i <- a_i g^-1 and b_i <- g b_i, so that a_i contains O_K with a small
    index, and is O_K when the class of a_i is trivial and g generates it.
  A fractional ideal is a KFracIdeal.
 */


/*
  The generalized exchange, for the rings that are not Euclidean. When
  the exchange condition fails at k, the rounding of mu = mu_{k,k-1} may be
  the reason: if K is not norm-Euclidean, |N(mu - r)| >= 1 for some mu and
  all r in O_K (the residues of the non-Euclidean fields are all >= 1 in
  the failed runs of the experiments). By the criterion of Dedekind-Hasse,
  O_K is principal iff for every mu in K \ O_K there are y, x in O_K with
  0 < |N(y mu + x)| < 1: a multiplier y is needed. In the projection of
  (b_{k-1}, b_k), q(x b_{k-1} + y b_k) = r_{k-1} (x + y mu)^2 + r_k y^2, and
  the pair is replaced by
    b'_{k-1} = x b_{k-1} + y b_k,   b'_k = v b_{k-1} + u b_k,
  with x u - y v = 1 (so the change is unimodular), when x, y are coprime
  and |N(r_{k-1} (x + y mu)^2 + r_k y^2)| < c |N(r_{k-1})|: d_{k-1} is
  divided by more than 1 / c in norm and the other d_i are unchanged, so
  the termination argument still holds. The y are the
  K_INDEFINITE_LLL_N_MULTIPLIER elements of least F (KShortElements), x
  being the rounding of -y mu. When (x, y) is not O_K (its class is not
  trivial), no unimodular change has b'_{k-1} as first vector: that is
  where the pseudo-bases of Fieker-Stehle would be needed.
 */
/*
  The number of multipliers: 32 contains 2, sqrt(-5) and 1 + sqrt(-5) for
  Q(sqrt(-5)) (F = 8, 26, 28; the generators of the ideals of norm 2 and 3
  are needed there), and is the cost of one generalized exchange in
  candidates tried.
 */
inline constexpr size_t K_INDEFINITE_LLL_N_MULTIPLIER = 32;

/*
  The search of the short elements (KShortElements) lists the x of O_K
  with F(x) <= B for B = F(1), 2 F(1), 4 F(1), ... and stops after the
  first listing of more than this number of elements up to sign: the
  units of the real quadratic fields of the tests are found before (F(eps)
  = 7, 15, 3, 119 for 1 + sqrt(2), 2 + sqrt(3), (1 + sqrt(5)) / 2,
  3 + sqrt(10)), and a doubling multiplies the count by about 2^(d/2), so
  that the listing stays below 2^(d/2) times this bound (the fixed bounds
  64 [K : Q]^2 tried first listed millions of elements for Q(zeta_7)).
 */
inline constexpr size_t K_INDEFINITE_LLL_MAX_SHORT_ELEMENTS = 4096;

/*
  The unit search ends when it has twice the unit rank in units of
  infinite order up to sign (with their inverses), enough for the
  balancing to act on every direction of the unit lattice.
 */
inline constexpr int K_INDEFINITE_LLL_UNITS_PER_RANK = 2;

// The Gram matrix of F(x) = ||M_x||_F^2 on the basis e: Tr(M_a^T M_b).
template <typename T, typename Tint>
MyMatrix<T> KFrobeniusForm(NumberFieldOrder<T, Tint> const &ord) {
  int d = ord.deg;
  MyMatrix<T> Q(d, d);
  for (int a = 0; a < d; a++) {
    for (int b = 0; b < d; b++) {
      MyMatrix<Tint> P = ord.mult[a].transpose() * ord.mult[b];
      Q(a, b) = UniversalScalarConversion<T, Tint>(P.trace());
    }
  }
  return Q;
}

template <typename T> T KAbsNorm(ElemE<T> const &x, NumberField<T> const &K) {
  return T_abs(DeterminantMat(EMulMatrix(x, K)));
}

/*
  The short elements of O_K for F, one of each pair +-x, by increasing F:
  the listings for B = F(1) 2^j until enough(list) holds or the list has
  more than K_INDEFINITE_LLL_MAX_SHORT_ELEMENTS elements.
 */
template <typename T, typename Tint, typename Fenough>
std::vector<MyVector<Tint>>
KShortElements(NumberFieldOrder<T, Tint> const &ord, Fenough enough,
               std::ostream &os) {
  MyMatrix<T> QF = KFrobeniusForm(ord);
  CVPSolver<T, Tint> solver(QF, os);
  // F(1), the least value of F on O_K \ 0 being at least 1
  MyVector<T> one = ord.to_e(EOne(ord.field));
  T bound = one.dot(QF * one);
  while (true) {
    std::vector<MyVector<Tint>> l_vect;
    for (auto const &v : solver.at_most_norm_vectors(bound)) {
      if (IsZeroVector(v)) {
        continue;
      }
      // one of each pair +-v: the first nonzero coordinate positive (the
      // solver may list v, -v or both)
      int a = 0;
      while (v(a) == 0) {
        a++;
      }
      MyVector<Tint> w = (v(a) > 0) ? v : MyVector<Tint>(-v);
      if (std::find(l_vect.begin(), l_vect.end(), w) == l_vect.end()) {
        l_vect.push_back(w);
      }
    }
    if (enough(l_vect) || l_vect.size() > K_INDEFINITE_LLL_MAX_SHORT_ELEMENTS) {
      auto f_val = [&](MyVector<Tint> const &w) -> T {
        MyVector<T> wt = UniversalVectorConversion<T, Tint>(w);
        return wt.dot(QF * wt);
      };
      std::stable_sort(l_vect.begin(), l_vect.end(),
                       [&](MyVector<Tint> const &x, MyVector<Tint> const &y) {
                         return f_val(x) < f_val(y);
                       });
      return l_vect;
    }
    bound += bound;
  }
}

// Whether the unit u is a root of unity: u^m = 1 for an m with
// phi(m) <= [K : Q], so m <= 2 [K : Q]^2 (phi(m) >= sqrt(m / 2)).
template <typename T, typename Tint>
bool KIsRootOfUnity(NumberFieldOrder<T, Tint> const &ord, ElemE<T> const &u) {
  NumberField<T> const &K = ord.field;
  ElemE<T> pw = u;
  int m_max = 2 * ord.deg * ord.deg;
  for (int m = 1; m <= m_max; m++) {
    if (EIsZero(ESub(pw, EOne(K), K), K)) {
      return true;
    }
    pw = EMul(pw, u, K);
  }
  return false;
}

// Units of infinite order of O_K of small F, up to sign, with their
// inverses (empty when the unit rank is 0).
template <typename T, typename Tint>
std::vector<ElemE<T>> KSmallUnits(NumberFieldOrder<T, Tint> const &ord,
                                  std::ostream &os) {
  NumberField<T> const &K = ord.field;
  std::vector<ElemE<T>> res;
  int rank = ord.n_real + (ord.deg - ord.n_real) / 2 - 1;
  if (rank == 0) {
    return res;
  }
  auto units_of = [&](std::vector<MyVector<Tint>> const &l_vect)
      -> std::vector<ElemE<T>> {
    std::vector<ElemE<T>> l_unit;
    for (auto const &v : l_vect) {
      ElemE<T> x = ord.to_theta(UniversalVectorConversion<T, Tint>(v));
      if (KAbsNorm(x, K) != 1 || KIsRootOfUnity(ord, x)) {
        continue;
      }
      // x and x^-1 (the sign does not matter, the b_i being multiplied by
      // u and r_i by u^2)
      for (auto const &y : {x, EInv(x, K)}) {
        bool present = false;
        for (auto const &z : l_unit) {
          present |= EIsZero(ESub(y, z, K), K) || EIsZero(EAdd(y, z, K), K);
        }
        if (!present) {
          l_unit.push_back(y);
        }
      }
    }
    return l_unit;
  };
  size_t target = UniversalScalarConversion<size_t, int>(
      2 * K_INDEFINITE_LLL_UNITS_PER_RANK * rank);
  auto enough = [&](std::vector<MyVector<Tint>> const &l_vect) -> bool {
    return units_of(l_vect).size() >= target;
  };
  return units_of(KShortElements(ord, enough, os));
}

/*
  The positive definite form of the closest rounding: |N(x)| itself for an
  imaginary quadratic field (where it is T2 / 2, the measure of the
  analysis), F(x) = ||M_x||_F^2 otherwise.
 */
template <typename T, typename Tint>
MyMatrix<T> KRoundingForm(NumberFieldOrder<T, Tint> const &ord,
                          std::ostream &os) {
  if (ord.deg == 2) {
    MyMatrix<T> QN(2, 2);
    auto norm_of = [&](MyVector<T> const &v) -> T {
      return DeterminantMat(EMulMatrix(ord.to_theta(v), ord.field));
    };
    MyVector<T> e0 = ZeroVector<T>(2), e1 = ZeroVector<T>(2);
    e0(0) = 1;
    e1(1) = 1;
    QN(0, 0) = norm_of(e0);
    QN(1, 1) = norm_of(e1);
    QN(0, 1) = (norm_of(MyVector<T>(e0 + e1)) - QN(0, 0) - QN(1, 1)) / 2;
    QN(1, 0) = QN(0, 1);
    if (IsPositiveDefinite(QN, os)) {
      return QN;
    }
  }
  return KFrobeniusForm(ord);
}

// The multipliers y of the generalized exchange: the
// K_INDEFINITE_LLL_N_MULTIPLIER nonzero elements of least F, up to sign.
template <typename T, typename Tint>
std::vector<ElemE<T>> KSmallMultipliers(NumberFieldOrder<T, Tint> const &ord,
                                        std::ostream &os) {
  auto enough = [&](std::vector<MyVector<Tint>> const &l_vect) -> bool {
    return l_vect.size() >= K_INDEFINITE_LLL_N_MULTIPLIER;
  };
  std::vector<ElemE<T>> res;
  for (auto const &w : KShortElements(ord, enough, os)) {
    if (res.size() == K_INDEFINITE_LLL_N_MULTIPLIER) {
      break;
    }
    res.push_back(ord.to_theta(UniversalVectorConversion<T, Tint>(w)));
  }
  return res;
}

/*
  For x, y in K and the fractional ideals A, B, elements u of A and v of B
  with x u - y v = 1, when x A + y B = O_K (the integral solution of the
  system on the coordinates, scaled by the denominators). A = B = O_K is
  the Bezout identity of coprime x, y.
 */
template <typename T> struct KBezout {
  ElemE<T> u;
  ElemE<T> v;
};

template <typename T, typename Tint>
std::optional<KBezout<T>> KBezoutInIdeals(NumberFieldOrder<T, Tint> const &ord,
                                          ElemE<T> const &x,
                                          KFracIdeal<T> const &A,
                                          ElemE<T> const &y,
                                          KFracIdeal<T> const &B) {
  NumberField<T> const &K = ord.field;
  int d = ord.deg;
  MyMatrix<T> M(2 * d, d);
  auto set_rows = [&](ElemE<T> const &z, KFracIdeal<T> const &I, int shift) {
    for (int a = 0; a < d; a++) {
      ElemE<T> g = ord.to_theta(MyVector<T>(GetMatrixRow(I, a)));
      MyVector<T> c = ord.to_e(EMul(z, g, K));
      for (int t = 0; t < d; t++) {
        M(shift + a, t) = c(t);
      }
    }
  };
  set_rows(x, A, 0);
  set_rows(y, B, d);
  Tint den(1);
  for (int i = 0; i < 2 * d; i++) {
    for (int t = 0; t < d; t++) {
      den = LCMpair(den, UniversalScalarConversion<Tint, T>(GetDenominator(M(i, t))));
    }
  }
  T den_T = UniversalScalarConversion<T, Tint>(den);
  MyMatrix<Tint> M_int = UniversalMatrixConversion<Tint, T>(MyMatrix<T>(den_T * M));
  MyVector<Tint> one = UniversalVectorConversion<Tint, T>(
      MyVector<T>(den_T * ord.to_e(EOne(K))));
  std::optional<MyVector<Tint>> opt = SolutionIntMat(M_int, one);
  if (!opt) {
    return {};
  }
  MyVector<T> s1(d), s2(d);
  for (int a = 0; a < d; a++) {
    s1(a) = UniversalScalarConversion<T, Tint>((*opt)(a));
    s2(a) = UniversalScalarConversion<T, Tint>((*opt)(d + a));
  }
  // x u + y w = 1 with u = s1 A, w = s2 B, and v = -w
  ElemE<T> u = ord.to_theta(MyVector<T>(A.transpose() * s1));
  ElemE<T> w = ord.to_theta(MyVector<T>(B.transpose() * s2));
  return KBezout<T>{u, ENeg(w, K)};
}

template <typename T, typename Tint>
KFracIdeal<T> KFracIdealOfElement(NumberFieldOrder<T, Tint> const &ord,
                                  ElemE<T> const &x) {
  int d = ord.deg;
  KFracIdeal<T> R(d, d);
  for (int a = 0; a < d; a++) {
    MyVector<T> ea = ZeroVector<T>(d);
    ea(a) = 1;
    MyVector<T> v = ord.to_e(EMul(x, ord.to_theta(ea), ord.field));
    for (int t = 0; t < d; t++) {
      R(a, t) = v(t);
    }
  }
  return R;
}

template <typename T, typename Tint>
KFracIdeal<T> KFracIdealProduct(NumberFieldOrder<T, Tint> const &ord,
                                KFracIdeal<T> const &A, KFracIdeal<T> const &B) {
  int d = ord.deg;
  MyMatrix<T> Gen(A.rows() * B.rows(), d);
  for (int i = 0; i < A.rows(); i++) {
    ElemE<T> ai = ord.to_theta(MyVector<T>(GetMatrixRow(A, i)));
    for (int j = 0; j < B.rows(); j++) {
      ElemE<T> bj = ord.to_theta(MyVector<T>(GetMatrixRow(B, j)));
      MyVector<T> v = ord.to_e(EMul(ai, bj, ord.field));
      for (int t = 0; t < d; t++) {
        Gen(i * B.rows() + j, t) = v(t);
      }
    }
  }
  return GetZbasis(Gen);
}

template <typename T>
KFracIdeal<T> KFracIdealSum(KFracIdeal<T> const &A, KFracIdeal<T> const &B) {
  return GetZbasis(Concatenate(A, B));
}

/*
  The inverse A^-1 = (A O^#)^#, # being the dual for the trace form
  (O^# = D^-1, and the dual of an ideal I is D^-1 I^-1): a basis R has the
  dual (Q_Tr R^T)^-1, of rows the dual basis.
 */
template <typename T, typename Tint>
KFracIdeal<T> KFracIdealInverse(NumberFieldOrder<T, Tint> const &ord,
                                KFracIdeal<T> const &A) {
  int d = ord.deg;
  MyMatrix<T> QTr(d, d);
  for (int a = 0; a < d; a++) {
    for (int b = 0; b < d; b++) {
      MyMatrix<Tint> P = ord.mult[a] * ord.mult[b];
      QTr(a, b) = UniversalScalarConversion<T, Tint>(P.trace());
    }
  }
  auto dual = [&](MyMatrix<T> const &R) -> MyMatrix<T> {
    return Inverse(MyMatrix<T>(QTr * R.transpose()));
  };
  MyMatrix<T> Odual = Inverse(QTr);
  KFracIdeal<T> Ainv = dual(KFracIdealProduct(ord, A, Odual));
#ifdef SANITY_CHECK_INDEFINITE_LLL_NUMBER_FIELD
  if (!KFracIdealIsOrder(KFracIdealProduct(ord, A, Ainv))) {
    std::cerr << "KLLL: KFracIdealInverse, A A^-1 is not O_K\n";
    throw TerminalException{1};
  }
#endif
  return Ainv;
}

template <typename T, typename Tint>
KFracIdeal<T> KFracIdealIntersection(NumberFieldOrder<T, Tint> const &ord,
                                     KFracIdeal<T> const &A,
                                     KFracIdeal<T> const &B) {
  return KFracIdealInverse(
      ord, KFracIdealSum(KFracIdealInverse(ord, A), KFracIdealInverse(ord, B)));
}

template <typename T> T KFracIdealNorm(KFracIdeal<T> const &A) {
  return T_abs(DeterminantMat(A));
}

template <typename T> bool KFracIdealIsOrder(KFracIdeal<T> const &A) {
  return KFracIdealNorm(A) == 1 && IsIntegralMatrix(Inverse(A));
}

// The rounding of the coefficients mu in K to elements r of O_K.
template <typename T, typename Tint> struct KRounder {
  std::reference_wrapper<NumberFieldOrder<T, Tint> const> ord;
  KRounding rounding;
  std::optional<CVPSolver<T, Tint>> solver;
  KRounder(NumberFieldOrder<T, Tint> const &ord_, KRounding rounding_,
           std::ostream &os)
      : ord(ord_), rounding(rounding_) {
    if (rounding == KRounding::Closest) {
      solver.emplace(KRoundingForm(ord_, os), os);
    }
  }
  // An element r of O_K close to mu (on the powers of theta).
  ElemE<T> round(ElemE<T> const &mu) const {
    NumberFieldOrder<T, Tint> const &o = ord.get();
    NumberField<T> const &K = o.field;
    int d = o.deg;
    MyVector<T> c = o.to_e(mu);
    if (solver) {
      resultCVP<T, Tint> cvp = solver->nearest_vectors(c);
      return o.to_theta(UniversalVectorConversion<T, Tint>(
          MyVector<Tint>(GetMatrixRow(cvp.ListVect, 0))));
    }
    MyVector<T> r(d);
    for (int a = 0; a < d; a++) {
      r(a) = UniversalScalarConversion<T, Tint>(
          UniversalNearestScalarInteger<Tint, T>(c(a)));
    }
    if (rounding == KRounding::NormGreedy) {
      auto residual = [&](MyVector<T> const &v) -> T {
        return KAbsNorm(ESub(mu, o.to_theta(v), K), K);
      };
      // each step decreases |N(mu - r)|, a rational of bounded denominator
      T best = residual(r);
      bool improved = true;
      while (improved && best > 0) {
        improved = false;
        for (int a = 0; a < d && !improved; a++) {
          for (int s : {1, -1}) {
            MyVector<T> v = r;
            v(a) += s;
            T val = residual(v);
            if (val < best) {
              best = val;
              r = v;
              improved = true;
              break;
            }
          }
        }
      }
    }
    return o.to_theta(r);
  }
};

/*
  The Gram-Schmidt values r_i and coefficients mu_ij of the Gram matrix G,
  and the first i with r_i = 0 if any (n otherwise), with the coefficients
  on the b_j of the isotropic b*_i. star holds the coefficients on the b_j
  of the b*_i before i_zero: an orthogonal basis, of form <r_0, ..., r_{n-1}>
  when i_zero = n.
 */
template <typename T> struct KGramSchmidt {
  std::vector<ElemE<T>> r;
  FieldGram<T> mu;
  size_t i_zero;
  std::vector<ElemE<T>> isotropic_coeff;
  std::vector<std::vector<ElemE<T>>> star;
};

template <typename T>
KGramSchmidt<T> KGramSchmidtOfGram(FieldGram<T> const &G,
                                   NumberField<T> const &K) {
  size_t n = G.n;
  KGramSchmidt<T> res{{}, FieldGram<T>(n, K), n, {}, {}};
  // the coefficients of the b*_i on the b_j
  std::vector<std::vector<ElemE<T>>> &C = res.star;
  for (size_t i = 0; i < n; i++) {
    std::vector<ElemE<T>> Ci(n, EZero(K));
    Ci[i] = EOne(K);
    for (size_t j = 0; j < i; j++) {
      ElemE<T> s = G(i, j);
      for (size_t l = 0; l < j; l++) {
        s = ESub(s, EMul(EMul(res.mu(j, l), res.mu(i, l), K), res.r[l], K), K);
      }
      res.mu(i, j) = EMul(s, EInv(res.r[j], K), K);
      for (size_t t = 0; t < n; t++) {
        Ci[t] = ESub(Ci[t], EMul(res.mu(i, j), C[j][t], K), K);
      }
    }
    ElemE<T> ri = G(i, i);
    for (size_t l = 0; l < i; l++) {
      ri = ESub(ri, EMul(EMul(res.mu(i, l), res.mu(i, l), K), res.r[l], K), K);
    }
    if (EIsZero(ri, K)) {
      res.i_zero = i;
      res.isotropic_coeff = Ci;
      return res;
    }
    res.r.push_back(ri);
    C.push_back(Ci);
  }
  return res;
}

// The integer m such that m G has its entries in O_K.
template <typename T, typename Tint>
T KIntegralScale(NumberFieldOrder<T, Tint> const &ord, FieldGram<T> const &G) {
  Tint m(1);
  for (auto const &x : G.entries) {
    MyVector<T> c = ord.to_e(x);
    for (int a = 0; a < ord.deg; a++) {
      m = LCMpair(m, UniversalScalarConversion<Tint, T>(GetDenominator(c(a))));
    }
  }
  return UniversalScalarConversion<T, Tint>(m);
}

/*
  The integer m such that m a_i a_j G_ij is in O_K for all i, j: the form
  m G is integral on the module of the a_i b_i (a_i = O_K for an empty
  list).
 */
template <typename T, typename Tint>
T KIntegralScaleIdeals(NumberFieldOrder<T, Tint> const &ord,
                       FieldGram<T> const &G,
                       std::vector<KFracIdeal<T>> const &ideals) {
  if (ideals.empty()) {
    return KIntegralScale(ord, G);
  }
  Tint m(1);
  size_t n = G.n;
  for (size_t i = 0; i < n; i++) {
    for (size_t j = i; j < n; j++) {
      if (EIsZero(G(i, j), ord.field)) {
        continue;
      }
      KFracIdeal<T> A = KFracIdealProduct(
          ord, KFracIdealProduct(ord, ideals[i], ideals[j]),
          KFracIdealOfElement(ord, G(i, j)));
      for (int r = 0; r < A.rows(); r++) {
        for (int a = 0; a < A.cols(); a++) {
          m = LCMpair(m, UniversalScalarConversion<Tint, T>(GetDenominator(A(r, a))));
        }
      }
    }
  }
  return UniversalScalarConversion<T, Tint>(m);
}

// The element of the ideal J closest to mu for the form QR (on e).
template <typename T, typename Tint>
ElemE<T> KRoundInIdeal(NumberFieldOrder<T, Tint> const &ord,
                       KFracIdeal<T> const &J, MyMatrix<T> const &QR,
                       ElemE<T> const &mu, std::ostream &os) {
  MyMatrix<T> GJ = J * QR * J.transpose();
  CVPSolver<T, Tint> solver(GJ, os);
  MyVector<T> target = Inverse(J).transpose() * ord.to_e(mu);
  resultCVP<T, Tint> cvp = solver.nearest_vectors(target);
  MyVector<T> z = UniversalVectorConversion<T, Tint>(
      MyVector<Tint>(GetMatrixRow(cvp.ListVect, 0)));
  return ord.to_theta(MyVector<T>(J.transpose() * z));
}

// A shortest nonzero element of the ideal J for the form QR.
template <typename T, typename Tint>
ElemE<T> KShortInIdeal(NumberFieldOrder<T, Tint> const &ord,
                       KFracIdeal<T> const &J, MyMatrix<T> const &QR,
                       std::ostream &os) {
  MyMatrix<T> GJ = J * QR * J.transpose();
  CVPSolver<T, Tint> solver(GJ, os);
  Tshortest<T, Tint> sh = solver.shortest_vectors();
  MyVector<T> z = UniversalVectorConversion<T, Tint>(
      MyVector<Tint>(GetMatrixRow(sh.SHV, 0)));
  return ord.to_theta(MyVector<T>(J.transpose() * z));
}

/*
  The indefinite LLL on the module a_1 b_1 + ... + a_n b_n of Gram matrix
  G_in on the b_i, ideals_in the a_i (empty: O_K^n). The result B is on
  the b_i.
 */
template <typename T, typename Tint>
KIndefiniteLLLResult<T> KIndefiniteLLL(NumberFieldOrder<T, Tint> const &ord,
                                       FieldGram<T> const &G_in,
                                       std::vector<KFracIdeal<T>> const &ideals_in,
                                       KIndefiniteLLLOptions<T> const &opt) {
  KRounder<T, Tint> rounder(ord, opt.rounding, std::cerr);
  NumberField<T> const &K = ord.field;
  size_t n = G_in.n;
  T m = KIntegralScaleIdeals(ord, G_in, ideals_in);
  FieldGram<T> G = G_in;
  for (auto &x : G.entries) {
    x = EScale(m, x, K);
  }
  FieldGram<T> B(n, K);
  for (size_t i = 0; i < n; i++) {
    B(i, i) = EOne(K);
  }
  T c = T(K_INDEFINITE_LLL_C_NUM) / T(K_INDEFINITE_LLL_C_DEN);
  KIndefiniteLLLResult<T> res{{}, {}, {}, 0, 0, 0, 0, T(0)};
  int d = ord.deg;
  MyMatrix<T> QR = KRoundingForm(ord, std::cerr);
  // the coefficient ideals, their norms, whether they are O_K
  std::vector<KFracIdeal<T>> ideal(n, IdentityMat<T>(d));
  std::vector<T> ideal_norm(n, T(1));
  std::vector<bool> ideal_is_order(n, true);
  auto set_ideal = [&](size_t i, KFracIdeal<T> const &A) -> void {
    ideal[i] = A;
    ideal_norm[i] = KFracIdealNorm(A);
    ideal_is_order[i] = KFracIdealIsOrder(A);
  };
  for (size_t i = 0; i < ideals_in.size(); i++) {
    set_ideal(i, ideals_in[i]);
  }
  // a_i <- a_i g^-1, b_i <- g b_i for a short g of a_i
  auto normalize_ideal = [&](size_t i) -> void {
    if (ideal_is_order[i]) {
      return;
    }
    ElemE<T> g = KShortInIdeal(ord, ideal[i], QR, std::cerr);
    set_ideal(i, KFracIdealProduct(ord, ideal[i],
                                   KFracIdealOfElement(ord, EInv(g, K))));
    G.scale(i, g, K, false);
    for (size_t t = 0; t < n; t++) {
      B(i, t) = EMul(g, B(i, t), K);
    }
  };
#ifdef SANITY_CHECK_INDEFINITE_LLL_NUMBER_FIELD
  T inv_start = KAbsNorm(G.determinant(K), K);
  for (size_t i = 0; i < n; i++) {
    inv_start *= ideal_norm[i] * ideal_norm[i];
  }
#endif
  auto finish = [&]() -> KIndefiniteLLLResult<T> {
#ifdef SANITY_CHECK_INDEFINITE_LLL_NUMBER_FIELD
    // the lattice is unchanged: |N(det G)| prod N(a_i)^2 is invariant
    T inv_end = KAbsNorm(G.determinant(K), K);
    for (size_t i = 0; i < n; i++) {
      inv_end *= ideal_norm[i] * ideal_norm[i];
    }
    if (inv_end != inv_start) {
      std::cerr << "KLLL: the normalized determinant changed from "
                << inv_start << " to " << inv_end << "\n";
      throw TerminalException{1};
    }
#endif
    for (auto &x : G.entries) {
      x = EScale(T(1) / m, x, K);
    }
    res.Gred = G;
    res.B = B;
    res.ideals = ideal;
    for (size_t i = 0; i < n; i++) {
      if (!ideal_is_order[i]) {
        res.n_nontrivial_ideal++;
      }
    }
#ifdef DEBUG_INDEFINITE_LLL_NUMBER_FIELD
    KGramSchmidt<T> gs_end = KGramSchmidtOfGram(G, K);
    std::cerr << "KLLL: end, n_swap=" << res.n_swap << " G=";
    for (size_t i = 0; i < n; i++) {
      for (size_t j = 0; j < n; j++) {
        std::cerr << " [";
        for (auto const &x : G(i, j).c) {
          std::cerr << " " << x;
        }
        std::cerr << " ]";
      }
      std::cerr << " |";
    }
    std::cerr << " N(r_i)=";
    for (size_t i = 0; i < gs_end.r.size() && i < gs_end.i_zero; i++) {
      std::cerr << " " << KAbsNorm(gs_end.r[i], K);
    }
    std::cerr << "\n";
#endif
    return res;
  };
  // b_i <- b_i - r b_j
  auto sub_row = [&](size_t i, size_t j, ElemE<T> const &r) -> void {
    G.add_multiple(i, j, ENeg(r, K), K, false);
    for (size_t t = 0; t < n; t++) {
      B(i, t) = ESub(B(i, t), EMul(r, B(j, t), K), K);
    }
  };
  if (n < 2) {
    return finish();
  }
  MyMatrix<T> QF = KFrobeniusForm(ord);
  auto size_f = [&](ElemE<T> const &x) -> T {
    MyVector<T> v = ord.to_e(x);
    return v.dot(QF * v);
  };
  // b_i <- u b_i for the units u decreasing F(r_i); whether one was
  // applied
  auto balance = [&](KGramSchmidt<T> const &gs) -> bool {
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
      ElemE<T> ri = gs.r[i];
      T best = size_f(ri);
      bool improved = true;
      while (improved) {
        improved = false;
        for (auto const &u : opt.units) {
          ElemE<T> u2 = EMul(u, u, K);
          T val = size_f(EMul(u2, ri, K));
          if (val < best) {
            best = val;
            ri = EMul(u2, ri, K);
            G.scale(i, u, K, false);
            for (size_t t = 0; t < n; t++) {
              B(i, t) = EMul(u, B(i, t), K);
            }
            improved = true;
            changed = true;
            break;
          }
        }
      }
    }
    return changed;
  };
  // (b_{k-1}, b_k) <- (x b_{k-1} + y b_k, v b_{k-1} + u b_k)
  auto apply_block = [&](size_t k, ElemE<T> const &x, ElemE<T> const &y,
                         ElemE<T> const &v, ElemE<T> const &u) -> void {
    auto comb = [&](ElemE<T> const &p, ElemE<T> const &a, ElemE<T> const &q,
                    ElemE<T> const &b) -> ElemE<T> {
      return EAdd(EMul(p, a, K), EMul(q, b, K), K);
    };
    for (size_t t = 0; t < n; t++) {
      ElemE<T> g0 = G(k - 1, t), g1 = G(k, t);
      G(k - 1, t) = comb(x, g0, y, g1);
      G(k, t) = comb(v, g0, u, g1);
      ElemE<T> b0 = B(k - 1, t), b1 = B(k, t);
      B(k - 1, t) = comb(x, b0, y, b1);
      B(k, t) = comb(v, b0, u, b1);
    }
    for (size_t t = 0; t < n; t++) {
      ElemE<T> g0 = G(t, k - 1), g1 = G(t, k);
      G(t, k - 1) = comb(x, g0, y, g1);
      G(t, k) = comb(v, g0, u, g1);
    }
  };
  // the generalized exchange at k (see K_INDEFINITE_LLL_MULTIPLIER_...):
  // the best y, whether one was applied
  auto generalized_exchange = [&](KGramSchmidt<T> const &gs, size_t k,
                                  T const &bound_k) -> bool {
    ElemE<T> const &mu = gs.mu(k, k - 1);
    struct Candidate {
      T norm;
      ElemE<T> x, y;
      KBezout<T> bez;
    };
    std::optional<Candidate> best;
    // the pseudo-basis case: the coefficient ideal of w and its norm
    struct PseudoCandidate {
      T norm;
      ElemE<T> x, y;
      KFracIdeal<T> c_w;
    };
    std::optional<PseudoCandidate> best_pseudo;
    for (auto const &y : opt.multipliers) {
      ElemE<T> ymu = EMul(y, mu, K);
      ElemE<T> x = ENeg(rounder.round(ymu), K);
      ElemE<T> s = EAdd(x, ymu, K);
      ElemE<T> val = EAdd(EMul(EMul(s, s, K), gs.r[k - 1], K),
                          EMul(EMul(y, y, K), gs.r[k], K), K);
      T nv = KAbsNorm(val, K);
      if (opt.pseudo_basis) {
        KFracIdeal<T> c_w = KFracIdealProduct(
            ord, ideal[k], KFracIdealOfElement(ord, EInv(y, K)));
        if (!EIsZero(x, K)) {
          c_w = KFracIdealIntersection(
              ord, c_w,
              KFracIdealProduct(ord, ideal[k - 1],
                                KFracIdealOfElement(ord, EInv(x, K))));
        }
        T nc = KFracIdealNorm(c_w);
        T nw = nv * nc * nc;
        if (nw < bound_k && (!best_pseudo || nw < best_pseudo->norm)) {
          best_pseudo = PseudoCandidate{nw, x, y, c_w};
        }
        continue;
      }
      if (nv >= bound_k || (best && nv >= best->norm)) {
        continue;
      }
      KFracIdeal<T> Id = IdentityMat<T>(ord.deg);
      std::optional<KBezout<T>> bez = KBezoutInIdeals(ord, x, Id, y, Id);
      if (bez) {
        best = Candidate{nv, x, y, *bez};
      }
    }
    if (best_pseudo) {
      // b'_k = v b_{k-1} + u b_k with u in c_w a_{k-1}^-1, v in c_w a_k^-1,
      // x u - y v = 1 (possible as c_w^-1 = x a_{k-1}^-1 + y a_k^-1), of
      // coefficient ideal a_{k-1} a_k c_w^-1: the same module
      ElemE<T> const &x = best_pseudo->x;
      ElemE<T> const &y = best_pseudo->y;
      KFracIdeal<T> const &c_w = best_pseudo->c_w;
      KFracIdeal<T> inv_prev = KFracIdealInverse(ord, ideal[k - 1]);
      KFracIdeal<T> inv_k = KFracIdealInverse(ord, ideal[k]);
      std::optional<KBezout<T>> bez =
          KBezoutInIdeals(ord, x, KFracIdealProduct(ord, c_w, inv_prev), y,
                          KFracIdealProduct(ord, c_w, inv_k));
#ifdef SANITY_CHECK_INDEFINITE_LLL_NUMBER_FIELD
      if (!bez) {
        std::cerr << "KLLL: no u, v with x u - y v = 1 in the ideals\n";
        throw TerminalException{1};
      }
#endif
      KFracIdeal<T> g = KFracIdealProduct(
          ord, KFracIdealProduct(ord, ideal[k - 1], ideal[k]),
          KFracIdealInverse(ord, c_w));
      apply_block(k, x, y, bez->v, bez->u);
      set_ideal(k - 1, c_w);
      set_ideal(k, g);
      normalize_ideal(k - 1);
      normalize_ideal(k);
      return true;
    }
    if (!best) {
      return false;
    }
    apply_block(k, best->x, best->y, best->bez.v, best->bez.u);
    return true;
  };
  size_t k = 1;
  while (true) {
    KGramSchmidt<T> gs = KGramSchmidtOfGram(G, K);
    if (gs.i_zero == n && !opt.units.empty() && balance(gs)) {
      gs = KGramSchmidtOfGram(G, K);
    }
    if (gs.i_zero < n) {
      std::vector<ElemE<T>> v(n, EZero(K));
      for (size_t j = 0; j < n; j++) {
        for (size_t t = 0; t < n; t++) {
          v[t] = EAdd(v[t], EMul(gs.isotropic_coeff[j], B(j, t), K), K);
        }
      }
      res.isotropic = v;
      return finish();
    }
    // the size reduction, as in Indefinite_LLL.h
    for (size_t ip1 = n; ip1 > 0; ip1--) {
      size_t i = ip1 - 1;
      for (size_t jp1 = i; jp1 > 0; jp1--) {
        size_t j = jp1 - 1;
        // r in a_j a_i^-1
        ElemE<T> r =
            (ideal_is_order[i] && ideal_is_order[j])
                ? rounder.round(gs.mu(i, j))
                : KRoundInIdeal(ord,
                                KFracIdealProduct(
                                    ord, ideal[j],
                                    KFracIdealInverse(ord, ideal[i])),
                                QR, gs.mu(i, j), std::cerr);
        if (!EIsZero(r, K)) {
          res.n_size_reduction++;
          sub_row(i, j, r);
          for (size_t l = 0; l < j; l++) {
            gs.mu(i, l) = ESub(gs.mu(i, l), EMul(r, gs.mu(j, l), K), K);
          }
          gs.mu(i, j) = ESub(gs.mu(i, j), r, K);
        }
        T resid = KAbsNorm(gs.mu(i, j), K);
        if (resid > res.max_residual_norm) {
          res.max_residual_norm = resid;
        }
      }
    }
    ElemE<T> const &mu = gs.mu(k, k - 1);
    ElemE<T> lhs = EAdd(gs.r[k], EMul(EMul(mu, mu, K), gs.r[k - 1], K), K);
    // the sizes normalized by the coefficient ideals
    T bound_k = c * KAbsNorm(gs.r[k - 1], K) * ideal_norm[k - 1] *
                ideal_norm[k - 1];
    if (KAbsNorm(lhs, K) * ideal_norm[k] * ideal_norm[k] < bound_k) {
      res.n_swap++;
      G.swap(k - 1, k);
      B.swap_rows(k - 1, k);
      std::swap(ideal[k - 1], ideal[k]);
      std::swap(ideal_norm[k - 1], ideal_norm[k]);
      std::vector<bool>::swap(ideal_is_order[k - 1], ideal_is_order[k]);
      k = (k > 1) ? k - 1 : 1;
    } else if (generalized_exchange(gs, k, bound_k)) {
      res.n_generalized_swap++;
      k = (k > 1) ? k - 1 : 1;
    } else {
      k++;
    }
    if (k >= n) {
      break;
    }
  }
  return finish();
}

// The indefinite LLL on O_K^n.
template <typename T, typename Tint>
KIndefiniteLLLResult<T> KIndefiniteLLL(NumberFieldOrder<T, Tint> const &ord,
                                       FieldGram<T> const &G_in,
                                       KIndefiniteLLLOptions<T> const &opt) {
  return KIndefiniteLLL(ord, G_in, std::vector<KFracIdeal<T>>{}, opt);
}

/*
  The isotropic vector of an indefinite LLL run, met by the Gram-Schmidt
  process or read off the reduced form (KIsotropicFromReducedGram), on the
  basis of G.
 */
template <typename T, typename Tint>
std::optional<std::vector<ElemE<T>>>
KIsotropicOfLLL(NumberFieldOrder<T, Tint> const &ord,
                KIndefiniteLLLResult<T> const &lll);

/*
  The indefinite LLL on G, then on U G U^T for random automorphisms U of
  the module (3 n elementary operations x_i += c x_j, c in a_j a_i^-1 of
  coordinates in {-1, 0, 1} on its Z-basis, and an exchange of two b_i with
  their ideals) until an isotropic vector is found, n_attempt runs at most:
  the vector on the basis of G and the number of runs made (the success
  probability of one run being what the experiments measure). ideals: the
  a_i of the module (empty: O_K^n).
 */
template <typename T> struct KIsotropicSearch {
  std::optional<std::vector<ElemE<T>>> isotropic;
  size_t n_run;
};

template <typename T, typename Tint>
KIsotropicSearch<T> KIndefiniteLLLRestarts(NumberFieldOrder<T, Tint> const &ord,
                                           FieldGram<T> const &G,
                                           std::vector<KFracIdeal<T>> const &ideals,
                                           KIndefiniteLLLOptions<T> const &opt,
                                           size_t n_attempt, uint64_t seed) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  int d = ord.deg;
  std::mt19937_64 engine(seed);
  // the Z-basis of a_j a_i^-1 (identity for O_K^n)
  auto quotient_basis = [&](std::vector<KFracIdeal<T>> const &l_id, size_t i,
                            size_t j) -> KFracIdeal<T> {
    if (l_id.empty()) {
      return IdentityMat<T>(d);
    }
    return KFracIdealProduct(ord, l_id[j], KFracIdealInverse(ord, l_id[i]));
  };
  for (size_t attempt = 0; attempt < n_attempt; attempt++) {
    FieldGram<T> Gt = G;
    std::vector<KFracIdeal<T>> ideals_t = ideals;
    FieldGram<T> U(n, K);
    for (size_t i = 0; i < n; i++) {
      U(i, i) = EOne(K);
    }
    if (attempt > 0) {
      int ni = UniversalScalarConversion<int, size_t>(n);
      for (size_t step = 0; step < 3 * n; step++) {
        size_t i = UniversalScalarConversion<size_t, int>(random_int(engine, 0, ni - 1));
        size_t j = UniversalScalarConversion<size_t, int>(random_int(engine, 0, ni - 2));
        if (j >= i) {
          j++;
        }
        MyVector<T> ce(d);
        for (int a = 0; a < d; a++) {
          ce(a) = UniversalScalarConversion<T, int>(random_int(engine, -1, 1));
        }
        KFracIdeal<T> J = quotient_basis(ideals_t, i, j);
        ElemE<T> c = ord.to_theta(MyVector<T>(J.transpose() * ce));
        Gt.add_multiple(i, j, c, K, false);
        for (size_t t = 0; t < n; t++) {
          U(i, t) = EAdd(U(i, t), EMul(c, U(j, t), K), K);
        }
      }
      size_t a = UniversalScalarConversion<size_t, int>(random_int(engine, 0, ni - 1));
      size_t b = UniversalScalarConversion<size_t, int>(random_int(engine, 0, ni - 1));
      Gt.swap(a, b);
      U.swap_rows(a, b);
      if (!ideals_t.empty()) {
        std::swap(ideals_t[a], ideals_t[b]);
      }
    }
    KIndefiniteLLLResult<T> lll = KIndefiniteLLL(ord, Gt, ideals_t, opt);
    std::optional<std::vector<ElemE<T>>> w = KIsotropicOfLLL(ord, lll);
    if (w) {
      std::vector<ElemE<T>> v(n, EZero(K));
      for (size_t i = 0; i < n; i++) {
        for (size_t t = 0; t < n; t++) {
          v[t] = EAdd(v[t], EMul((*w)[i], U(i, t), K), K);
        }
      }
      return {v, attempt + 1};
    }
  }
  return {{}, n_attempt};
}

template <typename T, typename Tint>
KIsotropicSearch<T> KIndefiniteLLLRestarts(NumberFieldOrder<T, Tint> const &ord,
                                           FieldGram<T> const &G,
                                           KIndefiniteLLLOptions<T> const &opt,
                                           size_t n_attempt, uint64_t seed) {
  return KIndefiniteLLLRestarts(ord, G, std::vector<KFracIdeal<T>>{}, opt,
                                n_attempt, seed);
}

/*
  An isotropic vector read off a reduced Gram matrix: a zero diagonal
  entry, or a binary principal block [[a, b], [b, c]] whose b^2 - a c is a
  square s^2 in K, giving the vector (s - b) x_i + a x_j (a != 0, else x_i).
  On the basis of G.
 */
template <typename T, typename Tint>
std::optional<std::vector<ElemE<T>>>
KIsotropicFromReducedGram(NumberFieldOrder<T, Tint> const &ord,
                          FieldGram<T> const &G) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  for (size_t i = 0; i < n; i++) {
    if (EIsZero(G(i, i), K)) {
      std::vector<ElemE<T>> v(n, EZero(K));
      v[i] = EOne(K);
      return v;
    }
  }
  for (size_t i = 0; i < n; i++) {
    for (size_t j = i + 1; j < n; j++) {
      ElemE<T> const &a = G(i, i);
      ElemE<T> const &b = G(i, j);
      ElemE<T> disc = ESub(EMul(b, b, K), EMul(a, G(j, j), K), K);
      // disc times the square of an integer den, in O_K
      MyVector<Tint> y = QuadIsotropyIntegralRepresentative(ord, disc);
      std::optional<MyVector<Tint>> opt = NumberFieldSquareRoot(ord, y);
      if (opt) {
        T den = T(1);
        MyVector<T> dc = ord.to_e(disc);
        Tint den_i(1);
        for (int t = 0; t < ord.deg; t++) {
          den_i = LCMpair(den_i, UniversalScalarConversion<Tint, T>(GetDenominator(dc(t))));
        }
        den = UniversalScalarConversion<T, Tint>(den_i);
        ElemE<T> s = EScale(T(1) / den, ord.to_theta(UniversalVectorConversion<T, Tint>(*opt)), K);
        std::vector<ElemE<T>> v(n, EZero(K));
        v[i] = ESub(s, b, K);
        v[j] = a;
        return v;
      }
    }
  }
  return {};
}

template <typename T, typename Tint>
std::optional<std::vector<ElemE<T>>>
KIsotropicOfLLL(NumberFieldOrder<T, Tint> const &ord,
                KIndefiniteLLLResult<T> const &lll) {
  if (lll.isotropic) {
    return lll.isotropic;
  }
  std::optional<std::vector<ElemE<T>>> w =
      KIsotropicFromReducedGram(ord, lll.Gred);
  if (!w) {
    return {};
  }
  NumberField<T> const &K = ord.field;
  size_t n = lll.B.n;
  std::vector<ElemE<T>> u(n, EZero(K));
  for (size_t i = 0; i < n; i++) {
    for (size_t t = 0; t < n; t++) {
      u[t] = EAdd(u[t], EMul((*w)[i], lll.B(i, t), K), K);
    }
  }
  return u;
}

// The value q(v) of the form G at v.
template <typename T>
ElemE<T> KEvaluateForm(FieldGram<T> const &G, std::vector<ElemE<T>> const &v,
                       NumberField<T> const &K) {
  ElemE<T> s = EZero(K);
  for (size_t i = 0; i < G.n; i++) {
    for (size_t j = 0; j < G.n; j++) {
      s = EAdd(s, EMul(EMul(v[i], G(i, j), K), v[j], K), K);
    }
  }
  return s;
}

// clang-format off
#endif  // SRC_GENERA_INDEFINITELLLNUMBERFIELD_H_
// clang-format on
