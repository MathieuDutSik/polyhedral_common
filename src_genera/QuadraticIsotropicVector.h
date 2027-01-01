// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#ifndef SRC_GENERA_QUADRATICISOTROPICVECTOR_H_
#define SRC_GENERA_QUADRATICISOTROPICVECTOR_H_

#include "IndefiniteLLLNumberField.h"
#include "QuadraticIsotropy.h"
#include "PrimeIdeal.h"
#include "MassAbelianQuadraticLocal.h"
#include "MAT_MatrixInt.h"
#include "Shvec_exact.h"
#include "factorizations.h"
#include "ExceptionsFunc.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <optional>
#include <string>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_QUADRATIC_ISOTROPIC_VECTOR
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_ISOTROPIC_VECTOR
#endif

/*
  An isotropic vector of a quadratic space (K^n, G) over a number field K,
  found by an algorithm that always ends (QuadIsotropicVectorOverK):

  1. The existence is decided first (QuadIsotropyOverK, Hasse-Minkowski):
     an anisotropic space gives no vector.
  2. The Gram-Schmidt process over K: a zero r_i (a zero diagonal entry, a
     degenerate form) gives the vector b*_i. A binary space is isotropic iff
     -det is a square, and the vector is read off the form.
  3. The indefinite LLL over O_K with the pseudo-bases, the units and the
     multipliers (IndefiniteLLLNumberField.h), with restarts in random bases:
     fast, and it finds the vector in most cases, but it may fail.
  4. The minimization at the odd primes: while v_P(det) >= 2 for the
     normalized determinant of the module L, a vector y of L \ P L with
     B(y, L) in P and q(y) in P^2 gives the integral module L + P^-1 y, of
     determinant divided by P^2. Such a y is a zero of the form q / pi on the
     radical R of L / P L (well defined, as B(R, L) is in P): it exists when
     dim R >= 3 (Chevalley), and for dim R = 2, 1 when the form on R is
     isotropic. The module is kept as a pseudo-basis, P need not be
     principal. Then the LLL with restarts on the minimized module.
  5. For n = 3, the Legendre steps at the odd primes P with v_P(det) = 1
     left by 4: the sublattice of index N(P) on which B is in P, from a
     totally isotropic plane of L / P L (the radical and a zero of the
     binary form on the quotient). On the module L obtained, B(L, L) lies in
     the product D of these P and det(L) / D^3 is a unit at the odd primes
     below QuadGeneraPrimeLimit. Then the LLL with restarts on L.
  6. The enumeration (KIsotropicByEnumeration): the vectors of L by
     increasing value of a positive definite majorant Maj of q, the bound
     doubled, until q = 0. As the space is isotropic and the sets of
     bounded Maj are finite and exhaust L, this ends: it is the step that
     makes the algorithm correct. The vectors with Maj < d N(D)^(1/d) are
     all zeros (Cassels's argument for the theorem of Legendre, over K), so
     that what is enumerated before a zero is bounded in terms of K and of
     the part of the determinant not removed (dyadic primes, primes above
     QuadGeneraPrimeLimit).
  The dyadic primes are not minimized: what is left of the determinant there
  depends only on K, and costs time, not correctness.

  For n >= 4, the steps 4 to 6 are replaced by a splitting into a smaller
  space (KIsotropicBySplitting), solved by this same algorithm (after
  Simon's method over Q). In the orthogonal basis of the Gram-Schmidt
  process, q = q_1 + q_2 with q_1 = <r_0, r_1> and q_2 = <r_2, ...,
  r_{n-1}>, the r_i times rational squares made integral of squarefree
  content (KSquareContentScale). The values t = q_1(x) for x in O_K^2 are
  taken by increasing F(x_1) + F(x_2) (KForEachShortVector, one x of each
  pair +-x): t = 0 gives the zero (x, 0) of q, otherwise the space
    Q_2 = q_2 + <t>  (dimension n - 1)
  is tested by the existence test, and for the first t for which it is
  isotropic, a zero (y, z) of Q_2 gives the zero (x, y / z) of q, as
  q_1(x) = t = -q_2(y / z), or (0, y) when z = 0 (y a zero of q_2). Q_2 is
  split again when n - 1 >= 4, so that everything ends with spaces of
  dimension 3.

  The search ends: q is isotropic, so (if q_1 and q_2 are anisotropic) some
  t in q_1(K^2) is in -q_2(K^{n-2}); the set of such x is open at the
  finitely many places S (the real places, the primes above 2 and those of
  odd valuation of some r_i), and at a prime P outside S, Q_2 is isotropic
  unless n = 4, v_P(t) is odd and -r_2 r_3 is not a square modulo P. The t
  = q_1(x) with x close to a valid x_0 at S whose prime part outside S is a
  prime split in K(sqrt(-r_2 r_3)) have a positive density (Chebotarev, in
  the ring class fields of the binary form), and the enumeration reaches
  one; a t of K^* times a square gives the same space, so the x of O_K^2
  are enough (the t whose norm has a prime above QuadGeneraPrimeLimit are
  skipped, the existence test not doing them; the valid t of the argument
  can be taken with small primes). The splitting is done on the basis of
  one LLL run, whose Gram-Schmidt values have balanced sizes, so that the
  t are small. Taking t as a value of q_1 leaves the conditions of Q_2 only,
  whereas a t taken freely must meet those of <r_0, r_1, -t> too: at the
  dyadic places there are 2^(2 + [K_P : Q_2]) square classes, and the
  search over free t was found far slower.
 */

// A module sum a_i b_i of K^n: the ideals and the rows b_i.
template <typename T> struct KModule {
  std::vector<KFracIdeal<T>> ideals;
  FieldGram<T> B;
};

// The coordinates on e of x in K^n, concatenated.
template <typename T, typename Tint>
MyVector<T> KVectorCoordinates(NumberFieldOrder<T, Tint> const &ord,
                               std::vector<ElemE<T>> const &x) {
  int d = ord.deg;
  MyVector<T> v(x.size() * d);
  for (size_t t = 0; t < x.size(); t++) {
    MyVector<T> c = ord.to_e(x[t]);
    for (int a = 0; a < d; a++) {
      v(t * d + a) = c(a);
    }
  }
  return v;
}

template <typename T, typename Tint>
std::vector<ElemE<T>> KVectorOfCoordinates(NumberFieldOrder<T, Tint> const &ord,
                                           MyVector<T> const &v) {
  int d = ord.deg;
  size_t n = v.size() / d;
  std::vector<ElemE<T>> x;
  for (size_t t = 0; t < n; t++) {
    MyVector<T> c(d);
    for (int a = 0; a < d; a++) {
      c(a) = v(t * d + a);
    }
    x.push_back(ord.to_theta(c));
  }
  return x;
}

// The Z-basis of the module (rows of length n d).
template <typename T, typename Tint>
MyMatrix<T> KZBasisOfModule(NumberFieldOrder<T, Tint> const &ord,
                            KModule<T> const &M) {
  NumberField<T> const &K = ord.field;
  size_t n = M.B.n;
  int d = ord.deg;
  MyMatrix<T> Z(n * d, n * d);
  for (size_t i = 0; i < n; i++) {
    for (int r = 0; r < d; r++) {
      ElemE<T> g = ord.to_theta(MyVector<T>(GetMatrixRow(M.ideals[i], r)));
      std::vector<ElemE<T>> x(n);
      for (size_t t = 0; t < n; t++) {
        x[t] = EMul(g, M.B(i, t), K);
      }
      MyVector<T> v = KVectorCoordinates(ord, x);
      for (size_t c = 0; c < n * d; c++) {
        Z(i * d + r, c) = v(c);
      }
    }
  }
  return Z;
}

// A matrix times the least common multiple den of its denominators.
template <typename T, typename Tint> struct KIntegralMatrix {
  MyMatrix<Tint> M;
  T den;
};

template <typename T, typename Tint>
KIntegralMatrix<T, Tint> KScaledToIntegral(MyMatrix<T> const &M) {
  Tint den(1);
  for (int i = 0; i < M.rows(); i++) {
    for (int j = 0; j < M.cols(); j++) {
      den = LCMpair(den, UniversalScalarConversion<Tint, T>(GetDenominator(M(i, j))));
    }
  }
  T den_T = UniversalScalarConversion<T, Tint>(den);
  return {UniversalMatrixConversion<Tint, T>(MyMatrix<T>(den_T * M)), den_T};
}

// The intersection of two Z-lattices of full rank (rational rows).
template <typename T, typename Tint>
MyMatrix<T> KZIntersection(MyMatrix<T> const &A, MyMatrix<T> const &B) {
  KIntegralMatrix<T, Tint> AB = KScaledToIntegral<T, Tint>(Concatenate(A, B));
  int na = A.rows();
  MyMatrix<Tint> A_int = AB.M.topRows(na);
  MyMatrix<Tint> B_int = AB.M.bottomRows(B.rows());
  MyMatrix<Tint> I_int = IntersectionLattice(A_int, B_int);
  return MyMatrix<T>(UniversalMatrixConversion<T, Tint>(GetZbasis(I_int)) /
                     AB.den);
}

/*
  A pseudo-basis of the O_K-module of full rank of Z-basis Z (rows of
  length n d), triangular: b_k has the coordinate 1 at k and 0 after. For
  k = n - 1 down to 0, with M the part of the module of coordinates < k + 1
  (k + 1 first coordinates): the k-th coordinates of M form the ideal a_k,
  the kernel of that coordinate is the next M, and b_k is an element with
  k-th coordinate 1 of (M : a_k) = {b : a_k b in M}, the intersection of the
  g^-1 M over a Z-basis g of a_k, so that M = (kernel) + a_k b_k (the
  coordinate maps (M : a_k) into a_k^-1 a_k = O_K, onto as the sequence
  splits).
 */
template <typename T, typename Tint>
KModule<T> KModuleOfZBasis(NumberFieldOrder<T, Tint> const &ord, size_t n,
                           MyMatrix<T> const &Z) {
  NumberField<T> const &K = ord.field;
  int d = ord.deg;
  KModule<T> res{std::vector<KFracIdeal<T>>(n), FieldGram<T>(n, K)};
  MyMatrix<T> M = Z;
  MyVector<T> one_e = ord.to_e(EOne(K));
  for (size_t kp1 = n; kp1 > 0; kp1--) {
    size_t k = kp1 - 1;
    int col0 = UniversalScalarConversion<int, size_t>(k * d);
    MyMatrix<T> P = M.middleCols(col0, d);
    KFracIdeal<T> a = GetZbasis(P);
    res.ideals[k] = a;
    // the colon (M : a)
    std::optional<MyMatrix<T>> colon;
    for (int r = 0; r < d; r++) {
      ElemE<T> g_inv =
          EInv(ord.to_theta(MyVector<T>(GetMatrixRow(a, r))), K);
      MyMatrix<T> Mg(M.rows(), M.cols());
      for (int i = 0; i < M.rows(); i++) {
        std::vector<ElemE<T>> x =
            KVectorOfCoordinates(ord, MyVector<T>(GetMatrixRow(M, i)));
        for (auto &y : x) {
          y = EMul(g_inv, y, K);
        }
        MyVector<T> v = KVectorCoordinates(ord, x);
        for (int c = 0; c < M.cols(); c++) {
          Mg(i, c) = v(c);
        }
      }
      colon = colon ? KZIntersection<T, Tint>(*colon, Mg) : GetZbasis(Mg);
    }
    MyMatrix<T> Pc = colon->middleCols(col0, d);
    KIntegralMatrix<T, Tint> Pc_int = KScaledToIntegral<T, Tint>(Pc);
    MyVector<Tint> target = UniversalVectorConversion<Tint, T>(
        MyVector<T>(Pc_int.den * one_e));
    std::optional<MyVector<Tint>> sol = SolutionIntMat(Pc_int.M, target);
#ifdef SANITY_CHECK_QUADRATIC_ISOTROPIC_VECTOR
    if (!sol) {
      std::cerr << "QIV: no element of coordinate 1 in (M : a_k)\n";
      throw TerminalException{1};
    }
#endif
    MyVector<T> b =
        colon->transpose() * UniversalVectorConversion<T, Tint>(*sol);
    std::vector<ElemE<T>> bx = KVectorOfCoordinates(ord, b);
    for (size_t t = 0; t < n; t++) {
      res.B(k, t) = bx[t];
    }
    if (k > 0) {
      KIntegralMatrix<T, Tint> P_int = KScaledToIntegral<T, Tint>(P);
      MyMatrix<Tint> Ker = NullspaceIntMat(P_int.M);
      M = GetZbasis(MyMatrix<T>(UniversalMatrixConversion<T, Tint>(Ker) * M));
      // only the first k coordinates are left
      M = MyMatrix<T>(M.leftCols(col0));
      MyMatrix<T> Mfull = ZeroMatrix<T>(M.rows(), Z.cols());
      Mfull.leftCols(col0) = M;
      M = Mfull;
    }
  }
#ifdef SANITY_CHECK_QUADRATIC_ISOTROPIC_VECTOR
  // the same Z-lattice: each basis solves in the other
  MyMatrix<T> Z2 = KZBasisOfModule(ord, res);
  auto contained = [&](MyMatrix<T> const &A, MyMatrix<T> const &B) -> bool {
    KIntegralMatrix<T, Tint> AB = KScaledToIntegral<T, Tint>(Concatenate(A, B));
    MyMatrix<Tint> A_int = AB.M.topRows(A.rows());
    MyMatrix<Tint> B_int = AB.M.bottomRows(B.rows());
    for (int i = 0; i < A_int.rows(); i++) {
      if (!SolutionIntMat(B_int, MyVector<Tint>(GetMatrixRow(A_int, i)))) {
        return false;
      }
    }
    return true;
  };
  if (!contained(Z, Z2) || !contained(Z2, Z)) {
    std::cerr << "QIV: KModuleOfZBasis does not give the module\n";
    throw TerminalException{1};
  }
#endif
  return res;
}

// The Gram matrix of G on the rows of B: B G B^T.
template <typename T>
FieldGram<T> KGramOnRows(FieldGram<T> const &G, FieldGram<T> const &B,
                         NumberField<T> const &K) {
  return FieldGramCongruence(B, G, K, false);
}

// The lift to O_K of a residue s = sum_t s_t z^t of O_K / P.
template <typename T, typename Tint>
ElemE<T> KLiftResidue(NumberFieldOrder<T, Tint> const &ord,
                      PrimeIdeal<Tint> const &P, FqElt const &s) {
  MyVector<Tint> res = ZeroVector<Tint>(ord.deg);
  MyVector<Tint> zt = EOne(ord);
  for (int t = 0; t < P.f; t++) {
    int64_t c = s.coeff(t);
    if (c != 0) {
      res += UniversalScalarConversion<Tint, int64_t>(c) * zt;
    }
    zt = EMul(zt, P.z, ord);
  }
  return ord.to_theta(UniversalVectorConversion<T, Tint>(res));
}

/*
  The residue modulo P = l_prime[i_P] of y in K with v_P(y) >= 0: y is
  multiplied by t, a product of uniformizers of the other primes above ell
  (of valuation 0 at P), so that t y is integral at every prime above ell,
  with coordinates of denominators prime to ell.
 */
template <typename T, typename Tint>
FqElt KResidueAtPrime(NumberFieldOrder<T, Tint> const &ord,
                      std::vector<PrimeIdeal<Tint>> const &l_prime, size_t i_P,
                      ElemE<T> const &y) {
  NumberField<T> const &K = ord.field;
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  if (EIsZero(y, K)) {
    return EZero(P.F);
  }
#ifdef SANITY_CHECK_QUADRATIC_ISOTROPIC_VECTOR
  if (PrimeIdealVal(ord, P, ord.to_e(y)) < 0) {
    std::cerr << "QIV: KResidueAtPrime of an element of negative valuation\n";
    throw TerminalException{1};
  }
#endif
  ElemE<T> t = EOne(K);
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (j == i_P) {
      continue;
    }
    int v = PrimeIdealVal(ord, l_prime[j], ord.to_e(y));
    if (v < 0) {
      ElemE<T> u = ord.to_theta(UniversalVectorConversion<T, Tint>(
          PrimeIdealUniformizer<T, Tint>(l_prime, j)));
      for (int s = 0; s < -v; s++) {
        t = EMul(t, u, K);
      }
    }
  }
  FqElt rty = PrimeIdealResidueRat(P, ord.to_e(EMul(t, y, K)));
  FqElt rt = PrimeIdealResidueRat(P, ord.to_e(t));
  return EMul(rty, EInv(rt, P.F), P.F);
}

/*
  A nonzero zero over F_q (q odd) of the symmetric form S on F_q^s, if any:
  S diagonalized as <d_1, ..., d_s> in a basis; a zero d_i, or for two
  entries a x^2 + b = 0 (-b / a a square), or for three a x^2 + b y^2 + c = 0,
  y running over F_q until (-c - b y^2) / a is a square (a solution exists,
  by Chevalley, so this ends after at most q values).
 */
inline std::optional<std::vector<FqElt>>
FqIsotropicVector(FqMat S, FiniteField const &F) {
  size_t s = S.size();
  // the basis C (rows) in which S is diagonal
  FqMat C(s, std::vector<FqElt>(s, EZero(F)));
  for (size_t i = 0; i < s; i++) {
    C[i][i] = EOne(F);
  }
  auto bil = [&](std::vector<FqElt> const &x, std::vector<FqElt> const &y) {
    return FqBil(x, S, y, F);
  };
  // Gram-Schmidt over F_q, an isotropic basis vector returned at once
  std::vector<std::vector<FqElt>> basis;
  std::vector<FqElt> diag;
  for (size_t i = 0; i < s; i++) {
    std::vector<FqElt> v = C[i];
    for (size_t j = 0; j < basis.size(); j++) {
      FqElt c = EMul(bil(v, basis[j]), EInv(diag[j], F), F);
      for (size_t t = 0; t < s; t++) {
        v[t] = ESub(v[t], EMul(c, basis[j][t], F), F);
      }
    }
    FqElt dv = bil(v, v);
    if (EIsZero(dv, F)) {
      return v;
    }
    basis.push_back(v);
    diag.push_back(dv);
  }
  auto comb = [&](std::vector<FqElt> const &cs) -> std::vector<FqElt> {
    std::vector<FqElt> x(s, EZero(F));
    for (size_t j = 0; j < cs.size(); j++) {
      for (size_t t = 0; t < s; t++) {
        x[t] = EAdd(x[t], EMul(cs[j], basis[j][t], F), F);
      }
    }
    return x;
  };
  if (s < 2) {
    return {};
  }
  if (s == 2) {
    // d_0 x^2 + d_1 = 0
    std::optional<FqElt> x =
        FqSqrt(ENeg(EMul(diag[1], EInv(diag[0], F), F), F), F);
    if (!x) {
      return {};
    }
    return comb({*x, EOne(F)});
  }
  for (uint64_t code = 0; code < F.q; code++) {
    FqElt y = FqDecode(code, F);
    FqElt rhs = ENeg(EAdd(diag[2], EMul(diag[1], EMul(y, y, F), F), F), F);
    std::optional<FqElt> x = FqSqrt(EMul(rhs, EInv(diag[0], F), F), F);
    if (x) {
      return comb({*x, y, EOne(F)});
    }
  }
#ifdef SANITY_CHECK_QUADRATIC_ISOTROPIC_VECTOR
  std::cerr << "QIV: no zero of a ternary form over F_q\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

/*
  The valuation at P of the fractional ideal A: the least valuation of its
  basis elements.
 */
template <typename T, typename Tint>
int KFracIdealVal(NumberFieldOrder<T, Tint> const &ord, PrimeIdeal<Tint> const &P,
                  KFracIdeal<T> const &A) {
  std::optional<int> best;
  for (int r = 0; r < A.rows(); r++) {
    MyVector<T> row = GetMatrixRow(A, r);
    if (IsZeroVector(row)) {
      continue;
    }
    int v = PrimeIdealVal(ord, P, row);
    if (!best || v < *best) {
      best = v;
    }
  }
  return *best;
}

// The valuation at P of the determinant ideal det(G) prod a_i^2.
template <typename T, typename Tint>
int KModuleDetVal(NumberFieldOrder<T, Tint> const &ord, PrimeIdeal<Tint> const &P,
                  FieldGram<T> const &Gb, KModule<T> const &M) {
  int v = PrimeIdealVal(ord, P, ord.to_e(Gb.determinant(ord.field)));
  for (auto const &a : M.ideals) {
    v += 2 * KFracIdealVal(ord, P, a);
  }
  return v;
}

// The bilinear form G at x and y.
template <typename T>
ElemE<T> KBilinear(FieldGram<T> const &G, std::vector<ElemE<T>> const &x,
                   std::vector<ElemE<T>> const &y, NumberField<T> const &K) {
  size_t n = G.n;
  ElemE<T> s = EZero(K);
  for (size_t i = 0; i < n; i++) {
    if (EIsZero(x[i], K)) {
      continue;
    }
    for (size_t j = 0; j < n; j++) {
      if (!EIsZero(y[j], K) && !EIsZero(G(i, j), K)) {
        s = EAdd(s, EMul(EMul(x[i], G(i, j), K), y[j], K), K);
      }
    }
  }
  return s;
}

/*
  The module L of M modulo P: a local basis beta_i = gamma_i b_i at P
  (gamma_i in a_i, v_P(gamma_i) = v_P(a_i)), so that L / P L = F_q^n on
  it, and the Gram matrix H of G modulo P on it (G integral on M).
 */
template <typename T> struct KResidueGram {
  std::vector<std::vector<ElemE<T>>> beta;
  FqMat H;
};

template <typename T, typename Tint>
KResidueGram<T> KResidueGramAtPrime(NumberFieldOrder<T, Tint> const &ord,
                                    FieldGram<T> const &G, KModule<T> const &M,
                                    std::vector<PrimeIdeal<Tint>> const &l_prime,
                                    size_t i_P) {
  NumberField<T> const &K = ord.field;
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  size_t n = M.B.n;
  KResidueGram<T> res;
  for (size_t i = 0; i < n; i++) {
    int vmin = KFracIdealVal(ord, P, M.ideals[i]);
    ElemE<T> gamma;
    for (int r = 0; r < M.ideals[i].rows(); r++) {
      MyVector<T> row = GetMatrixRow(M.ideals[i], r);
      if (!IsZeroVector(row) && PrimeIdealVal(ord, P, row) == vmin) {
        gamma = ord.to_theta(row);
        break;
      }
    }
    std::vector<ElemE<T>> bi(n);
    for (size_t t = 0; t < n; t++) {
      bi[t] = EMul(gamma, M.B(i, t), K);
    }
    res.beta.push_back(bi);
  }
  res.H.assign(n, std::vector<FqElt>(n));
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < n; j++) {
      res.H[i][j] = KResidueAtPrime(ord, l_prime, i_P,
                                    KBilinear(G, res.beta[i], res.beta[j], K));
    }
  }
  return res;
}

// The vector sum_i lift(c_i) beta_i of L, for c in F_q^n.
template <typename T, typename Tint>
std::vector<ElemE<T>> KLiftCombination(NumberFieldOrder<T, Tint> const &ord,
                                       PrimeIdeal<Tint> const &P,
                                       std::vector<FqElt> const &c,
                                       std::vector<std::vector<ElemE<T>>> const &beta) {
  NumberField<T> const &K = ord.field;
  size_t n = beta.empty() ? 0 : beta[0].size();
  std::vector<ElemE<T>> x(n, EZero(K));
  for (size_t i = 0; i < c.size(); i++) {
    if (EIsZero(c[i], P.F)) {
      continue;
    }
    ElemE<T> l = KLiftResidue(ord, P, c[i]);
    for (size_t t = 0; t < n; t++) {
      x[t] = EAdd(x[t], EMul(l, beta[i][t], K), K);
    }
  }
  return x;
}

// The Z-basis (rows of length n d) of A y, for an ideal A and y in K^n.
template <typename T, typename Tint>
MyMatrix<T> KZBasisOfIdealTimesVector(NumberFieldOrder<T, Tint> const &ord,
                                      KFracIdeal<T> const &A,
                                      std::vector<ElemE<T>> const &y) {
  NumberField<T> const &K = ord.field;
  size_t n = y.size();
  int d = ord.deg;
  MyMatrix<T> Zy(A.rows(), UniversalScalarConversion<int, size_t>(n * d));
  for (int r = 0; r < A.rows(); r++) {
    ElemE<T> g = ord.to_theta(MyVector<T>(GetMatrixRow(A, r)));
    std::vector<ElemE<T>> gy(n);
    for (size_t t = 0; t < n; t++) {
      gy[t] = EMul(g, y[t], K);
    }
    MyVector<T> v = KVectorCoordinates(ord, gy);
    for (int c = 0; c < Zy.cols(); c++) {
      Zy(r, c) = v(c);
    }
  }
  return Zy;
}

/*
  One step of the minimization at P = l_prime[i_P] (odd): the module
  L + P^-1 y of 4, if such a y exists. G is the form on K^n (the
  coordinates of the rows of M.B), integral on M.
 */
template <typename T, typename Tint>
std::optional<KModule<T>>
KMinimizationStep(NumberFieldOrder<T, Tint> const &ord, FieldGram<T> const &G,
                  KModule<T> const &M, std::vector<PrimeIdeal<Tint>> const &l_prime,
                  size_t i_P, [[maybe_unused]] std::ostream &os) {
  NumberField<T> const &K = ord.field;
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  FiniteField const &F = P.F;
  size_t n = M.B.n;
  KResidueGram<T> rg = KResidueGramAtPrime(ord, G, M, l_prime, i_P);
  std::vector<std::vector<ElemE<T>>> const &beta = rg.beta;
  FqMat const &H = rg.H;
  FqMat R = FqLeftKernel(H, n, F);
  if (R.empty()) {
    return {};
  }
  // the lifts of the radical, and the form B / u on them (u a uniformizer)
  std::vector<std::vector<ElemE<T>>> lift;
  for (auto const &row : R) {
    lift.push_back(KLiftCombination(ord, P, row, beta));
  }
  ElemE<T> u_inv = EInv(ord.to_theta(UniversalVectorConversion<T, Tint>(
                            PrimeIdealUniformizer<T, Tint>(l_prime, i_P))),
                        K);
  size_t s = R.size();
  FqMat S(s, std::vector<FqElt>(s));
  for (size_t a = 0; a < s; a++) {
    for (size_t b = 0; b < s; b++) {
      S[a][b] = KResidueAtPrime(ord, l_prime, i_P,
                                EMul(KBilinear(G, lift[a], lift[b], K), u_inv, K));
    }
  }
  std::optional<std::vector<FqElt>> z = FqIsotropicVector(S, F);
  if (!z) {
    return {};
  }
  // y = sum_a lift(z_a) lift_a, a vector of L
  std::vector<ElemE<T>> y(n, EZero(K));
  for (size_t a = 0; a < s; a++) {
    if (EIsZero((*z)[a], F)) {
      continue;
    }
    ElemE<T> c = KLiftResidue(ord, P, (*z)[a]);
    for (size_t t = 0; t < n; t++) {
      y[t] = EAdd(y[t], EMul(c, lift[a][t], K), K);
    }
  }
  // L + P^-1 y
  KFracIdeal<T> Pinv = KFracIdealInverse(
      ord, KFracIdeal<T>(UniversalMatrixConversion<T, Tint>(P.ideal)));
  MyMatrix<T> Z = KZBasisOfModule(ord, M);
  MyMatrix<T> Zy = KZBasisOfIdealTimesVector(ord, Pinv, y);
#ifdef DEBUG_QUADRATIC_ISOTROPIC_VECTOR
  os << "QIV: minimization step at " << P.name << ", radical of dim " << s
     << "\n";
#endif
  return KModuleOfZBasis(ord, n, GetZbasis(Concatenate(Z, Zy)));
}

/*
  The minimization of the module O_K^n for the form G (integral on it) at
  the odd primes of its determinant, as long as steps exist. The primes
  above QuadGeneraPrimeLimit are not minimized (their decomposition is not
  done), which costs time only.
 */
template <typename T, typename Tint>
KModule<T> KMinimizeAtOddPrimes(NumberFieldOrder<T, Tint> const &ord,
                                FieldGram<T> const &G, std::ostream &os) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  KModule<T> M{std::vector<KFracIdeal<T>>(n, IdentityMat<T>(ord.deg)),
               FieldGram<T>(n, K)};
  for (size_t i = 0; i < n; i++) {
    M.B(i, i) = EOne(K);
  }
  Tint limit = QuadGeneraPrimeLimit<Tint>();
  T normdet = KAbsNorm(G.determinant(K), K);
  Tint N = UniversalScalarConversion<Tint, T>(normdet);
  for (auto const &[ell, mult] : FactorsIntMap(N)) {
    if (ell == 2 || ell > limit || mult < 2) {
      continue;
    }
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, ell);
    for (size_t i_P = 0; i_P < l_prime.size(); i_P++) {
      while (true) {
        FieldGram<T> Gb = KGramOnRows(G, M.B, K);
        if (KModuleDetVal(ord, l_prime[i_P], Gb, M) < 2) {
          break;
        }
        std::optional<KModule<T>> next =
            KMinimizationStep(ord, G, M, l_prime, i_P, os);
        if (!next) {
          break;
        }
        M = *next;
      }
    }
  }
  return M;
}

/*
  One Legendre step at P = l_prime[i_P] (odd) for n = 3, where the radical
  of L / P L is a line R (v_P(det L) = 1 on a module minimized at P): the
  form modulo P is nondegenerate on (L / P L) / R, of dimension 2, and
  isotropic there as the space is isotropic at P. With w a zero of it, W =
  R + F_q w is totally isotropic modulo P, and the sublattice
  L' = P L + O_K r + O_K w (r, w lifts) of index N(P) has B(L', L') in P.
  The module L' is given, or none when R is not a line or the binary form
  has no zero.
 */
template <typename T, typename Tint>
std::optional<KModule<T>>
KLegendreStep(NumberFieldOrder<T, Tint> const &ord, FieldGram<T> const &G,
              KModule<T> const &M, std::vector<PrimeIdeal<Tint>> const &l_prime,
              size_t i_P, [[maybe_unused]] std::ostream &os) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  FiniteField const &F = P.F;
  size_t n = M.B.n;
  KResidueGram<T> rg = KResidueGramAtPrime(ord, G, M, l_prime, i_P);
  FqMat R = FqLeftKernel(rg.H, n, F);
  if (R.size() != 1) {
    return {};
  }
  // the complement of R spanned by the unit vectors but one at a nonzero
  // coordinate of R
  size_t j0 = 0;
  while (EIsZero(R[0][j0], F)) {
    j0++;
  }
  std::vector<size_t> comp;
  for (size_t k = 0; k < n; k++) {
    if (k != j0) {
      comp.push_back(k);
    }
  }
  FqMat Hc(comp.size(), std::vector<FqElt>(comp.size()));
  for (size_t a = 0; a < comp.size(); a++) {
    for (size_t b = 0; b < comp.size(); b++) {
      Hc[a][b] = rg.H[comp[a]][comp[b]];
    }
  }
  std::optional<std::vector<FqElt>> z = FqIsotropicVector(Hc, F);
  if (!z) {
    return {};
  }
  std::vector<FqElt> w(n, EZero(F));
  for (size_t a = 0; a < comp.size(); a++) {
    w[comp[a]] = (*z)[a];
  }
  KFracIdeal<T> Pid = UniversalMatrixConversion<T, Tint>(P.ideal);
  KModule<T> PM = M;
  for (auto &a : PM.ideals) {
    a = KFracIdealProduct(ord, Pid, a);
  }
  KFracIdeal<T> O = IdentityMat<T>(ord.deg);
  MyMatrix<T> Z = Concatenate(
      KZBasisOfModule(ord, PM),
      Concatenate(
          KZBasisOfIdealTimesVector(ord, O, KLiftCombination(ord, P, R[0], rg.beta)),
          KZBasisOfIdealTimesVector(ord, O, KLiftCombination(ord, P, w, rg.beta))));
#ifdef DEBUG_QUADRATIC_ISOTROPIC_VECTOR
  os << "QIV: Legendre step at " << P.name << "\n";
#endif
  return KModuleOfZBasis(ord, n, GetZbasis(Z));
}

// The norm |N(det(G on M))| prod N(a_i)^2 of the module M (G integral on M).
template <typename T, typename Tint>
Tint KModuleDetNorm(NumberFieldOrder<T, Tint> const &ord, FieldGram<T> const &G,
                    KModule<T> const &M) {
  NumberField<T> const &K = ord.field;
  T N = KAbsNorm(KGramOnRows(G, M.B, K).determinant(K), K);
  for (auto const &a : M.ideals) {
    N *= KFracIdealNorm(a) * KFracIdealNorm(a);
  }
  return UniversalScalarConversion<Tint, T>(N);
}

/*
  The Legendre steps of the module M (n = 3) at the odd primes P below
  QuadGeneraPrimeLimit with v_P(det M) = 1, M being minimized at them: then
  B(M, M) is in the product D of these P, and det(M) / D^3 is a unit at
  them.
 */
template <typename T, typename Tint>
KModule<T> KLegendreAtOddPrimes(NumberFieldOrder<T, Tint> const &ord,
                                FieldGram<T> const &G, KModule<T> M,
                                std::ostream &os) {
  NumberField<T> const &K = ord.field;
  Tint limit = QuadGeneraPrimeLimit<Tint>();
  Tint N = KModuleDetNorm(ord, G, M);
  for (auto const &[ell, mult] : FactorsIntMap(N)) {
    if (ell == 2 || ell > limit) {
      continue;
    }
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, ell);
    for (size_t i_P = 0; i_P < l_prime.size(); i_P++) {
      FieldGram<T> Gb = KGramOnRows(G, M.B, K);
      if (KModuleDetVal(ord, l_prime[i_P], Gb, M) != 1) {
        continue;
      }
      std::optional<KModule<T>> next =
          KLegendreStep(ord, G, M, l_prime, i_P, os);
      if (next) {
        M = *next;
      }
    }
  }
  return M;
}

/*
  The enumeration of 5: the vectors x of the module M by increasing value
  of a majorant of q, until a zero of G. With G = <r_1, ..., r_n> on the
  orthogonal basis b*_i of the Gram-Schmidt process and y_i(x) = B(x, b*_i)
  / r_i the coordinates on it, the majorant is
    Maj(x) = sum_i c_i F(y_i(x)),  c_i a rational just above sqrt(F(r_i)),
  so that |sigma(q(x))| <= sum_i c_i |sigma(y_i)|^2 for every embedding
  sigma (|sigma(r)|^2 <= F(r), and sum_sigma |sigma(y)|^2 <= F(y)), and
  sum_sigma |sigma(q(x))| <= Maj(x). As q(M) lies in an ideal D (the
  Legendre steps), a nonzero q(x) has |N(q(x))| >= N(D), and by the
  inequality of the means |N(q(x))| <= (Maj(x) / d)^d: the x with
  Maj(x) < d N(D)^(1/d) are all zeros. The enumeration by Maj thus meets
  the zeros among the vectors of least Maj, and the number of vectors
  listed before one is bounded in terms of K and the part of det(M) left at
  the dyadic primes. max_enumerated bounds the number of vectors tried
  (none: no bound, the search ends as the space is isotropic). The vector
  on the basis of G.
 */
template <typename T> struct KEnumerationResult {
  std::optional<std::vector<ElemE<T>>> isotropic;
  size_t n_enumerated;
  bool too_long;
};

template <typename T, typename Tint>
KEnumerationResult<T>
KIsotropicByEnumeration(NumberFieldOrder<T, Tint> const &ord,
                        FieldGram<T> const &G, KModule<T> const &M,
                        std::optional<size_t> const &max_enumerated,
                        std::ostream &os) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  int d = ord.deg;
  KEnumerationResult<T> res{{}, 0, false};
  KGramSchmidt<T> gs = KGramSchmidtOfGram(G, K);
  if (gs.i_zero < n) {
    res.isotropic = gs.isotropic_coeff;
    return res;
  }
  MyMatrix<T> QF = KFrobeniusForm(ord);
  auto f_val = [&](ElemE<T> const &x) -> T {
    MyVector<T> xe = ord.to_e(x);
    return xe.dot(QF * xe);
  };
  // the balancing of the r_i by squares of units (b*_i <- u b*_i, r_i <-
  // u^2 r_i) while F(r_i) decreases: the weight c_i bounds |sigma(r_i)| at
  // every embedding, so that it is good only when the |sigma(r_i)| are
  // close to each other
  std::vector<ElemE<T>> units = KSmallUnits(ord, os);
  for (size_t i = 0; i < n; i++) {
    T best = f_val(gs.r[i]);
    bool improved = true;
    while (improved) {
      improved = false;
      for (auto const &u : units) {
        ElemE<T> ru = EMul(EMul(u, u, K), gs.r[i], K);
        T val = f_val(ru);
        if (val < best) {
          best = val;
          gs.r[i] = ru;
          for (size_t t = 0; t < n; t++) {
            gs.star[i][t] = EMul(u, gs.star[i][t], K);
          }
          improved = true;
          break;
        }
      }
    }
  }
  // y_i(x) = sum_t x_t h_i[t], and the weights c_i
  std::vector<std::vector<ElemE<T>>> h(n, std::vector<ElemE<T>>(n, EZero(K)));
  std::vector<T> c(n);
  for (size_t i = 0; i < n; i++) {
    ElemE<T> r_inv = EInv(gs.r[i], K);
    for (size_t t = 0; t < n; t++) {
      ElemE<T> s = EZero(K);
      for (size_t u = 0; u < n; u++) {
        s = EAdd(s, EMul(G(t, u), gs.star[i][u], K), K);
      }
      h[i][t] = EMul(s, r_inv, K);
    }
    // c_i = (isqrt(a b) + 1) / b >= sqrt(a / b), for F(r_i) = a / b
    T f = f_val(gs.r[i]);
    T f_den = GetDenominator(f);
    Tint ab = UniversalScalarConversion<Tint, T>(T(f * f_den * f_den));
    c[i] = UniversalScalarConversion<T, Tint>(IntegerSquareRoot(ab) + Tint(1)) /
           f_den;
#ifdef DEBUG_QUADRATIC_ISOTROPIC_VECTOR
    os << "QIV: enumeration, i=" << i << " |N(r_i)|=" << KAbsNorm(gs.r[i], K)
       << " F(r_i)=" << f << " c_i=" << c[i] << "\n";
#endif
  }
  MyMatrix<T> Z = KZBasisOfModule(ord, M);
  int nd = Z.rows();
  std::vector<std::vector<ElemE<T>>> xs;
  for (int j = 0; j < nd; j++) {
    xs.push_back(KVectorOfCoordinates(ord, MyVector<T>(GetMatrixRow(Z, j))));
  }
  MyMatrix<T> Q = ZeroMatrix<T>(nd, nd);
  for (size_t i = 0; i < n; i++) {
    MyMatrix<T> Y(nd, d);
    for (int j = 0; j < nd; j++) {
      ElemE<T> y = EZero(K);
      for (size_t t = 0; t < n; t++) {
        y = EAdd(y, EMul(xs[j][t], h[i][t], K), K);
      }
      MyVector<T> ye = ord.to_e(y);
      for (int a = 0; a < d; a++) {
        Y(j, a) = ye(a);
      }
    }
    Q += c[i] * Y * QF * Y.transpose();
  }
#ifdef DEBUG_QUADRATIC_ISOTROPIC_VECTOR
  os << "QIV: enumeration for n=" << n << ", |N(det)|="
     << KModuleDetNorm(ord, G, M) << "\n";
#endif
  CVPSolver<T, Tint> solver(Q, os);
  // the bounds 1, 2, 4, ...: the diagonal of Q on the basis Z, which is not
  // reduced, can be far above the least value of Maj
  T bound(1);
  while (true) {
    auto f_ins = [&](MyVector<Tint> const &z, [[maybe_unused]] T const &norm)
        -> bool {
      if (IsZeroVector(z)) {
        return true;
      }
      res.n_enumerated++;
      if (max_enumerated && res.n_enumerated > *max_enumerated) {
        res.too_long = true;
        return false;
      }
      MyVector<T> v = Z.transpose() * UniversalVectorConversion<T, Tint>(z);
      std::vector<ElemE<T>> x = KVectorOfCoordinates(ord, v);
      if (!EIsZero(KEvaluateForm(G, x, K), K)) {
        return true;
      }
      res.isotropic = x;
      return false;
    };
    solver.at_most_norm_vectors_f(bound, f_ins);
    if (res.isotropic || res.too_long) {
      return res;
    }
#ifdef DEBUG_QUADRATIC_ISOTROPIC_VECTOR
    os << "QIV: no zero of Maj <= " << bound << ", " << res.n_enumerated
       << " vectors tried\n";
#endif
    bound += bound;
  }
}

// The steps of QuadIsotropicVectorOverK that are run (all by default; the
// others for the tests of the later steps).
struct KIsotropicVectorOptions {
  bool use_lll = true;
  bool use_minimization = true;
  // the Legendre steps for n = 3
  bool use_legendre = true;
  bool use_minimized_lll = true;
  // the splitting for n >= 4
  bool use_split = true;
  // the runs of the LLL in random bases
  size_t n_restart = 8;
  uint64_t seed = 1;
  // the bound on the vectors of the enumeration (none: no bound)
  std::optional<size_t> max_enumerated = {};
  // the bound on the t tried by a splitting (none: no bound)
  std::optional<size_t> max_split_candidates = {};
};

// The vector (on the basis of G) and the step that found it: anisotropic
// (no vector), gram_schmidt, binary, lll, minimized_lll, enumeration,
// split[m] (with the method of Q_2), split[binary], split_reduction (the
// LLL run before the splitting); too_long when an
// enumeration or a splitting reached its bound.
template <typename T> struct KIsotropicVectorResult {
  std::optional<std::vector<ElemE<T>>> isotropic;
  std::string method;
  bool too_long = false;
};

template <typename T, typename Tint>
KIsotropicVectorResult<T>
QuadIsotropicVectorOverK(NumberFieldOrder<T, Tint> const &ord,
                         FieldGram<T> const &G,
                         KIsotropicVectorOptions const &opt, std::ostream &os);

/*
  The nonzero x of O_K^k by increasing F(x_1) + ... + F(x_k), one of each
  pair +-x, given to f (which returns false to stop): the listings of the
  sum <= B for B = F(1) 2^j, each giving the x with a sum > B / 2. The
  function ends only when f stops it.
 */
template <typename T, typename Tint, typename Fcall>
void KForEachShortVector(NumberFieldOrder<T, Tint> const &ord, size_t k,
                         Fcall f, std::ostream &os) {
  NumberField<T> const &K = ord.field;
  int d = ord.deg;
  MyMatrix<T> QF = KFrobeniusForm(ord);
  int kd = UniversalScalarConversion<int, size_t>(k * d);
  MyMatrix<T> Q = ZeroMatrix<T>(kd, kd);
  for (size_t i = 0; i < k; i++) {
    int o = UniversalScalarConversion<int, size_t>(i * d);
    Q.block(o, o, d, d) = QF;
  }
  CVPSolver<T, Tint> solver(Q, os);
  MyVector<T> one = ord.to_e(EOne(K));
  T bound = one.dot(QF * one);
  std::optional<T> prev;
  while (true) {
    // one of each pair +-v (the solver may list v, -v or both)
    std::vector<MyVector<Tint>> l_vect;
    for (auto const &v : solver.at_most_norm_vectors(bound)) {
      if (IsZeroVector(v)) {
        continue;
      }
      MyVector<T> vt = UniversalVectorConversion<T, Tint>(v);
      if (prev && vt.dot(Q * vt) <= *prev) {
        continue;
      }
      int a = 0;
      while (v(a) == 0) {
        a++;
      }
      MyVector<Tint> w = (v(a) > 0) ? v : MyVector<Tint>(-v);
      if (std::find(l_vect.begin(), l_vect.end(), w) == l_vect.end()) {
        l_vect.push_back(w);
      }
    }
    for (auto const &w : l_vect) {
      std::vector<ElemE<T>> x =
          KVectorOfCoordinates(ord, UniversalVectorConversion<T, Tint>(w));
      if (!f(x)) {
        return;
      }
    }
    prev = bound;
    bound += bound;
  }
}

/*
  The rational s such that x s^2 is in O_K with a squarefree content (the
  gcd of its coordinates on e): x s^2 is x up to squares, and its height is
  less. The square factors of the content are those of a rational integer,
  found by factoring it.
 */
template <typename T, typename Tint>
T KSquareContentScale(NumberFieldOrder<T, Tint> const &ord, ElemE<T> const &x) {
  MyVector<T> a = ord.to_e(x);
  Tint den(1);
  for (int k = 0; k < ord.deg; k++) {
    den = LCMpair(den, UniversalScalarConversion<Tint, T>(GetDenominator(a(k))));
  }
  T den_T = UniversalScalarConversion<T, Tint>(den);
  Tint c(0);
  for (int k = 0; k < ord.deg; k++) {
    c = GcdPair(c, UniversalScalarConversion<Tint, T>(T(a(k) * den_T * den_T)));
  }
  Tint sq(1);
  for (auto const &[p, mult] : FactorsIntMap(T_abs(c))) {
    for (size_t e = 0; e < mult / 2; e++) {
      sq *= p;
    }
  }
  return den_T / UniversalScalarConversion<T, Tint>(sq);
}

// The diagonal Gram matrix <d_0, ..., d_{m-1}>.
template <typename T>
FieldGram<T> KDiagonalGram(std::vector<ElemE<T>> const &d,
                           NumberField<T> const &K) {
  FieldGram<T> G(d.size(), K);
  for (size_t i = 0; i < d.size(); i++) {
    G(i, i) = d[i];
  }
  return G;
}

/*
  The splitting of the isotropic space G (n >= 4, nondegenerate, with the
  Gram-Schmidt process gs without zero) described above. The vector on the
  basis of G.
 */
template <typename T, typename Tint>
KIsotropicVectorResult<T>
KIsotropicBySplitting(NumberFieldOrder<T, Tint> const &ord, FieldGram<T> const &G,
                      KGramSchmidt<T> const &gs,
                      KIsotropicVectorOptions const &opt, std::ostream &os) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  // the diagonal entries r_i s_i^2 on the basis of the s_i b*_i
  std::vector<T> scale;
  std::vector<ElemE<T>> r;
  for (auto const &x : gs.r) {
    T s_i = KSquareContentScale(ord, x);
    scale.push_back(s_i);
    r.push_back(EScale(s_i * s_i, x, K));
  }
  // the vector sum_i w_i s_i b*_i on the basis of G
  auto to_input = [&](std::vector<ElemE<T>> const &w) -> std::vector<ElemE<T>> {
    std::vector<ElemE<T>> v(n, EZero(K));
    for (size_t i = 0; i < n; i++) {
      if (EIsZero(w[i], K)) {
        continue;
      }
      ElemE<T> c = EScale(scale[i], w[i], K);
      for (size_t t = 0; t < n; t++) {
        v[t] = EAdd(v[t], EMul(c, gs.star[i][t], K), K);
      }
    }
    return v;
  };
  std::vector<ElemE<T>> d2(r.begin() + 2, r.end());
  Tint limit = QuadGeneraPrimeLimit<Tint>();
  KIsotropicVectorResult<T> res{{}, "split", false};
  size_t n_candidate = 0;
  auto f = [&](std::vector<ElemE<T>> const &x) -> bool {
    n_candidate++;
    if (opt.max_split_candidates && n_candidate > *opt.max_split_candidates) {
      res.too_long = true;
      return false;
    }
    ElemE<T> t = EAdd(EMul(r[0], EMul(x[0], x[0], K), K),
                      EMul(r[1], EMul(x[1], x[1], K), K), K);
    std::vector<ElemE<T>> w(n, EZero(K));
    if (EIsZero(t, K)) {
      // a zero of q_1
      w[0] = x[0];
      w[1] = x[1];
      res.method = "split[binary]";
      res.isotropic = to_input(w);
      return false;
    }
    // the primes of the existence test are bounded by QuadGeneraPrimeLimit
    // (a prime above it is a case not done there): such a t is skipped
    for (auto const &[ell, mult] : FactorsIntMap(
             UniversalScalarConversion<Tint, T>(KAbsNorm(t, K)))) {
      if (ell > limit) {
        return true;
      }
    }
    std::vector<ElemE<T>> d2t = d2;
    d2t.push_back(t);
    FieldGram<T> G2 = KDiagonalGram(d2t, K);
    QuadIsotropyResult e2 = QuadIsotropyOverK(ord, G2);
#ifdef DEBUG_QUADRATIC_ISOTROPIC_VECTOR
    os << "QIV: n=" << n << ", x of index " << n_candidate << " |N(t)|="
       << KAbsNorm(t, K) << ", Q_2: " << e2.reason << "\n";
#endif
    if (!e2.isotropic) {
      return true;
    }
    KIsotropicVectorResult<T> r2 = QuadIsotropicVectorOverK(ord, G2, opt, os);
    res.method = "split[" + r2.method + "]";
    if (!r2.isotropic) {
      // a bound of the sub-search reached (the space is isotropic)
      res.too_long = r2.too_long;
      return false;
    }
    std::vector<ElemE<T>> const &v2 = *r2.isotropic;
    if (EIsZero(v2[n - 2], K)) {
      // a zero of q_2
      for (size_t i = 2; i < n; i++) {
        w[i] = v2[i - 2];
      }
    } else {
      // q_1(x) = t = -q_2(y / z)
      ElemE<T> z_inv = EInv(v2[n - 2], K);
      w[0] = x[0];
      w[1] = x[1];
      for (size_t i = 2; i < n; i++) {
        w[i] = EMul(v2[i - 2], z_inv, K);
      }
    }
    res.isotropic = to_input(w);
    return false;
  };
  KForEachShortVector(ord, 2, f, os);
#ifdef SANITY_CHECK_QUADRATIC_ISOTROPIC_VECTOR
  if (res.isotropic) {
    bool nonzero = false;
    for (auto const &x : *res.isotropic) {
      nonzero |= !EIsZero(x, K);
    }
    if (!nonzero || !EIsZero(KEvaluateForm(G, *res.isotropic, K), K)) {
      std::cerr << "QIV: the splitting gives a vector that is not a zero\n";
      throw TerminalException{1};
    }
  }
#endif
  return res;
}

template <typename T, typename Tint>
KIsotropicVectorResult<T>
QuadIsotropicVectorOverK(NumberFieldOrder<T, Tint> const &ord,
                         FieldGram<T> const &G,
                         KIsotropicVectorOptions const &opt, std::ostream &os) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  if (!QuadIsotropyOverK(ord, G).isotropic) {
    return {{}, "anisotropic"};
  }
  KGramSchmidt<T> gs = KGramSchmidtOfGram(G, K);
  if (gs.i_zero < n) {
    return {gs.isotropic_coeff, "gram_schmidt"};
  }
  if (n == 2) {
    std::optional<std::vector<ElemE<T>>> v = KIsotropicFromReducedGram(ord, G);
#ifdef SANITY_CHECK_QUADRATIC_ISOTROPIC_VECTOR
    if (!v) {
      std::cerr << "QIV: an isotropic binary space without the vector\n";
      throw TerminalException{1};
    }
#endif
    return {v, "binary"};
  }
  KIndefiniteLLLOptions<T> lll_opt{KRounding::Closest, KSmallUnits(ord, os),
                                   KSmallMultipliers(ord, os), true};
  if (opt.use_lll) {
    KIsotropicSearch<T> search =
        KIndefiniteLLLRestarts(ord, G, lll_opt, opt.n_restart, opt.seed);
    if (search.isotropic) {
      return {search.isotropic, "lll"};
    }
  }
  if (n >= 4 && opt.use_split) {
    // one LLL run (it always ends) for a basis with Gram-Schmidt values of
    // balanced sizes, about |det|^(1/n), so that the values t are small
    KIndefiniteLLLResult<T> lll = KIndefiniteLLL(ord, G, lll_opt);
    std::optional<std::vector<ElemE<T>>> v = KIsotropicOfLLL(ord, lll);
    if (v) {
      return {v, "split_reduction"};
    }
    auto to_input = [&](std::vector<ElemE<T>> const &w) -> std::vector<ElemE<T>> {
      std::vector<ElemE<T>> u(n, EZero(K));
      for (size_t i = 0; i < n; i++) {
        for (size_t t = 0; t < n; t++) {
          u[t] = EAdd(u[t], EMul(w[i], lll.B(i, t), K), K);
        }
      }
      return u;
    };
    KGramSchmidt<T> gs_red = KGramSchmidtOfGram(lll.Gred, K);
    if (gs_red.i_zero < n) {
      return {to_input(gs_red.isotropic_coeff), "split_reduction"};
    }
    KIsotropicVectorResult<T> res =
        KIsotropicBySplitting(ord, lll.Gred, gs_red, opt, os);
    if (res.isotropic) {
      res.isotropic = to_input(*res.isotropic);
    }
    return res;
  }
  // the form scaled to be integral on O_K^n
  T m = KIntegralScale(ord, G);
  FieldGram<T> Gm = G.scaled(EScale(m, EOne(K), K), K);
  KModule<T> M{std::vector<KFracIdeal<T>>(n, IdentityMat<T>(ord.deg)),
               FieldGram<T>(n, K)};
  for (size_t i = 0; i < n; i++) {
    M.B(i, i) = EOne(K);
  }
  if (opt.use_minimization) {
    M = KMinimizeAtOddPrimes(ord, Gm, os);
  }
  // a vector on the b_i to the basis of G
  auto to_input = [&](std::vector<ElemE<T>> const &w) -> std::vector<ElemE<T>> {
    std::vector<ElemE<T>> v(n, EZero(K));
    for (size_t i = 0; i < n; i++) {
      for (size_t t = 0; t < n; t++) {
        v[t] = EAdd(v[t], EMul(w[i], M.B(i, t), K), K);
      }
    }
    return v;
  };
  if (opt.use_legendre && n == 3) {
    M = KLegendreAtOddPrimes(ord, Gm, M, os);
  }
  if (opt.use_minimized_lll) {
    FieldGram<T> Gb = KGramOnRows(Gm, M.B, K);
    KIsotropicSearch<T> search = KIndefiniteLLLRestarts(
        ord, Gb, M.ideals, lll_opt, opt.n_restart, opt.seed);
    if (search.isotropic) {
      return {to_input(*search.isotropic), "minimized_lll"};
    }
  }
  KEnumerationResult<T> en =
      KIsotropicByEnumeration(ord, Gm, M, opt.max_enumerated, os);
  return {en.isotropic, "enumeration", en.too_long};
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICISOTROPICVECTOR_H_
// clang-format on
