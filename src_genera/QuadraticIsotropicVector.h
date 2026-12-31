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
  5. The enumeration: on the module of 4 reduced by one LLL run, the
     vectors c of the coefficient lattice a_1 + ... + a_n (a Z-lattice of rank
     n d) by increasing F(c) = sum_i ||M_{c_i}||_F^2, the bound doubled, until
     q(c) = 0. As the space is isotropic and the sets of bounded F are
     finite and exhaust the lattice, this ends: it is the step that makes the
     algorithm correct. By the theorems on the small zeros of quadratic forms
     (Cassels over Q, Raghavan over number fields), a zero exists of height
     bounded by a power of the height of the form, which the minimization
     and the reduction make small.
  The dyadic primes are not minimized: what is left of the determinant there
  depends only on K, and costs time, not correctness.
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
  // the local basis beta_i = gamma_i b_i at P, v_P(gamma_i) = v_P(a_i)
  std::vector<std::vector<ElemE<T>>> beta;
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
    beta.push_back(bi);
  }
  auto bil = [&](std::vector<ElemE<T>> const &x,
                 std::vector<ElemE<T>> const &y) -> ElemE<T> {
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
  };
  FqMat H(n, std::vector<FqElt>(n));
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < n; j++) {
      H[i][j] = KResidueAtPrime(ord, l_prime, i_P, bil(beta[i], beta[j]));
    }
  }
  FqMat R = FqLeftKernel(H, n, F);
  if (R.empty()) {
    return {};
  }
  // the lifts of the radical, and the form B / u on them (u a uniformizer)
  std::vector<std::vector<ElemE<T>>> lift;
  for (auto const &row : R) {
    std::vector<ElemE<T>> x(n, EZero(K));
    for (size_t i = 0; i < n; i++) {
      if (EIsZero(row[i], F)) {
        continue;
      }
      ElemE<T> c = KLiftResidue(ord, P, row[i]);
      for (size_t t = 0; t < n; t++) {
        x[t] = EAdd(x[t], EMul(c, beta[i][t], K), K);
      }
    }
    lift.push_back(x);
  }
  ElemE<T> u_inv = EInv(ord.to_theta(UniversalVectorConversion<T, Tint>(
                            PrimeIdealUniformizer<T, Tint>(l_prime, i_P))),
                        K);
  size_t s = R.size();
  FqMat S(s, std::vector<FqElt>(s));
  for (size_t a = 0; a < s; a++) {
    for (size_t b = 0; b < s; b++) {
      S[a][b] = KResidueAtPrime(ord, l_prime, i_P,
                                EMul(bil(lift[a], lift[b]), u_inv, K));
    }
  }
  std::optional<std::vector<FqElt>> z = FqIsotropicVector(S, F);
  if (!z) {
    return {};
  }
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
  int d = ord.deg;
  KFracIdeal<T> Pinv = KFracIdealInverse(
      ord, KFracIdeal<T>(UniversalMatrixConversion<T, Tint>(P.ideal)));
  MyMatrix<T> Z = KZBasisOfModule(ord, M);
  MyMatrix<T> Zy(d, Z.cols());
  for (int r = 0; r < d; r++) {
    ElemE<T> g = ord.to_theta(MyVector<T>(GetMatrixRow(Pinv, r)));
    std::vector<ElemE<T>> gy(n);
    for (size_t t = 0; t < n; t++) {
      gy[t] = EMul(g, y[t], K);
    }
    MyVector<T> v = KVectorCoordinates(ord, gy);
    for (int c = 0; c < Z.cols(); c++) {
      Zy(r, c) = v(c);
    }
  }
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
  The enumeration of 5: the vectors of the module of the LLL result lll
  (on the basis of G) by increasing F of their coefficients, until a zero
  of G. max_enumerated bounds the number of vectors tried (none: no bound,
  the search ends as the space is isotropic). The vector on the basis of G.
 */
template <typename T> struct KEnumerationResult {
  std::optional<std::vector<ElemE<T>>> isotropic;
  size_t n_enumerated;
  bool too_long;
};

template <typename T, typename Tint>
KEnumerationResult<T>
KIsotropicByEnumeration(NumberFieldOrder<T, Tint> const &ord,
                        KIndefiniteLLLResult<T> const &lll,
                        std::optional<size_t> const &max_enumerated,
                        std::ostream &os) {
  NumberField<T> const &K = ord.field;
  FieldGram<T> const &Gr = lll.Gred;
  size_t n = Gr.n;
  int d = ord.deg;
  std::vector<KFracIdeal<T>> ideals = lll.ideals;
  if (ideals.empty()) {
    ideals.assign(n, IdentityMat<T>(d));
  }
  MyMatrix<T> QF = KFrobeniusForm(ord);
  int nd = UniversalScalarConversion<int, size_t>(n * d);
  MyMatrix<T> Q = ZeroMatrix<T>(nd, nd);
  for (size_t i = 0; i < n; i++) {
    int o = UniversalScalarConversion<int, size_t>(i * d);
    Q.block(o, o, d, d) = ideals[i] * QF * ideals[i].transpose();
  }
  CVPSolver<T, Tint> solver(Q, os);
  KEnumerationResult<T> res{{}, 0, false};
  // the least diagonal value, the first bound
  T bound = Q(0, 0);
  for (int i = 1; i < nd; i++) {
    bound = std::min(bound, Q(i, i));
  }
  while (true) {
    auto f_ins = [&](MyVector<Tint> const &z, [[maybe_unused]] T const &norm)
        -> bool {
      res.n_enumerated++;
      if (max_enumerated && res.n_enumerated > *max_enumerated) {
        res.too_long = true;
        return false;
      }
      std::vector<ElemE<T>> c(n);
      for (size_t i = 0; i < n; i++) {
        MyVector<T> zi(d);
        for (int a = 0; a < d; a++) {
          zi(a) = UniversalScalarConversion<T, Tint>(z(i * d + a));
        }
        c[i] = ord.to_theta(MyVector<T>(ideals[i].transpose() * zi));
      }
      if (!EIsZero(KEvaluateForm(Gr, c, K), K)) {
        return true;
      }
      std::vector<ElemE<T>> v(n, EZero(K));
      for (size_t i = 0; i < n; i++) {
        for (size_t t = 0; t < n; t++) {
          v[t] = EAdd(v[t], EMul(c[i], lll.B(i, t), K), K);
        }
      }
      res.isotropic = v;
      return false;
    };
    solver.at_most_norm_vectors_f(bound, f_ins);
    if (res.isotropic || res.too_long) {
      return res;
    }
#ifdef DEBUG_QUADRATIC_ISOTROPIC_VECTOR
    os << "QIV: no zero of F <= " << bound << ", " << res.n_enumerated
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
  bool use_minimized_lll = true;
  // the runs of the LLL in random bases
  size_t n_restart = 8;
  uint64_t seed = 1;
  // the bound on the vectors of the enumeration (none: no bound)
  std::optional<size_t> max_enumerated = {};
};

// The vector (on the basis of G) and the step that found it: anisotropic
// (no vector), gram_schmidt, binary, lll, minimized_lll, enumeration;
// too_long when the enumeration reached its bound.
template <typename T> struct KIsotropicVectorResult {
  std::optional<std::vector<ElemE<T>>> isotropic;
  std::string method;
  bool too_long = false;
};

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
  FieldGram<T> Gb = KGramOnRows(Gm, M.B, K);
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
  if (opt.use_minimized_lll) {
    KIsotropicSearch<T> search = KIndefiniteLLLRestarts(
        ord, Gb, M.ideals, lll_opt, opt.n_restart, opt.seed);
    if (search.isotropic) {
      return {to_input(*search.isotropic), "minimized_lll"};
    }
  }
  KIndefiniteLLLResult<T> lll = KIndefiniteLLL(ord, Gb, M.ideals, lll_opt);
  if (lll.isotropic) {
    return {to_input(*lll.isotropic), "enumeration"};
  }
  KEnumerationResult<T> en =
      KIsotropicByEnumeration(ord, lll, opt.max_enumerated, os);
  if (!en.isotropic) {
    return {{}, "enumeration", en.too_long};
  }
  return {to_input(*en.isotropic), "enumeration"};
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICISOTROPICVECTOR_H_
// clang-format on
