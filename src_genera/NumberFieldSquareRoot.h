// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_NUMBERFIELDSQUAREROOT_H_
#define SRC_GENERA_NUMBERFIELDSQUAREROOT_H_

// clang-format off
#include "NumberFieldOrder.h"
#include "ScalarPolynomialModQ.h"
#include "ArithmeticFunctions.h"
#include "quadratic_residue.h"
#include "ExceptionsFunc.h"
#include "MAT_MatrixInverse.h"
#include <cstddef>
#include <iostream>
#include <optional>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_NUMBER_FIELD_SQUARE_ROOT
#endif

/*
  The square root in O_K of an element y of O_K (coordinates on the basis
  e of NumberFieldOrder.h), if y is a square in K: the s of O_K with
  s^2 = y (O_K is integrally closed, so a square root in K is in O_K).

  The method is a p-adic lifting at a prime p that splits completely:
  - p is odd, does not divide N(y), nor the denominators of the basis e on
    the powers of theta (so the coordinates on the powers of theta of the
    elements of O_K are p-integral), and Phi modulo p is a product of n =
    [K : Q] distinct linear factors. Such primes have the positive
    density 1 / |Gal| (Chebotarev), so the search by increasing p ends.
  - The roots r_1, ..., r_n of Phi modulo p are the images of theta by the
    n homomorphisms O_K -> F_p. If y is a square, each y(r_i) is a square
    modulo p; a non residue proves that y is not a square.
  - The roots and the square roots S_i of y(R_i) are lifted modulo
    M = p^k by Newton's iteration. A square root s of y has
    s(R_i) = eps_i S_i modulo M for signs eps_i, and s is the
    interpolation polynomial of these values in theta, which is converted
    to the basis e. With s and -s, the 2^(n-1) choices eps_1 = 1 are
    tried, and a candidate is accepted only when s^2 = y exactly.
  - k makes M > 2 B, B a bound on the coordinates of s on e, so that the
    candidate of the right signs is s itself (the symmetric residues):
    with the dual basis e*_a of the trace form Tr(x y), the coordinate
    s_a is Tr(s e*_a), and by Cauchy-Schwarz on the n embeddings sigma,
      |s_a| <= sqrt(T2(s) T2(e*_a)),  T2(x) = sum |sigma(x)|^2,
    with T2(s) = sum |sigma(y)| <= n ||M_y|| and T2(e*_a) <= n ||M_e*_a||^2,
    ||.|| the maximum of the row sums of the absolute values of the
    multiplication matrix, which bounds the absolute values of its
    eigenvalues sigma(x). So |s_a| <= n ||M_e*_a|| sqrt(||M_y||).
  The cost is the 2^(n-1) candidates; the degree is limited to
  NUMBER_FIELD_SQUARE_ROOT_MAX_DEGREE.

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Section 3.5.1, the Hensel lifting; Section 4.3, the
    norms and the traces)
 */

// The largest degree [K : Q] of the square roots: 2^19 candidates of
// n^2 operations each at most, a few seconds, chosen so that a binary form
// over a field of any degree met in practice is decided.
inline constexpr int NUMBER_FIELD_SQUARE_ROOT_MAX_DEGREE = 20;

// The rational q (of denominator prime to M) modulo M, in [0, M).
template <typename T, typename Tint>
Tint NumberFieldResidueOfRational(T const &q, Tint const &M) {
  Tint num = UniversalScalarConversion<Tint, T>(GetNumerator(q));
  Tint den = UniversalScalarConversion<Tint, T>(GetDenominator(q));
  return ResInt(num * mod_inv(ResInt(den, M), M), M);
}

// sum_k x[k] r^k modulo M, the x[k] rationals of denominators prime to M.
template <typename T, typename Tint>
Tint NumberFieldEvalModulo(ElemE<T> const &x, Tint const &r, Tint const &M) {
  Tint val(0);
  for (size_t k = x.size(); k-- > 0;) {
    val = ResInt(val * r + NumberFieldResidueOfRational(x[k], M), M);
  }
  return val;
}

// The upper bound of the absolute values of the coordinates on e of a
// square root of y: n ||M_e*_a|| sqrt(||M_y||) rounded up, maximum over a.
template <typename T, typename Tint>
Tint NumberFieldSquareRootBound(NumberFieldOrder<T, Tint> const &ord,
                                MyVector<Tint> const &y) {
  int n = ord.deg;
  auto f_row_norm = [&](MyMatrix<T> const &A) -> T {
    T best(0);
    for (int i = 0; i < n; i++) {
      T sum(0);
      for (int j = 0; j < n; j++) {
        sum += T_abs(A(i, j));
      }
      if (sum > best) {
        best = sum;
      }
    }
    return best;
  };
  // the trace form Tr(e_a e_b), its inverse gives the dual basis
  MyMatrix<T> G(n, n);
  for (int a = 0; a < n; a++) {
    for (int b = 0; b < n; b++) {
      MyVector<Tint> ea = ZeroVector<Tint>(n), eb = ZeroVector<Tint>(n);
      ea(a) = 1;
      eb(b) = 1;
      G(a, b) = UniversalScalarConversion<T, Tint>(
          ord.trace_of(EMul(ea, eb, ord)));
    }
  }
  MyMatrix<T> Ginv = Inverse(G);
  T norm_y = f_row_norm(UniversalMatrixConversion<T, Tint>(ord.mult_matrix(y)));
  Tint sqrt_norm_y = IntegerSquareRoot(
                         UniversalCeilScalarInteger<Tint, T>(norm_y)) + 1;
  T best(0);
  for (int a = 0; a < n; a++) {
    MyMatrix<T> Mdual = ZeroMatrix<T>(n, n);
    for (int b = 0; b < n; b++) {
      if (Ginv(a, b) != 0) {
        Mdual += Ginv(a, b) * UniversalMatrixConversion<T, Tint>(ord.mult[b]);
      }
    }
    T val = f_row_norm(Mdual);
    if (val > best) {
      best = val;
    }
  }
  T n_T = UniversalScalarConversion<T, int>(n);
  return UniversalCeilScalarInteger<Tint, T>(n_T * best) * sqrt_norm_y;
}

/*
  The roots modulo p of Phi when Phi modulo p is a product of distinct
  linear factors, nothing otherwise.
 */
template <typename Tint>
std::optional<std::vector<Tint>> NumberFieldSplitRoots(PolyZ<Tint> const &Phi,
                                                       Tint const &p) {
  PolyRingQ R = MakePolyRingQ(UniversalScalarConversion<T_small_prime, Tint>(p));
  PolyQ f = PolyReduceSigned(Phi, R);
  std::vector<Tint> roots;
  for (auto const &fac : FactorModQWithMultiplicity(f, R)) {
    if (fac.mult != 1 || fac.factor.degree() != 1) {
      return {};
    }
    // the monic factor x + c, of root -c
    Tint c = UniversalScalarConversion<Tint, T_residue>(fac.factor.c[0]);
    roots.push_back(ResInt(Tint(-c), p));
  }
  if (UniversalScalarConversion<int, size_t>(roots.size()) + 1 !=
      UniversalScalarConversion<int, size_t>(Phi.size())) {
    return {};
  }
  return roots;
}

template <typename T, typename Tint>
std::optional<MyVector<Tint>>
NumberFieldSquareRoot(NumberFieldOrder<T, Tint> const &ord,
                      MyVector<Tint> const &y) {
  int n = ord.deg;
  if (IsZeroVector(y)) {
    return y;
  }
  // N(s^2) = N(s)^2
  Tint norm = DeterminantMat(ord.mult_matrix(y));
  if (norm < 0) {
    return {};
  }
  Tint sqrt_norm = IntegerSquareRoot(norm);
  if (sqrt_norm * sqrt_norm != norm) {
    return {};
  }
  if (n == 1) {
    Tint r = IntegerSquareRoot(y(0));
    if (r * r != y(0)) {
      return {};
    }
    MyVector<Tint> s = ZeroVector<Tint>(1);
    s(0) = r;
    return s;
  }
  if (n > NUMBER_FIELD_SQUARE_ROOT_MAX_DEGREE) {
    std::cerr << "NFSQRT: the square root in a number field of degree " << n
              << " > " << NUMBER_FIELD_SQUARE_ROOT_MAX_DEGREE
              << " is not done\n";
    throw TerminalException{1};
  }
  // the denominators of the basis e on the powers of theta
  Tint den(1);
  for (int a = 0; a < n; a++) {
    for (int k = 0; k < n; k++) {
      den = LCMpair(den, UniversalScalarConversion<Tint, T>(
                             GetDenominator(ord.basis_theta(a, k))));
    }
  }
  PolyZ<Tint> Phi = UniversalStdVectorScalarConversion<Tint, typename NumberField<T>::Tint>(ord.field.Phi);
  ElemE<T> y_theta = ord.to_theta(UniversalVectorConversion<T, Tint>(y));
  Tint p(3);
  std::vector<Tint> roots;
  while (true) {
    if (IsPrime(p) && ResInt(den, p) != 0 && ResInt(norm, p) != 0) {
      std::optional<std::vector<Tint>> opt = NumberFieldSplitRoots(Phi, p);
      if (opt) {
        roots = std::move(*opt);
        break;
      }
    }
    p += 2;
  }
  // the residue test modulo p
  std::vector<Tint> S;
  for (auto const &r : roots) {
    Tint c = NumberFieldEvalModulo(y_theta, r, p);
    std::optional<Tint> opt = find_quadratic_residue(c, p);
    if (!opt) {
      return {};
    }
    S.push_back(*opt);
  }
  // the precision M = p^k > 2 B
  Tint B = NumberFieldSquareRootBound(ord, y);
  Tint M = p;
  while (!(M > 2 * B)) {
    M *= p;
  }
  // Newton's lifting of the roots of Phi and of the square roots
  auto f_eval_phi = [&](Tint const &r) -> Tint {
    Tint val(0);
    for (size_t k = Phi.size(); k-- > 0;) {
      val = ResInt(val * r + Phi[k], M);
    }
    return val;
  };
  auto f_eval_dphi = [&](Tint const &r) -> Tint {
    Tint val(0);
    for (size_t k = Phi.size(); k-- > 1;) {
      val = ResInt(val * r + Phi[k] * UniversalScalarConversion<Tint, size_t>(k), M);
    }
    return val;
  };
  std::vector<Tint> R(n), V(n);
  for (int i = 0; i < n; i++) {
    Tint r = roots[i];
    while (f_eval_phi(r) != 0) {
      r = ResInt(r - f_eval_phi(r) * mod_inv(f_eval_dphi(r), M), M);
    }
    Tint c = NumberFieldEvalModulo(y_theta, r, M);
    Tint s = S[i];
    while (ResInt(s * s - c, M) != 0) {
      s = ResInt(s - (s * s - c) * mod_inv(ResInt(Tint(2 * s), M), M), M);
    }
    R[i] = r;
    V[i] = s;
  }
  // the Lagrange basis L_i(theta) = prod_{j != i} (theta - R_j) / (R_i - R_j)
  // modulo M, on the powers of theta, times V_i
  std::vector<std::vector<Tint>> L(n);
  for (int i = 0; i < n; i++) {
    std::vector<Tint> poly{Tint(1)};
    Tint denom(1);
    for (int j = 0; j < n; j++) {
      if (j == i) {
        continue;
      }
      std::vector<Tint> next(poly.size() + 1, Tint(0));
      for (size_t k = 0; k < poly.size(); k++) {
        next[k + 1] = ResInt(next[k + 1] + poly[k], M);
        next[k] = ResInt(next[k] - poly[k] * R[j], M);
      }
      poly = std::move(next);
      denom = ResInt(denom * (R[i] - R[j]), M);
    }
    Tint fac = ResInt(V[i] * mod_inv(denom, M), M);
    for (auto &c : poly) {
      c = ResInt(c * fac, M);
    }
    L[i] = std::move(poly);
  }
  MyMatrix<Tint> Binv = UniversalMatrixConversion<Tint, T>(ord.basis_theta_inv);
  // the candidates by a Gray code on eps_1, ..., eps_{n-1} (eps_0 = 1)
  std::vector<Tint> f(n, Tint(0));
  std::vector<int> eps(n, 1);
  for (int i = 0; i < n; i++) {
    for (int k = 0; k < n; k++) {
      f[k] = ResInt(f[k] + L[i][k], M);
    }
  }
  uint64_t n_cand = uint64_t(1) << (n - 1);
  for (uint64_t iter = 0; iter < n_cand; iter++) {
    if (iter > 0) {
      // the bit that changes in the Gray code
      int i = 1 + __builtin_ctzll(iter);
      eps[i] = -eps[i];
      for (int k = 0; k < n; k++) {
        f[k] = ResInt(f[k] + 2 * eps[i] * L[i][k], M);
      }
    }
    MyVector<Tint> s = ZeroVector<Tint>(n);
    bool small = true;
    for (int a = 0; a < n && small; a++) {
      Tint x(0);
      for (int k = 0; k < n; k++) {
        x += f[k] * Binv(k, a);
      }
      x = ResInt(x, M);
      if (2 * x > M) {
        x -= M;
      }
      if (T_abs(x) > B) {
        small = false;
      }
      s(a) = x;
    }
    if (small && EMul(s, s, ord) == y) {
      return s;
    }
  }
  return {};
}

// clang-format off
#endif  // SRC_GENERA_NUMBERFIELDSQUAREROOT_H_
// clang-format on
