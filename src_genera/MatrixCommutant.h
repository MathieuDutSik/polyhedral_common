// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MATRIXCOMMUTANT_H_
#define SRC_GENERA_MATRIXCOMMUTANT_H_

// clang-format off
#include "MatrixUtilities.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "MAT_MatrixModPrime.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

/*
  The commutants of a list of k x k matrices: the Y with Y C = C Y for the
  C of the list, possibly with Y^T B + B Y = 0 (skew-adjoint for the form
  B) or Y^T A = A Y (self-adjoint for A), as lattices of integral matrices
  or as rational spaces.

  The conditions are linear in the entries of Y, flattened at u k + v (as
  FlattenMatrices): a matrix with k^2 rows (the unknowns) and one column
  per condition, so that the commutant is the kernel {x : x Eq = 0}.
 */

// The conditions (Y C - C Y)(u, v) = sum_w Y(u, w) C(w, v) - C(u, w) Y(w, v)
// for the C of gens, gen by gen, (u, v) in the lexicographic order.
template <typename T>
MyMatrix<T> CommutantConditions(std::vector<MyMatrix<T>> const &gens, int k) {
  int kk = k * k;
  MyMatrix<T> Eq = ZeroMatrix<T>(kk, kk * UniversalScalarConversion<int, size_t>(gens.size()));
  int col = 0;
  for (auto const &C : gens) {
    for (int u = 0; u < k; u++) {
      for (int v = 0; v < k; v++) {
        for (int w = 0; w < k; w++) {
          Eq(u * k + w, col) += C(w, v);
          Eq(w * k + v, col) -= C(u, w);
        }
        col++;
      }
    }
  }
  return Eq;
}

// The conditions (Y^T B + sign B Y)(u, v) = sum_w Y(w, u) B(w, v) + sign
// B(u, w) Y(w, v): sign = 1 for the skew-adjoint Y, -1 for the
// self-adjoint ones.
template <typename T>
MyMatrix<T> AdjointConditions(MyMatrix<T> const &B, int sign) {
  int k = B.rows();
  int kk = k * k;
  MyMatrix<T> Eq = ZeroMatrix<T>(kk, kk);
  int col = 0;
  for (int u = 0; u < k; u++) {
    for (int v = 0; v < k; v++) {
      for (int w = 0; w < k; w++) {
        Eq(w * k + u, col) += B(w, v);
        Eq(w * k + v, col) += UniversalScalarConversion<T, int>(sign) * B(u, w);
      }
      col++;
    }
  }
  return Eq;
}

// The columns of E1 then those of E2.
template <typename T>
MyMatrix<T> ConcatenateConditions(MyMatrix<T> const &E1, MyMatrix<T> const &E2) {
  MyMatrix<T> Eq(E1.rows(), E1.cols() + E2.cols());
  Eq.leftCols(E1.cols()) = E1;
  Eq.rightCols(E2.cols()) = E2;
  return Eq;
}

/*
  A Z-basis (rows) of the integer x with x Eq = 0, for the commutant
  systems: many unknowns (k^2), many more conditions than their rank, and
  a kernel of small dimension. The integral elimination of the whole
  system suffers from the growth of the coefficients, so the kernel is
  found modulo p and lifted:
  - the reduced echelon form modulo p of the conditions independent
    modulo p (ColumnRankProfileModPrime), giving the kernel basis K with
    the identity on the free unknowns;
  - its entries as fractions by rational reconstruction, and K Eq = 0
    checked exactly. The rank over Q is at least the rank modulo p, so the
    rational kernel has dimension at most that of K, and K, of full rank,
    spans it;
  - the saturation: the integer points of span_Q(K) are the y K with y
    integral (the coordinates on the free unknowns) and y K integral, that
    is y (D K) = 0 modulo the common denominator D of K, one column at a
    time on a basis of the y found so far.
  When the reconstruction fails or does not check, the integral
  elimination of the full system, which is also the comparison under
  SANITY_CHECK_MATRIX_COMMUTANT_EXTENSIVE for the small systems.
 */
template <typename Tint>
MyMatrix<Tint> IntegralKernelOfConditions(MyMatrix<Tint> const &Eq) {
  int N = Eq.rows();
  int n_cond = Eq.cols();
  // a prime below 2^31, so that the reconstruction below works in int64_t
  T_small_prime const p = 2147483629;
  PrimeField const F_p{p};
  auto fallback = [&]() -> MyMatrix<Tint> {
    return NullspaceIntTrMat(Eq.transpose());
  };
  std::vector<int> cols = ColumnRankProfileModPrime(Eq);
  int r = UniversalScalarConversion<int, size_t>(cols.size());
  // the reduced echelon form modulo p of the selected conditions (rows)
  ModMatrix A(r, N);
  for (int j = 0; j < r; j++) {
    for (int i = 0; i < N; i++) {
      A(j, i) = ResModOf(Eq(i, cols[j]), p);
    }
  }
  RowSpaceModP rs = ComputeRowSpaceModP(std::move(A), p);
  ModMatrix const &E = rs.basis;
  std::vector<int> pivcol(rs.pivots.begin(), rs.pivots.end());
  std::vector<bool> is_pivot(N, false);
  for (int col : pivcol) {
    is_pivot[col] = true;
  }
  std::vector<int> freecol;
  for (int u = 0; u < N; u++) {
    if (!is_pivot[u]) {
      freecol.push_back(u);
    }
  }
  int d = UniversalScalarConversion<int, size_t>(freecol.size());
  if (d == 0) {
    return MyMatrix<Tint>(0, N);
  }
  // the fractions num / den with |num|, den at most bound = floor(sqrt(p /
  // 2)) from a residue, unique when they exist
  int64_t const bound = 32767;
  struct Fraction {
    int64_t num;
    int64_t den;
  };
  auto reconstruct = [&](T_residue a) -> std::optional<Fraction> {
    int64_t r0 = ResToSigned(p), r1 = ResToSigned(a), t0 = 0, t1 = 1;
    while (r1 > bound) {
      int64_t q = r0 / r1;
      int64_t r2 = r0 - q * r1;
      int64_t t2 = t0 - q * t1;
      r0 = r1;
      r1 = r2;
      t0 = t1;
      t1 = t2;
    }
    if (t1 == 0 || t1 > bound || t1 < -bound) {
      return {};
    }
    if (t1 < 0) {
      return Fraction{-r1, -t1};
    }
    return Fraction{r1, t1};
  };
  // K(f, pivcol[i]) = -E[i][freecol[f]], K(f, freecol[f]) = 1
  std::vector<std::vector<Fraction>> Kfrac(d, std::vector<Fraction>(pivcol.size()));
  Tint D(1);
  for (int f = 0; f < d; f++) {
    for (size_t i = 0; i < pivcol.size(); i++) {
      T_residue a = ENeg(E(UniversalScalarConversion<int, size_t>(i), freecol[f]), F_p);
      std::optional<Fraction> opt = reconstruct(a);
      if (!opt) {
        return fallback();
      }
      Kfrac[f][i] = *opt;
      Tint den = UniversalScalarConversion<Tint, int64_t>(opt->den);
      D = LCMpair(D, den);
    }
  }
  MyMatrix<Tint> KD = ZeroMatrix<Tint>(d, N);
  for (int f = 0; f < d; f++) {
    KD(f, freecol[f]) = D;
    for (size_t i = 0; i < pivcol.size(); i++) {
      auto const &[num, den] = Kfrac[f][i];
      if (num != 0) {
        Tint num_T = UniversalScalarConversion<Tint, int64_t>(num);
        Tint den_T = UniversalScalarConversion<Tint, int64_t>(den);
        KD(f, pivcol[i]) = num_T * (D / den_T);
      }
    }
  }
  // KD Eq = 0, by the nonzero entries of the columns of Eq
  for (int c = 0; c < n_cond; c++) {
    std::vector<int> nz;
    for (int i = 0; i < N; i++) {
      if (Eq(i, c) != 0) {
        nz.push_back(i);
      }
    }
    for (int f = 0; f < d; f++) {
      Tint s(0);
      for (int i : nz) {
        s += KD(f, i) * Eq(i, c);
      }
      if (s != 0) {
        return fallback();
      }
    }
  }
  if (D == 1) {
    return KD;
  }
  // a basis B (rows) of the y in Z^d with y KD = 0 modulo D, one column
  // at a time: the values v = B c modulo D brought to (g, 0, ..., 0) by
  // unimodular row operations (Euclid), then the row of g multiplied by
  // D / g
  MyMatrix<Tint> B = IdentityMat<Tint>(d);
  for (int u = 0; u < N; u++) {
    if (!is_pivot[u]) {
      // the column of a free unknown is D times a unit vector
      continue;
    }
    std::vector<Tint> v(d);
    bool all_zero = true;
    for (int i = 0; i < d; i++) {
      Tint s(0);
      for (int f = 0; f < d; f++) {
        if (B(i, f) != 0 && KD(f, u) != 0) {
          s += B(i, f) * KD(f, u);
        }
      }
      v[i] = ResInt(s, D);
      if (v[i] != 0) {
        all_zero = false;
      }
    }
    if (all_zero) {
      continue;
    }
    int i0 = -1;
    for (int i = 0; i < d; i++) {
      if (v[i] == 0) {
        continue;
      }
      if (i0 == -1) {
        i0 = i;
        continue;
      }
      // Euclid on (v[i0], v[i]), the same operations on the rows
      while (v[i] != 0) {
        Tint q = QuoInt(v[i0], v[i]);
        for (int f = 0; f < d; f++) {
          B(i0, f) -= q * B(i, f);
        }
        v[i0] -= q * v[i];
        std::swap(v[i0], v[i]);
        B.row(i0).swap(B.row(i));
      }
    }
    Tint g = GcdPair(v[i0], D);
    Tint mult = D / g;
    for (int f = 0; f < d; f++) {
      B(i0, f) *= mult;
    }
  }
  MyMatrix<Tint> res = B * KD;
  for (int r2 = 0; r2 < res.rows(); r2++) {
    for (int u = 0; u < N; u++) {
      res(r2, u) /= D;
    }
  }
  // the kernel again by the integral elimination: expensive
#ifdef SANITY_CHECK_MATRIX_COMMUTANT_EXTENSIVE
  std::cerr << "COMMUTANT: SANITY_CHECK_MATRIX_COMMUTANT_EXTENSIVE\n";
  // the integral elimination only for at most 400 unknowns (k <= 20)
  if (N <= 400) {
    MyMatrix<Tint> ref = fallback();
    if (ComputeRowHermiteNormalForm(ref).second !=
        ComputeRowHermiteNormalForm(res).second) {
      std::cerr << "COMMUTANT: IntegralKernelOfConditions differs from the "
                   "integral elimination\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "COMMUTANT: SANITY_CHECK_MATRIX_COMMUTANT_EXTENSIVE, done\n";
#endif
  return res;
}

/*
  A Z-basis of the integral Y with Y C = C Y for the C of gens (integral
  matrices) and, when B_skew is given, Y^T B + B Y = 0, by
  IntegralKernelOfConditions.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>>
IntegralCommutant(std::vector<MyMatrix<T>> const &gens, int k,
                  std::optional<MyMatrix<T>> const &B_skew = {}) {
  std::vector<MyMatrix<Tint>> gens_i;
  for (auto const &C : gens) {
    gens_i.push_back(UniversalMatrixConversion<Tint, T>(C));
  }
  MyMatrix<Tint> Eq = CommutantConditions(gens_i, k);
  if (B_skew) {
    Eq = ConcatenateConditions(
        Eq, AdjointConditions(UniversalMatrixConversion<Tint, T>(*B_skew), 1));
  }
  MyMatrix<Tint> ker = IntegralKernelOfConditions(Eq);
  return UnflattenMatrices(MyMatrix<T>(UniversalMatrixConversion<T, Tint>(ker)), k);
}

// A basis of the rational Y with Y C = C Y for the C of gens: the
// nullspace from the reduced echelon form, which does not depend on the
// order or the signs of the conditions.
template <typename T>
std::vector<MyMatrix<T>> RationalCommutant(std::vector<MyMatrix<T>> const &gens,
                                           int k) {
  return UnflattenMatrices(NullspaceMat(CommutantConditions(gens, k)), k);
}

/*
  The center of the algebra spanned by the k x k matrices of basis: the
  x with sum_i x_i basis[i] commuting with every basis[j]. The conditions
  are one row per i, the entries of basis[i] basis[j] - basis[j] basis[i]
  at j k^2 + u k + v, so that the center is {x : x Eq = 0}.
 */
template <typename T>
MyMatrix<T> CenterConditions(std::vector<MyMatrix<T>> const &basis) {
  int d = UniversalScalarConversion<int, size_t>(basis.size());
  int k = basis[0].rows();
  int kk = k * k;
  MyMatrix<T> Eq(d, kk * d);
  for (int i = 0; i < d; i++) {
    for (int j = 0; j < d; j++) {
      MyMatrix<T> C = basis[i] * basis[j] - basis[j] * basis[i];
      for (int u = 0; u < k; u++) {
        for (int v = 0; v < k; v++) {
          Eq(i, j * kk + u * k + v) = C(u, v);
        }
      }
    }
  }
  return Eq;
}

// The matrices sum_i ker(t, i) basis[i], one for each row t of ker.
template <typename T, typename Tker>
std::vector<MyMatrix<T>> CombinationsOfBasis(MyMatrix<Tker> const &ker,
                                             std::vector<MyMatrix<T>> const &basis) {
  int k = basis[0].rows();
  std::vector<MyMatrix<T>> res;
  for (int t = 0; t < ker.rows(); t++) {
    MyMatrix<T> Z = ZeroMatrix<T>(k, k);
    for (size_t i = 0; i < basis.size(); i++) {
      Z += UniversalScalarConversion<T, Tker>(ker(t, UniversalScalarConversion<int, size_t>(i))) * basis[i];
    }
    res.push_back(std::move(Z));
  }
  return res;
}

// A Q-basis of the center of the Q-span of basis (reduced echelon form).
template <typename T>
std::vector<MyMatrix<T>> CenterOfSpan(std::vector<MyMatrix<T>> const &basis) {
  return CombinationsOfBasis(NullspaceMat(CenterConditions(basis)), basis);
}

// A Z-basis of the center of the Z-span of basis: the integral x.
template <typename T, typename Tint>
std::vector<MyMatrix<T>>
IntegralCenterOfSpan(std::vector<MyMatrix<T>> const &basis) {
  MyMatrix<Tint> Eq_i = UniversalMatrixConversion<Tint, T>(
      RemoveFractionMatrix(CenterConditions(basis)));
  return CombinationsOfBasis(MyMatrix<Tint>(NullspaceIntMat(Eq_i)), basis);
}

// The overloads on an Eigen expression (see EvalMatrix in MatrixTypes.h).
template <EigenDenseExpression Derived>
MyMatrix<typename Derived::Scalar>
AdjointConditions(Derived const &B, int sign) {
  return AdjointConditions(EvalMatrix(B), sign);
}

// clang-format off
#endif  // SRC_GENERA_MATRIXCOMMUTANT_H_
// clang-format on
