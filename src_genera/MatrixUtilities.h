// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MATRIXUTILITIES_H_
#define SRC_GENERA_MATRIXUTILITIES_H_

// clang-format off
#include "MAT_Matrix.h"
#include <optional>
#include <vector>
// clang-format on

/*
  Small matrix utilities of src_genera.
 */

#ifdef SANITY_CHECK
# define SANITY_CHECK_MATRIX_UTILITIES
#endif

// A list of n x n matrices as the rows (of length n^2) of one matrix, so
// that the lattice they span is a lattice of rows.
template <typename T>
MyMatrix<T> FlattenMatrices(std::vector<MyMatrix<T>> const &mats) {
  int n = mats[0].rows();
  MyMatrix<T> R(static_cast<int>(mats.size()), n * n);
  for (size_t k = 0; k < mats.size(); k++) {
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        R(static_cast<int>(k), i * n + j) = mats[k](i, j);
      }
    }
  }
  return R;
}

// The inverse of FlattenMatrices: the rows of R as n x n matrices.
template <typename T>
std::vector<MyMatrix<T>> UnflattenMatrices(MyMatrix<T> const &R, int n) {
  std::vector<MyMatrix<T>> res;
  for (int k = 0; k < R.rows(); k++) {
    MyMatrix<T> X(n, n);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        X(i, j) = R(k, i * n + j);
      }
    }
    res.push_back(std::move(X));
  }
  return res;
}

// The rows (of length n_col) as a matrix, each entry converted to Tout.
template <typename Tout, typename Tin>
MyMatrix<Tout> RowsToMatrix(std::vector<std::vector<Tin>> const &rows,
                            int n_col) {
  MyMatrix<Tout> M(static_cast<int>(rows.size()), n_col);
  for (size_t i = 0; i < rows.size(); i++) {
    for (int j = 0; j < n_col; j++) {
      M(static_cast<int>(i), j) = UniversalScalarConversion<Tout, Tin>(rows[i][j]);
    }
  }
  return M;
}

// The inverse of RowsToMatrix: the rows of M, each entry converted to Tout.
template <typename Tout, typename Tin>
std::vector<std::vector<Tout>> MatrixToRows(MyMatrix<Tin> const &M) {
  std::vector<std::vector<Tout>> rows(M.rows(), std::vector<Tout>(M.cols()));
  for (int i = 0; i < M.rows(); i++) {
    for (int j = 0; j < M.cols(); j++) {
      rows[i][j] = UniversalScalarConversion<Tout, Tin>(M(i, j));
    }
  }
  return rows;
}

/*
  Whether the integral vector a is in the Z-lattice spanned by the rows of
  B, the rows of B being linearly independent: the solution x of x B = a
  over the field T is then unique, and a is in the lattice iff x is
  integral.
 */
template <typename T, typename Tint>
bool InRowLattice(MyMatrix<Tint> const &B, MyVector<Tint> const &a) {
  std::optional<MyVector<T>> opt =
      SolutionMat(UniversalMatrixConversion<T, Tint>(B),
                  UniversalVectorConversion<T, Tint>(a));
  return opt && IsIntegralVector(*opt);
}

/*
  Whether the integral vector a is in the Z-lattice of the rows of H, a
  square row Hermite normal form (upper triangular, nonzero diagonal): a is
  reduced by the rows in turn, the coefficient of row i being a_i / H_ii,
  which must be exact.
 */
template <typename Tint>
bool InRowHermiteLattice(MyMatrix<Tint> const &H, MyVector<Tint> a) {
  int n = H.rows();
  for (int i = 0; i < n; i++) {
    if (a(i) == 0) {
      continue;
    }
    if (a(i) % H(i, i) != 0) {
      return false;
    }
    Tint q = a(i) / H(i, i);
    for (int c = i; c < n; c++) {
      a(c) -= q * H(i, c);
    }
  }
  return true;
}

// The block diagonal matrix of U and V (any shapes).
template <typename T>
MyMatrix<T> BlockDiagonal(MyMatrix<T> const &U, MyMatrix<T> const &V) {
  MyMatrix<T> R = ZeroMatrix<T>(U.rows() + V.rows(), U.cols() + V.cols());
  R.block(0, 0, U.rows(), U.cols()) = U;
  R.block(U.rows(), U.cols(), V.rows(), V.cols()) = V;
  return R;
}

// The Kronecker product U (x) V: the entry (i r_V + k, j c_V + l) is
// U(i, j) V(k, l).
template <typename T>
MyMatrix<T> KroneckerProduct(MyMatrix<T> const &U, MyMatrix<T> const &V) {
  MyMatrix<T> R(U.rows() * V.rows(), U.cols() * V.cols());
  for (int i = 0; i < U.rows(); i++) {
    for (int j = 0; j < U.cols(); j++) {
      R.block(i * V.rows(), j * V.cols(), V.rows(), V.cols()) = U(i, j) * V;
    }
  }
  return R;
}

// U (x) I_c, the entry (i c + k, j c + k) being U(i, j), without the
// products of KroneckerProduct.
template <typename T>
MyMatrix<T> KroneckerWithIdentity(MyMatrix<T> const &U, int c) {
  MyMatrix<T> R = ZeroMatrix<T>(U.rows() * c, U.cols() * c);
  for (int i = 0; i < U.rows(); i++) {
    for (int j = 0; j < U.cols(); j++) {
      if (U(i, j) != 0) {
        for (int k = 0; k < c; k++) {
          R(i * c + k, j * c + k) = U(i, j);
        }
      }
    }
  }
  return R;
}

// tr(X Y) = sum_{i,j} X(i, j) Y(j, i), without forming X Y.
template <typename T>
T TraceOfProduct(MyMatrix<T> const &X, MyMatrix<T> const &Y) {
  T t(0);
  for (int i = 0; i < X.rows(); i++) {
    for (int j = 0; j < X.cols(); j++) {
      t += X(i, j) * Y(j, i);
    }
  }
  return t;
}

// The Gram matrix of the trace form, tr(L[i] L[j]) / scale, of a list of
// square matrices.
template <typename T>
MyMatrix<T> TraceGramMatrix(std::vector<MyMatrix<T>> const &L,
                            T const &scale = T(1)) {
  int d = static_cast<int>(L.size());
  MyMatrix<T> G(d, d);
  for (int i = 0; i < d; i++) {
    for (int j = 0; j < d; j++) {
      G(i, j) = TraceOfProduct(L[i], L[j]);
      if (scale != T(1)) {
        G(i, j) /= scale;
      }
    }
  }
  return G;
}

// The determinant of TraceGramMatrix(L), the discriminant of the lattice
// of matrices L for tr(Y Y').
template <typename T> T TraceGramDeterminant(std::vector<MyMatrix<T>> const &L) {
  return DeterminantMat(TraceGramMatrix(L));
}

// Whether P is c I for some c (a scalar isometry sigma = +-I has the whole
// of O(L) as centralizer).
template <typename T> bool IsScalarMatrix(MyMatrix<T> const &P) {
  int n = P.rows();
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (i != j && P(i, j) != 0) {
        return false;
      }
    }
    if (P(i, i) != P(0, 0)) {
      return false;
    }
  }
  return true;
}

// Whether the diagonal entries of A are even integers (for an integral
// Gram matrix: whether the lattice is even).
template <typename T> bool IsEvenDiagonal(MyMatrix<T> const &A) {
  for (int i = 0; i < A.rows(); i++) {
    if (!IsInteger(A(i, i) / T(2))) {
      return false;
    }
  }
  return true;
}

// Whether A is the Gram matrix of an even integral lattice.
template <typename T> bool IsEvenIntegralGram(MyMatrix<T> const &A) {
  return IsIntegralMatrix(A) && IsEvenDiagonal(A);
}

/*
  A basis (rows, in the coordinates of A) of the even sublattice of the
  odd integral lattice of Gram matrix A: b(x, x) = sum_i a_ii x_i mod 2,
  so with i0 the first i of odd a_ii, the e_i of even a_ii, the e_j + e_i0
  for the other odd a_jj, and 2 e_i0.
 */
template <typename T> MyMatrix<T> EvenSublatticeBasis(MyMatrix<T> const &A) {
  int n = A.rows();
  std::vector<int> odd;
  for (int i = 0; i < n; i++) {
    if (!IsInteger(A(i, i) / T(2))) {
      odd.push_back(i);
    }
  }
#ifdef SANITY_CHECK_MATRIX_UTILITIES
  if (odd.empty()) {
    std::cerr << "MATRIX_UTILITIES: the lattice is even, it has no even "
                 "sublattice of index 2\n";
    throw TerminalException{1};
  }
#endif
  int i0 = odd[0];
  MyMatrix<T> B = IdentityMat<T>(n);
  for (int j : odd) {
    if (j == i0) {
      B(j, j) = T(2);
    } else {
      B(j, i0) = T(1);
    }
  }
#ifdef SANITY_CHECK_MATRIX_UTILITIES
  if (T_abs(DeterminantMat(B)) != T(2) ||
      !IsEvenDiagonal(MyMatrix<T>(B * A * B.transpose()))) {
    std::cerr << "MATRIX_UTILITIES: the even sublattice is not of index 2 "
                 "with even norms\n";
    throw TerminalException{1};
  }
#endif
  return B;
}

// clang-format off
#endif  // SRC_GENERA_MATRIXUTILITIES_H_
// clang-format on
