// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_RESIDUEARITHMETICLEGACY_H_
#define SRC_GENERA_RESIDUEARITHMETICLEGACY_H_

// clang-format off
#include "MAT_MatrixModPrime.h"
#include "ResidueArithmetic.h"
#include "ResidueModInteger.h"
#include <cstdint>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_RESIDUE_ARITHMETIC
#endif

/*
  TRANSITIONAL. The signed residue helpers and the matrices of residues as
  rows of int64_t, under the names *I64, for the headers of src_genera not
  yet converted to T_residue, T_small_prime and ModMatrix = MyMatrix of
  ResidueArithmetic.h and MAT_MatrixModPrime.h. Every use is a place left
  to convert; the header goes when none remains.

  The operations are those of ResidueArithmetic.h: the modulus is
  converted (checked: a ConversionError when it is negative) to a
  T_residue, the operands are reduced by ResModSigned, and the result,
  in [0, m) with m < 2^63, goes back by ResToSigned. The linear algebra
  modulo p is that of MAT_MatrixModPrime.h, the rows converted at the
  boundary (ModMatrixOfSignedRowsI64, SignedRowsOfModMatrix).
 */

// The modulus m >= 1 as a T_residue, checked.
inline T_residue ResModulusI64(int64_t m) {
  T_residue const mu = UniversalScalarConversion<T_residue, int64_t>(m);
#ifdef SANITY_CHECK_RESIDUE_ARITHMETIC
  if (mu == 0) {
    std::cerr << "RESIDUE: the modulus 0\n";
    throw TerminalException{1};
  }
#endif
  return mu;
}

// a mod m in [0, m), for any a: the modulus checked, then the remainder
// in 64 bits (|a % m| < m, so the correction does not overflow).
inline int64_t ResModI64(int64_t a, int64_t m) {
  (void)ResModulusI64(m);
  int64_t const r = a % m;
  return (r < 0) ? r + m : r;
}

// x mod m in [0, m), for an __int128 x of either sign: the result is below
// m < 2^63, so the narrowing is exact.
inline int64_t ResModInt128I64(__int128 x, int64_t m) {
  __int128 const m_s = m;
  __int128 r = x % m_s;
  if (r < 0) {
    r += m_s;
  }
  return static_cast<int64_t>(r);
}

// An __int128 as an int64_t: beyond 2^63 the case is not done (the
// callers bound their values, so this is not expected to happen).
inline int64_t CheckedInt64OfInt128(__int128 x) {
  __int128 const lo = std::numeric_limits<int64_t>::min();
  __int128 const hi = std::numeric_limits<int64_t>::max();
  if (x < lo || x > hi) {
    std::cerr << "RESIDUE: an __int128 value does not fit in int64_t\n";
    throw TerminalException{1};
  }
  return static_cast<int64_t>(x);
}

// a mod m as a T_residue.
inline T_residue ResOfSignedI64(int64_t a, int64_t m) {
  return UniversalScalarConversion<T_residue, int64_t>(ResModI64(a, m));
}

// The operations on residues modulo m, for any signs of a and b (reduced
// first).
inline int64_t ResAddI64(int64_t a, int64_t b, int64_t m) {
  T_residue const mu = ResModulusI64(m);
  return ResToSigned(ResAdd(ResOfSignedI64(a, m), ResOfSignedI64(b, m), mu));
}

inline int64_t ResSubI64(int64_t a, int64_t b, int64_t m) {
  T_residue const mu = ResModulusI64(m);
  return ResToSigned(ResSub(ResOfSignedI64(a, m), ResOfSignedI64(b, m), mu));
}

inline int64_t ResMulI64(int64_t a, int64_t b, int64_t m) {
  T_residue const mu = ResModulusI64(m);
  return ResToSigned(ResMul(ResOfSignedI64(a, m), ResOfSignedI64(b, m), mu));
}

// The inverse of a modulo m, an error when a is not invertible.
inline int64_t ResInvI64(int64_t a, int64_t m) {
  T_residue const mu = ResModulusI64(m);
  return ResToSigned(ResInv(ResOfSignedI64(a, m), mu));
}

using ModRowsI64 = std::vector<std::vector<int64_t>>;

// The rows (n_col entries each, of any sign) as a ModMatrix of residues
// modulo mod.
inline ModMatrix ModMatrixOfSignedRowsI64(ModRowsI64 const &R, size_t n_col,
                                          T_residue mod) {
  int const n_r = UniversalScalarConversion<int, size_t>(R.size());
  int const n_c = UniversalScalarConversion<int, size_t>(n_col);
  ModMatrix X(n_r, n_c);
  for (size_t i = 0; i < R.size(); i++) {
    for (size_t j = 0; j < n_col; j++) {
      X(UniversalScalarConversion<int, size_t>(i),
        UniversalScalarConversion<int, size_t>(j)) = ResModSigned(R[i][j], mod);
    }
  }
  return X;
}

// The conversion to a ModMatrix of rows already of residues (nonnegative,
// checked).
inline ModMatrix ModMatrixOfModRowsI64(ModRowsI64 const &R, int n_col) {
  ModMatrix X(UniversalScalarConversion<int, size_t>(R.size()), n_col);
  for (size_t i = 0; i < R.size(); i++) {
    int const i_r = UniversalScalarConversion<int, size_t>(i);
    for (int j = 0; j < n_col; j++) {
      X(i_r, j) = UniversalScalarConversion<T_residue, int64_t>(
          R[i][UniversalScalarConversion<size_t, int>(j)]);
    }
  }
  return X;
}

// The residues modulo mod of a vector of any signs.
inline ModVector ModVectorOfSignedI64(std::vector<int64_t> const &v,
                                      T_residue mod) {
  ModVector res(v.size());
  for (size_t i = 0; i < v.size(); i++) {
    res[i] = ResModSigned(v[i], mod);
  }
  return res;
}

// Back to the signed rows: residues below 2^63, checked.
inline std::vector<int64_t> SignedOfModVector(ModVector const &v) {
  std::vector<int64_t> res(v.size());
  for (size_t i = 0; i < v.size(); i++) {
    res[i] = ResToSigned(v[i]);
  }
  return res;
}

inline ModRowsI64 SignedRowsOfModMatrix(ModMatrix const &X) {
  ModRowsI64 R(UniversalScalarConversion<size_t, Eigen::Index>(X.rows()),
               std::vector<int64_t>(UniversalScalarConversion<size_t, Eigen::Index>(X.cols())));
  for (int i = 0; i < X.rows(); i++) {
    for (int j = 0; j < X.cols(); j++) {
      R[UniversalScalarConversion<size_t, int>(i)]
       [UniversalScalarConversion<size_t, int>(j)] = ResToSigned(X(i, j));
    }
  }
  return R;
}

// X Y modulo mod, by ModMatrixProduct.
inline ModRowsI64 ModRowsProductI64(ModRowsI64 const &X, ModRowsI64 const &Y,
                                    int64_t mod) {
  T_residue const mu = ResModulusI64(mod);
  size_t const k = Y.size();
  size_t const l = Y.empty() ? 0 : Y[0].size();
  return SignedRowsOfModMatrix(ModMatrixProduct(
      ModMatrixOfSignedRowsI64(X, k, mu), ModMatrixOfSignedRowsI64(Y, l, mu),
      mu));
}

// The rank modulo the prime p, by RankModPrime.
inline size_t RankModPrimeI64(ModRowsI64 const &rows, int64_t p) {
  T_residue const pu = ResModulusI64(p);
  size_t const n_col = rows.empty() ? 0 : rows[0].size();
  return RankModPrime(ModMatrixOfSignedRowsI64(rows, n_col, pu), pu);
}

// clang-format off
#endif  // SRC_GENERA_RESIDUEARITHMETICLEGACY_H_
// clang-format on
