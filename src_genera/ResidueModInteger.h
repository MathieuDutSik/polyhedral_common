// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_RESIDUEMODINTEGER_H_
#define SRC_GENERA_RESIDUEMODINTEGER_H_

// clang-format off
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "MAT_MatrixMod.h"
#include "MAT_MatrixModInt64.h"
#include <cstdint>
#include <numeric>
#include <type_traits>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_RESIDUE_MOD_INTEGER
#endif

/*
  Residues modulo an integer M, a prime or not, for the algebraic modular
  forms (AlgebraicModularFormsZ.h, AlgebraicModularFormsHerm.h) and the
  neighbors (OrderLatticeNeighbor.h): of an integer, of a rational whose
  denominator is prime to M (the key of a submodule of (Z / M)^n is the
  RowHermiteNormalFormModD of MAT_MatrixInt.h).
 */

// The residue in [0, ell - 1] of an integer.
template <typename Tint> int64_t order_residue(Tint const &x, int64_t const &ell) {
  return ResToSigned(ResModOf(x, UniversalScalarConversion<T_residue, int64_t>(ell)));
}

// The residue modulo ell (a prime or not) of a rational whose denominator
// is prime to ell.
template <typename T> int64_t order_residue_rat(T const &x, int64_t const &ell) {
  int64_t num = order_residue(GetNumerator_z(x), ell);
  int64_t den = order_residue(GetDenominator_z(x), ell);
#ifdef SANITY_CHECK_RESIDUE_MOD_INTEGER
  if (std::gcd(den, ell) != 1) {
    std::cerr << "RESMOD: a denominator is not prime to " << ell << "\n";
    throw TerminalException{1};
  }
#endif
  T_residue ell_u = UniversalScalarConversion<T_residue, int64_t>(ell);
  PrimeField const F_ell_u{ell_u};
  T_residue inv = EInv(UniversalScalarConversion<T_residue, int64_t>(den), F_ell_u);
  return ResToSigned(EMul(UniversalScalarConversion<T_residue, int64_t>(num), inv, F_ell_u));
}

/*
  w = z A modulo m, A n x n and flattened, the residues in [0, m), as
  int64_t (the rows of LineSpace) or as T_residue (a ModVector). This is
  the inner loop of the orbits on the lines: in 64 bits for m < 2^31, where
  the products of two residues fit, and by ResMul otherwise.
 */
template <typename Tres>
inline void ResidueRowTimesMatrix(std::vector<Tres> const &z,
                                  std::vector<Tres> const &A, int n,
                                  std::type_identity_t<Tres> m,
                                  std::vector<Tres> &w) {
  static_assert(std::is_same_v<Tres, int64_t> ||
                std::is_same_v<Tres, T_residue>);
  if (m < (Tres(1) << 31)) {
    for (int j = 0; j < n; j++) {
      Tres sum = 0;
      for (int i = 0; i < n; i++) {
        sum = (sum + z[i] * A[i * n + j]) % m;
      }
      w[j] = sum;
    }
    return;
  }
  T_residue m_u = UniversalScalarConversion<T_residue, Tres>(m);
  ResidueRing const R_m_u{m_u};
  for (int j = 0; j < n; j++) {
    T_residue sum = 0;
    for (int i = 0; i < n; i++) {
      sum = EAdd(sum,
                 EMul(UniversalScalarConversion<T_residue, Tres>(z[i]),
                      UniversalScalarConversion<T_residue, Tres>(A[i * n + j]), R_m_u),R_m_u);
    }
    if constexpr (std::is_same_v<Tres, T_residue>) {
      w[j] = sum;
    } else {
      w[j] = ResToSigned(sum);
    }
  }
}

// clang-format off
#endif  // SRC_GENERA_RESIDUEMODINTEGER_H_
// clang-format on
