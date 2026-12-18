// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PRIMETYPE_H_
#define SRC_GENERA_PRIMETYPE_H_

/*
  The type of a prime P of a number field E with an involution over the
  prime p = P cap K_0 of the fixed field K_0:
  - Split: conj(P) != P;
  - Ramified: conj(P) = P and P^2 = p O_E locally (e(P / p) = 2);
  - Inert: conj(P) = P and e(P / p) = 1, the residue field of P being of
    degree 2 over that of p;
  - Trivial: the involution is the identity, so K_0 = E (the quadratic
    forms over a totally real field).
  Every computation of the type (from the ideals of an order, from the
  factors of a local generator, from the Dirichlet characters of an abelian
  field) goes through PrimeTypeOverK0.
 */
// The order is fixed: the values 0, 1, 2 of Split, Inert, Ramified are
// printed by GENUS_HermitianPieces.
enum class PrimeIdealType { Split, Inert, Ramified, Trivial };

struct PrimeTypeData {
  PrimeIdealType type;
  // the residue degree of p over Q (f_P / 2 when P is inert)
  int f_K;
};

/*
  conj_is_self: conj(P) = P; ramified: e(P / p) = 2 (only read when
  conj(P) = P); f_P: the residue degree of P over Q.
 */
inline PrimeTypeData PrimeTypeOverK0(bool conj_is_self, bool ramified,
                                     int f_P) {
  if (!conj_is_self) {
    return {PrimeIdealType::Split, f_P};
  }
  if (ramified) {
    return {PrimeIdealType::Ramified, f_P};
  }
  return {PrimeIdealType::Inert, f_P / 2};
}

// clang-format off
#endif  // SRC_GENERA_PRIMETYPE_H_
// clang-format on
