// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALJORDANBLOCK_H_
#define SRC_GENERA_LOCALJORDANBLOCK_H_

// clang-format off
#include "PrimeType.h"
#include <compare>
#include <vector>
// clang-format on

/*
  One block of the Jordan splitting of a lattice at a prime P, quadratic
  or Hermitian:
  - scale: the valuation s of the scale ideal of the block (P^s for a
    Hermitian lattice, p^s for a quadratic one);
  - rank: its rank m over the local ring;
  - det: the class of its determinant, 1 or -1: a norm from E_P or not for
    a Hermitian block, a square or not for a quadratic one, the determinant
    being divided by pi^{s m} (quadratic) or by (pi pi-bar)^{s m / 2}
    (Hermitian, s even). At a prime where it is forced it is set to the
    forced value (ForcedBlockDet, and hyperbolic_det^{m / 2} at a ramified
    Hermitian prime for an odd s, HermitianGenera.h). It is 0 when the class
    is not computed and not read: in the Jordan data of an idempotent at a
    ramified prime (JordanFromIdempotent), and for a block of odd scale of
    a Jordan splitting at a ramified prime (HermitianRamifiedOddFactor).
    A quadratic block has its class whatever s m (QuadLocalFactorOdd).
  The blocks of a lattice are listed in increasing scales.
 */
struct LocalJordanBlock {
  int scale;
  int rank;
  int det;
  auto operator<=>(LocalJordanBlock const &) const = default;
};

/*
  The class of the determinant of a Hermitian block at a prime unramified
  over K_0, where it is forced: 1 at a split prime, (-1)^{s m} at an inert
  one, every unit being a norm and pi = p of norm p^2.
 */
inline int ForcedBlockDet(PrimeIdealType type, int scale, int rank) {
  if (type == PrimeIdealType::Inert && (scale * rank) % 2 != 0) {
    return -1;
  }
  return 1;
}

inline int TotalRank(std::vector<LocalJordanBlock> const &blocks) {
  int m = 0;
  for (auto const &b : blocks) {
    m += b.rank;
  }
  return m;
}

// clang-format off
#endif  // SRC_GENERA_LOCALJORDANBLOCK_H_
// clang-format on
