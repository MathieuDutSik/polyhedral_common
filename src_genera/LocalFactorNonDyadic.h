// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALFACTORNONDYADIC_H_
#define SRC_GENERA_LOCALFACTORNONDYADIC_H_

// clang-format off
#include "LocalJordanBlock.h"
#include "ClassicalGroupOrders.h"
#include "ResidueArithmetic.h"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
// clang-format on

/*
  The local factors of Hecke.jl (local_factor of QuadForm/Herm/Mass.jl and
  of QuadForm/MassQuad.jl) at a prime p of K_0 that is not dyadic, from the
  Jordan blocks (LocalJordanBlock.h) of the lattice there. Every mass code
  of src_genera computes the blocks its own way (from a local symbol, from
  an idempotent, from a Jordan splitting of a local Gram matrix) and calls
  these.

  The Hermitian factor, q = N(p), the blocks (s_i, m_i, d_i) in increasing
  scales, m = sum m_i, r_i = sum_{j > i} m_j:

    q^N f,  f = G(m) / prod_i G_i(m_i),

  G the group order of ClassicalGroupOrders.h: GL at a split prime, U at
  an inert one, Sp(2 floor(m / 2)) at a ramified one, with G_i = GL, U, and
  at a ramified prime Sp(m_i) for an odd s_i, O+ or O- for an even s_i as
  the discriminant (-1)^{m_i (m_i - 1) / 2} d_i of the block is a norm or
  not; and N = sum_i (- c_i - d s_i m_i r_i + d s_i m_i m / 2), d = 2 and
  c_i = s_i m_i^2 at an unramified prime, d = 1 and c_i = floor(s_i / 2)
  m_i^2 (plus (m_i + 1) floor(m_i / 2) for an odd s_i) at a ramified one,
  plus m / 2 at a ramified prime when m is even. The factor is 1 at an
  unramified prime with a single block.

  References:
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (local_factor)
  - W. T. Gan, J. P. Hanke and J.-K. Yu, On an exact mass formula of Shimura,
    Duke Math. J. 107 (2001), 103-133. (the local factors)
 */

#ifdef SANITY_CHECK
# define SANITY_CHECK_LOCAL_FACTOR_NON_DYADIC
#endif

/*
  The Hermitian factor. qK = N(p); neg_one the class of -1 (1 or -1: a
  norm from E_P or not), read at a ramified prime only.
 */
template <typename T>
inline T HermitianLocalFactorNonDyadic(PrimeIdealType type,
                                       std::vector<LocalJordanBlock> const &blocks,
                                       T const &qK, int neg_one) {
  bool ram = type == PrimeIdealType::Ramified;
#ifdef SANITY_CHECK_LOCAL_FACTOR_NON_DYADIC
  for (size_t i = 0; i + 1 < blocks.size(); i++) {
    if (blocks[i].scale >= blocks[i + 1].scale) {
      std::cerr << "LOCAL_FACTOR_NON_DYADIC: the scales are not increasing\n";
      throw TerminalException{1};
    }
  }
  if (type == PrimeIdealType::Trivial) {
    std::cerr << "LOCAL_FACTOR_NON_DYADIC: a Hermitian factor at a prime of "
                 "type Trivial\n";
    throw TerminalException{1};
  }
#endif
  if (blocks.size() <= 1 && !ram) {
    return T(1);
  }
  int m = TotalRank(blocks);
  T f = ram ? HeckeGroupOrderSp<T>(2 * (m / 2), qK)
            : HermitianGroupOrderNormalized<T>(type, m, qK);
  int64_t d = ram ? 1 : 2;
  int64_t N = 0;
  int64_t after = m;
  for (auto const &b : blocks) {
    int64_t s = b.scale;
    int64_t mi = b.rank;
    after -= mi;
    int64_t ri = after;
    if (ram) {
      int64_t fl = (s >= 0) ? s / 2 : -((-s + 1) / 2);
      N -= fl * mi * mi;
      if (s % 2 != 0) {
        N -= (mi + 1) * (mi / 2);
        f /= HeckeGroupOrderSp<T>(b.rank, qK);
      } else {
#ifdef SANITY_CHECK_LOCAL_FACTOR_NON_DYADIC
        if (b.det != 1 && b.det != -1) {
          std::cerr << "LOCAL_FACTOR_NON_DYADIC: the class of the determinant "
                       "of a block of even scale is " << b.det << "\n";
          throw TerminalException{1};
        }
#endif
        int cls = b.det;
        if ((mi * (mi - 1) / 2) % 2 == 1) {
          cls *= neg_one;
        }
        f /= HeckeGroupOrderO<T>(b.rank, cls, qK);
      }
    } else {
      N -= s * mi * mi;
      f /= HermitianGroupOrderNormalized<T>(type, b.rank, qK);
    }
    N -= d * s * mi * ri;
    N += (d * s * mi * m) / 2;
  }
  if (ram && m % 2 == 0) {
    N += m / 2;
  }
  T qpow = MyPow<T>(qK, (N >= 0 ? N : -N));
  return (N >= 0) ? T(qpow * f) : T(f / qpow);
}

/*
  The quadratic factor at an odd prime, the residue field having qf
  elements. The det of every block is the square class of its determinant
  divided by pi^{s_i m_i}: when m and v_p(disc) are even, the group of the
  whole space is O+ or O- as the discriminant (-1)^{m (m - 1) / 2} prod_i
  det_i is a square or not (Hecke.jl reads the discriminant of the space),
  and the blocks of odd s_i m_i enter this product. Their own group orders
  do not depend on it, their rank being odd.
 */
template <typename T>
inline T QuadLocalFactorOdd(std::vector<LocalJordanBlock> blocks,
                            T const &qf) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  std::sort(blocks.begin(), blocks.end(),
            [](LocalJordanBlock const &a, LocalJordanBlock const &b) {
              return a.scale < b.scale;
            });
  if (blocks.size() <= 1) {
    return T(1);
  }
  int chi_m1 = (ResInt(GetNumerator_z(qf), Tint(4)) == 1) ? 1 : -1;
  auto sign_class = [&](int k) -> int { return (k % 2 == 0) ? 1 : chi_m1; };
  int m = 0;
  int64_t vd = 0;
  int chid = 1;
  for (auto const &bl : blocks) {
    m += bl.rank;
    vd += static_cast<int64_t>(bl.scale) * bl.rank;
    chid *= bl.det;
  }
  chid *= sign_class(m * (m - 1) / 2);
  T f;
  if (m % 2 == 1) {
    f = HeckeGroupOrderO<T>(m, 1, qf);
  } else if (vd % 2 != 0) {
    f = HeckeGroupOrderO<T>(m - 1, 1, qf);
  } else {
    f = HeckeGroupOrderO<T>(m, chid, qf);
  }
  // twice the exponent N
  int64_t N2 = 0;
  int after = m;
  for (auto const &bl : blocks) {
    int64_t s = bl.scale, mi = bl.rank;
    after -= bl.rank;
    int64_t ri = after;
    int sq = sign_class(bl.rank * (bl.rank - 1) / 2) * bl.det;
    f /= HeckeGroupOrderO<T>(bl.rank, sq, qf);
    N2 -= s * mi * (mi + 1) + 2 * s * mi * ri;
    N2 += s * mi * (m + 1);
  }
  if (m % 2 == 0 && vd % 2 != 0) {
    N2 += 1 - m;
  }
#ifdef SANITY_CHECK_LOCAL_FACTOR_NON_DYADIC
  if (N2 % 2 != 0) {
    std::cerr << "LOCAL_FACTOR_NON_DYADIC: the exponent N is not integral\n";
    throw TerminalException{1};
  }
#endif
  int64_t N = N2 / 2;
  T qpow = MyPow<T>(qf, (N >= 0 ? N : -N));
  return (N >= 0) ? T(qpow * f) : T(f / qpow);
}
// clang-format off
#endif  // SRC_GENERA_LOCALFACTORNONDYADIC_H_
// clang-format on
