// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICINDEFINITE_H_
#define SRC_GENERA_QUADRATICINDEFINITE_H_

// clang-format off
#include "QuadraticSpinor.h"
#include "QuadraticGenera.h"
#include "OrderLatticeNeighbor.h"
#include "LineSpaceOrbits.h"
#include "Indefinite_LLL.h"
#include <algorithm>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_QUADRATIC_INDEFINITE
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_INDEFINITE
#endif

/*
  The classes of the genus of an indefinite quadratic lattice L of rank
  m >= 3 over a number field K.

  When V is isotropic at some infinite place (indefinite at a real place,
  or any complex place, as m >= 3), strong
  approximation for the spin group makes the proper classes of the genus
  its proper spinor genera, and the isometry classes its improper spinor
  genera (Eichler; O'Meara, 104:5). With the notations of QuadraticSpinor.h,
  the spinor genus of a lattice of the genus is, relative to L, a vector of
  F_2^{dim Y} (its pairing with the basis of Y), the improper ones its
  classes modulo the improper shift h. A P-neighbor, P a prime outside S,
  moves it by the quadratic characters of the basis of Y at P. So the
  representatives are found by a search on F_2^{dim Y} / <h>, as for the
  lattices over Z (GenusIndefinite.h): from L, the P-neighbors of the
  lattices found, for the primes P outside S by increasing norm of their
  rational prime, until every element has a lattice.

  The neighbors are those of OrderLatticeNeighbor.h at an isotropic line of
  L / P L, which exists since m >= 3 and L is unimodular at P. The Z-basis
  of each new lattice is reduced by the indefinite LLL (Indefinite_LLL.h)
  of the trace form, so that the entries do not grow along the search.

  References:
  - M. Eichler, Quadratische Formen und orthogonale Gruppen, Springer, 1952.
  - O. T. O'Meara, Introduction to Quadratic Forms, Springer, 1963. (104:5,
    an indefinite spinor genus of rank >= 3 is one class)
  - M. Kneser, Klassenzahlen indefiniter quadratischer Formen in drei oder mehr
    Veränderlichen, Arch. Math. 7 (1956), 323-332.
 */

/*
  The number of lines of L / P L tried for a P-neighbor, in their order. The
  isotropic lines are a fraction about 1 / N(P) of them, so a failure is not
  expected for the primes met in practice; the bound keeps the search
  finite when it happens.
 */
inline constexpr size_t QUAD_INDEFINITE_MAX_LINES = 1000000;

template <typename T, typename Tint> struct QuadIndefiniteResult {
  // V definite at every real place: nothing else is computed
  bool definite = false;
  bool done = true;
  std::string reason;
  // the numbers of proper and isometry classes are 2^dim_proper and
  // 2^dim_improper
  size_t dim_proper = 0;
  size_t dim_improper = 0;
  // the number of negative entries of V at each real place
  std::vector<int> n_neg;
  // the Z-bases of the representatives (rows in the realified coordinates
  // of the ambient space), the given lattice first, and their positions in
  // F_2^{dim Y} / <h>
  std::vector<MyMatrix<T>> l_basis;
  std::vector<uint64_t> l_pos;
  // the names of the primes of the neighbors used
  std::vector<std::string> l_prime;
};

// A P-neighbor of L, as a Z-basis in the coordinates of L, at the first
// isotropic line among the first max_lines lines of L / P L.
template <typename T, typename Tint>
std::optional<MyMatrix<T>> QuadIndefiniteNeighbor(OrderLattice<T, Tint> const &L,
                                                  NeighborPrime<T, Tint> const &np,
                                                  size_t max_lines) {
  OrderLineSpace ls = OrderLineSpaceOf(L, np.C);
  size_t n_try = std::min(ls.n_line(), max_lines);
  for (size_t idx = 0; idx < n_try; idx++) {
    std::vector<MyMatrix<T>> l_n = OrderLatticeNeighbors(L, np, ls.line_vector<Tint>(idx));
    if (!l_n.empty()) {
      return l_n[0];
    }
  }
  return {};
}

template <typename T, typename Tint>
QuadIndefiniteResult<T, Tint>
QuadIndefiniteRepresentatives(NumberFieldOrder<T, Tint> const &ord,
                              RealifiedRing<T, Tint> const &ring,
                              MyMatrix<T> const &A, Tint const &max_prime,
                              std::ostream &os) {
  QuadIndefiniteResult<T, Tint> res;
  OrderLattice<T, Tint> L0 = OrderLatticeOfBasis(ord, ring, A);
  std::unordered_map<std::vector<QuadGeneraPrimeKey<Tint>>, QuadGeneraGlobalData<T, Tint>> gd_cache;
  QuadSpinorGenera<Tint> sg = QuadSpinorGeneraOfOrderLattice(L0, gd_cache, os);
  QuadGeneraGlobalData<T, Tint> &gd = gd_cache.find(sg.key_S)->second;
  res.dim_proper = sg.dim_proper();
  res.dim_improper = sg.dim_improper();
  res.n_neg = sg.n_neg;
  // a complex place is isotropic, rank m >= 3
  int m = L0.n() / ord.deg;
  res.definite = ord.n_real == ord.deg &&
                 std::none_of(sg.n_neg.begin(), sg.n_neg.end(),
                              [&](int x) -> bool { return x > 0 && x < m; });
  if (res.definite) {
    return res;
  }
  size_t dim_Y = sg.Y.size();
  if (dim_Y >= 64) {
    std::cerr << "QINDEF: a group of spinor genera of dimension " << dim_Y
              << " >= 64 (the bit masks of the positions) is not done\n";
    throw TerminalException{1};
  }
  // the improper shift, and the reduction modulo it at its highest bit
  uint64_t h = 0;
  for (size_t j = 0; j < dim_Y; j++) {
    if (sg.h[j]) {
      h |= uint64_t(1) << j;
    }
  }
  auto reduce = [&](uint64_t c) -> uint64_t {
    if (h != 0 && ((c >> (63 - __builtin_clzll(h))) & 1)) {
      c ^= h;
    }
    return c;
  };
  size_t n_class = size_t(1) << res.dim_improper;
#ifdef SANITY_CHECK_QUADRATIC_INDEFINITE
  // the genus symbol: over Q the local symbols, over K with the test primes
  auto symbol = [&](OrderLattice<T, Tint> const &L) -> OrderGenusSymbol<Tint> {
    if (ord.deg == 1) {
      return GenusSymbolOfOrderLattice(L, false);
    }
    return QuadGenusSymbolOfOrderLattice(L, gd_cache, os);
  };
  OrderGenusSymbol<Tint> sym0 = symbol(L0);
#endif
  // the reduced Z-basis of the lattice of basis A_n
  auto reduce_basis = [&](MyMatrix<T> const &A_n) -> MyMatrix<T> {
    OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, A_n);
    ResultReduction<T, Tint> red =
        IndefiniteReduction<T, Tint>(UniversalMatrixConversion<T, Tint>(L.G), os);
#ifdef SANITY_CHECK_QUADRATIC_INDEFINITE
    if (T_abs(DeterminantMat(red.B)) != 1) {
      std::cerr << "QINDEF: the reduction is not unimodular\n";
      throw TerminalException{1};
    }
#endif
    return UniversalMatrixConversion<T, Tint>(red.B) * A_n;
  };
  res.l_basis.push_back(A);
  res.l_pos.push_back(0);
  for (Tint ell(3); res.l_basis.size() < n_class && ell <= max_prime;
       ell = NextPrimeAfter(ell)) {
    std::vector<PrimeIdeal<Tint>> const l_prime = gd.above(ell);
    std::vector<HermK0Prime<Tint>> l_k0 = HermK0PrimesAbove(ord, l_prime);
    for (size_t k = 0; k < l_prime.size() && res.l_basis.size() < n_class; k++) {
      if (gd.in_S(ell, k)) {
        continue;
      }
      uint64_t delta = 0;
      for (size_t j = 0; j < dim_Y; j++) {
        if (QuadSpinorChi(gd, ell, k, sg.Y[j])) {
          delta |= uint64_t(1) << j;
        }
      }
      delta = reduce(delta);
      if (delta == 0) {
        continue;
      }
      NeighborPrime<T, Tint> np = GetNeighborPrime(ord, l_prime, k);
      bool used = false;
      size_t n_now = res.l_basis.size();
      for (size_t i = 0; i < n_now; i++) {
        uint64_t c = reduce(res.l_pos[i] ^ delta);
        if (std::find(res.l_pos.begin(), res.l_pos.end(), c) != res.l_pos.end()) {
          continue;
        }
        OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, res.l_basis[i]);
        std::optional<MyMatrix<T>> opt =
            QuadIndefiniteNeighbor(L, np, QUAD_INDEFINITE_MAX_LINES);
        if (!opt) {
          res.done = false;
          res.reason = "no isotropic line among the first " +
                       std::to_string(QUAD_INDEFINITE_MAX_LINES) +
                       " lines at " + l_k0[k].name;
          return res;
        }
        MyMatrix<T> A_n = reduce_basis(*opt * res.l_basis[i]);
#ifdef SANITY_CHECK_QUADRATIC_INDEFINITE
        OrderLattice<T, Tint> L_n = OrderLatticeOfBasis(ord, ring, A_n);
        if (!QuadOrderGenusSymbolEquivalent(symbol(L_n), sym0)) {
          std::cerr << "QINDEF: a neighbor at " << l_k0[k].name
                    << " is not in the genus\n";
          throw TerminalException{1};
        }
#endif
#ifdef DEBUG_QUADRATIC_INDEFINITE
        os << "QINDEF: the position " << c << " by a neighbor at "
           << l_k0[k].name << ", " << res.l_basis.size() + 1 << " of "
           << n_class << " classes\n";
#endif
        res.l_basis.push_back(A_n);
        res.l_pos.push_back(c);
        used = true;
      }
      if (used) {
        res.l_prime.push_back(l_k0[k].name);
      }
    }
  }
  if (res.l_basis.size() < n_class) {
    res.done = false;
    std::ostringstream reason;
    reason << "the primes over the rational primes up to " << max_prime
           << " do not generate the group of the spinor genera";
    res.reason = reason.str();
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICINDEFINITE_H_
// clang-format on
