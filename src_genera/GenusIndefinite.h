// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSINDEFINITE_H_
#define SRC_GENERA_GENUSINDEFINITE_H_

// clang-format off
#include "GenusSpinor.h"
#include "GenusEnumeration.h"
#include "FiniteFieldProjective.h"
#include "Indefinite_LLL.h"
#include "SignatureSymmetric.h"
#include <algorithm>
#include <limits>
#include <optional>
#include <random>
#include <unordered_map>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_GENUS_INDEFINITE
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_GENUS_INDEFINITE
#endif

/*
  The classes of an indefinite genus of lattices over Z of rank >= 3.

  By Eichler's theorem (strong approximation for the spin group) the
  classes of an indefinite genus of rank >= 3 are its spinor genera, and
  the isometry classes are its improper spinor genera: the cosets of the
  improper spinor kernel K in A = prod_{p | 2d} Z_p^x / Z_p^{x2}
  (GenusSpinor.h, with Delta(-1) in K since the real place is isotropic).
  An l-neighbor, l a prime not dividing 2d, moves a lattice from the coset
  c to c + Delta(l). So the representatives are found by a search on the
  group Q = A / K: from the given lattice, the l-neighbors of every lattice
  found, for l = 3, 5, 7, ..., until every element of Q has a lattice.
  Unlike taking one neighbor of the given lattice per generator of Q, this
  reaches the sums of the generators too.

  The neighbors are those of GenusEnumeration.h, of the even lattice: L for
  an even L, L(2) (the form doubled) for an odd one, as l is odd. Each new
  lattice is reduced by the indefinite LLL of Indefinite_LLL.h, so that the
  entries do not grow along the search.

  References:
  - M. Kneser, Klassenzahlen indefiniter quadratischer Formen in drei oder mehr
    Veränderlichen, Arch. Math. 7 (1956), 323-332. (spinor genera and indefinite
    classes)
  - J. W. S. Cassels, Rational Quadratic Forms, Academic Press, 1978.
    (Chapter 10, Section 7, Theorem 7.1: strong approximation; Chapter 11,
    Theorem 1.4: for n >= 3 an indefinite spinor genus is one class)
  - D. Simon, Solving quadratic equations using reduced unimodular quadratic
    forms, Math. Comp. 74 (2005), 1531-1543. (indefinite LLL)
 */

// The signature (n_plus, n_minus) of a real symmetric form.
struct GenusSignature {
  int n_plus;
  int n_minus;
};

template <typename T>
GenusSignature GenusIndefiniteSignature(MyMatrix<T> const &G, std::ostream &os) {
  DiagSymMat<T> diag = DiagonalizeSymmetricMatrix(G, os);
  return {diag.nbPlus, diag.nbMinus};
}

/*
  The number of lines of P^{n-1}(F_l) tried for an l-neighbor, in order then
  at random (GenusIndefiniteNeighbor). The isotropic lines are a fraction
  about 1 / l of all of them, so a failure is not expected for the primes l
  met in practice.
 */
inline constexpr size_t GENUS_INDEFINITE_MAX_LINES = 1000000;

template <typename T, typename Tint> struct GenusIndefiniteResult {
  // the number of classes, |A / K|
  size_t n_class;
  // the Gram matrices of the representatives, the given lattice first
  std::vector<MyMatrix<Tint>> l_gram;
  // the primes l used
  std::vector<Tint> l_prime;
};

/*
  An l-neighbor of the lattice of Gram matrix G (even), or nothing when no
  line of P^{n-1}(F_l) among those tried gives one: max_lines lines of small
  coordinates count, those of the first m coordinates, m <= n being such that
  their number fits a size_t; if they leave lines out, then max_lines random
  ones (the first ones may all have the same norm, when the first vectors of
  the basis span an isotropic lattice).
 */
template <typename T, typename Tint>
std::optional<MyMatrix<T>> GenusIndefiniteNeighbor(MyMatrix<Tint> const &G,
                                                   Tint const &l_T,
                                                   size_t max_lines,
                                                   std::ostream &os) {
  int n = G.rows();
  T_small_prime l = UniversalScalarConversion<T_small_prime, Tint>(l_T);
  auto try_line = [&](ModVector const &v) -> std::optional<MyMatrix<T>> {
    std::optional<GenusNeighborBasis<T, Tint>> opt =
        GenusNeighborKernel<T, Tint>(G, v, l, os);
    if (opt) {
      return opt->GramN;
    }
    return {};
  };
  int m = 1;
  size_t power = UniversalScalarConversion<size_t, T_small_prime>(l);
  while (m < n && power <= (std::numeric_limits<size_t>::max() / 4) / l) {
    power *= l;
    m++;
  }
  size_t n_line = NumberProjectiveLines(m, l);
  for (size_t idx = 0; idx < std::min(n_line, max_lines); idx++) {
    ModVector v = ProjectiveLineOfIndex(m, l, idx);
    v.resize(n, 0);
    std::optional<MyMatrix<T>> opt = try_line(v);
    if (opt) {
      return opt;
    }
  }
  if (m == n && n_line <= max_lines) {
    return {};
  }
  std::mt19937_64 rng(1);
  for (size_t i_try = 0; i_try < max_lines; i_try++) {
    ModVector v(n, 0);
    bool is_zero = true;
    for (auto &x : v) {
      x = UniversalScalarConversion<T_residue, size_t>(random_index(
          rng, UniversalScalarConversion<size_t, T_small_prime>(l)));
      is_zero = is_zero && x == 0;
    }
    if (is_zero) {
      continue;
    }
    std::optional<MyMatrix<T>> opt = try_line(v);
    if (opt) {
      return opt;
    }
  }
  return {};
}

/*
  The representatives, or nothing when for some prime l no l-neighbor was
  found among the GENUS_INDEFINITE_MAX_LINES lines tried.
 */
template <typename T, typename Tint>
std::optional<GenusIndefiniteResult<T, Tint>>
GenusIndefiniteRepresentatives(MyMatrix<Tint> const &G, std::ostream &os) {
  MyMatrix<T> G_T = UniversalMatrixConversion<T, Tint>(G);
  GenusSymbol<Tint> s = GenusSymbolOfGram<T, Tint>(G_T);
  SpinorGenusData<Tint> data = GenusSpinorData<T, Tint>(s, G_T, true);
  SpinorSubspace const &K = data.kernel();
  GenusIndefiniteResult<T, Tint> res;
  res.n_class = data.n_spinor_genera();
  Tint det = T_abs(UniversalScalarConversion<Tint, T>(DeterminantMat(G_T)));
  // the even lattice: G, or 2 G for an odd one (the neighbors at odd l of
  // L(2) are the L'(2), L' the neighbors of L)
  bool even = s.even;
  Tint scale = even ? Tint(1) : Tint(2);
  // the lattices found, by their coset of K (reduced by the echelon basis)
  std::unordered_map<uint64_t, size_t> coset_index;
  coset_index[K.reduce(0)] = 0;
  res.l_gram.push_back(G);
  std::vector<uint64_t> l_coset{K.reduce(0)};
  auto reduce = [&](MyMatrix<T> const &M) -> MyMatrix<Tint> {
    ResultReduction<T, Tint> red = IndefiniteReduction<T, Tint>(M, os);
    return UniversalMatrixConversion<Tint, T>(red.Mred);
  };
  for (Tint l(3); res.l_gram.size() < res.n_class; l = NextPrimeAfter(l)) {
    if (ResInt(det, l) == 0) {
      continue;
    }
    uint64_t delta = K.reduce(SpinorDelta(data.A, l));
    if (delta == 0) {
      continue;
    }
    res.l_prime.push_back(l);
    // every lattice found so far gives the coset shifted by Delta(l)
    size_t n_now = res.l_gram.size();
    for (size_t i = 0; i < n_now; i++) {
      uint64_t c = K.reduce(l_coset[i] ^ delta);
      if (coset_index.count(c)) {
        continue;
      }
      MyMatrix<Tint> Ge = scale * res.l_gram[i];
      std::optional<MyMatrix<T>> opt = GenusIndefiniteNeighbor<T, Tint>(
          Ge, l, GENUS_INDEFINITE_MAX_LINES, os);
      if (!opt) {
        // there are isotropic lines modulo l, as l does not divide 2 det and
        // the rank is >= 3, but none was met
#ifdef DEBUG_GENUS_INDEFINITE
        os << "GINDEF: no " << l << "-neighbor found\n";
#endif
        return {};
      }
      MyMatrix<T> M = *opt / UniversalScalarConversion<T, Tint>(scale);
      MyMatrix<Tint> M_red = reduce(M);
#ifdef SANITY_CHECK_GENUS_INDEFINITE
      if (GenusSymbolOfGram<T, Tint>(UniversalMatrixConversion<T, Tint>(M_red)) != s) {
        std::cerr << "GINDEF: a neighbor is not in the genus\n";
        throw TerminalException{1};
      }
#endif
      coset_index[c] = res.l_gram.size();
      res.l_gram.push_back(M_red);
      l_coset.push_back(c);
#ifdef DEBUG_GENUS_INDEFINITE
      os << "GINDEF: the coset " << c << " by a " << l << "-neighbor, "
         << res.l_gram.size() << " of " << res.n_class << " classes\n";
#endif
    }
#ifdef SANITY_CHECK_GENUS_INDEFINITE
    if (l > 100000) {
      std::cerr << "GINDEF: the primes up to 100000 do not generate A / K\n";
      throw TerminalException{1};
    }
#endif
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_GENUSINDEFINITE_H_
// clang-format on
