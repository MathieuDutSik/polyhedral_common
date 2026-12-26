// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALSYMBOL_H_
#define SRC_GENERA_LOCALSYMBOL_H_

// clang-format off
#include "LocalJordanBlock.h"
#include "ValuationOfZero.h"
#include "ExceptionsFunc.h"
#include <bit>
#include <compare>
#include <cstdint>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_LOCAL_SYMBOL
#endif


/*
  The square classes of K_P^* at a dyadic prime P (see the head of the
  file QuadraticDyadicSymbol.h): bit 0 the class of pi, the bit 1 + k f + j
  that of 1 + theta^j pi^{2k+1}, the bit 1 + e f that of 1 + 4 delta; the
  Hilbert pairing, hilbert[b] having its bit c set when (rep_b, rep_c)_P =
  -1.
 */
struct DyadicSquareClassData {
  int e = 0;
  int f = 0;
  std::vector<uint64_t> hilbert;
  int dim() const { return e * f + 2; }
  auto operator<=>(DyadicSquareClassData const &) const = default;
};

// The bit of the class of 1 + theta^j pi^{2k+1}, and that of 1 + 4 delta.
inline int DyadicLevelBit(int f, int k, int j) { return 1 + k * f + j; }
inline int DyadicTraceBit(int e, int f) { return 1 + e * f; }

// The Hilbert symbol of two classes.
inline int DyadicHilbert(DyadicSquareClassData const &D, uint64_t x,
                         uint64_t y) {
  int par = 0;
  for (int b = 0; b < D.dim(); b++) {
    if ((x >> b) & 1) {
      par += std::popcount(D.hilbert[b] & y);
    }
  }
  return (par % 2 == 0) ? 1 : -1;
}

/*
  The order of the quadratic defect of a unit class x (bit 0 not set):
  the least odd level with a bit, else 2 e for the bit of 1 + 4 delta, else
  VALUATION_OF_ZERO (a square).
 */
inline int DyadicUnitDefect(DyadicSquareClassData const &D, uint64_t x) {
#ifdef SANITY_CHECK_LOCAL_SYMBOL
  if (x & 1) {
    std::cerr << "LOCSYM: the defect of a class of odd valuation\n";
    throw TerminalException{1};
  }
#endif
  for (int k = 0; k < D.e; k++) {
    for (int j = 0; j < D.f; j++) {
      if ((x >> DyadicLevelBit(D.f, k, j)) & 1) {
        return 2 * k + 1;
      }
    }
  }
  if ((x >> DyadicTraceBit(D.e, D.f)) & 1) {
    return 2 * D.e;
  }
  return VALUATION_OF_ZERO;
}

/*
  The local symbol at a dyadic prime of a quadratic lattice as integer data
  (LocalSymbol.h): per Jordan component the scale s_i and the rank; the
  u_i = v(a_i) (norms), the weights w_i, the f_i; the classes of the norm
  generators a_i and of the determinants d_i of the components, and the
  Hasse invariant of each component; the square classes of P.
 */
struct QuadDyadicData {
  std::vector<int> weights;
  std::vector<int> fvals;
  std::vector<uint64_t> normgen_cls;
  std::vector<uint64_t> det_cls;
  std::vector<int> hasse;
  DyadicSquareClassData sq;
  auto operator<=>(QuadDyadicData const &) const = default;
};

/*
  The local symbol of a lattice at a prime p of K_0, the field fixed by the
  involution of the order (K_0 = K for a quadratic lattice over K, Q for a
  lattice over Z), with P the prime of E above p. One type for the lattices
  over Z, the quadratic lattices over a totally real field and the
  Hermitian lattices over a CM field:
  - blocks: the Jordan blocks (LocalJordanBlock.h), the scales in v_P, in
    increasing order;
  - norms: at a dyadic prime where the blocks do not determine the norms,
    the valuation v_p of the norm ideal of each block: at a ramified dyadic
    prime of a Hermitian lattice (Kirschmer, Definition 3.3.14), and over Z
    at 2 the scale s for a block of type I (odd) and s + 1 for a block of
    type II (even). Empty elsewhere;
  - oddities: over Z at 2, the oddity of each block, that of a compartment
    on its first block (Conway-Sloane, Chapter 15, 7.3-7.6), the det of a
    block being its sign (+1 for a unit part of +-1 mod 8). Empty
    elsewhere;
  - qdyadic: at a dyadic prime of a quadratic lattice over K, the
    invariants of O'Meara 93:28 (QuadDyadicData), the norms being the u_i
    and the det of a block 0 (its class is in qdyadic). Such a symbol is
    not canonical, the norm generators a_i and the determinants being
    classes of one Jordan splitting: two are compared by
    QuadDyadicSymbolEquivalent, not by ==.
  Over Z, the symbol at 2 is the canonical 2-adic symbol (GenusSymbol.h);
  at an odd prime the det of a block is its Legendre symbol, as for a
  quadratic block over K (the square class of the determinant).

  A genus symbol is the list of the local symbols at the primes of K_0
  where the lattice is not unimodular, or that are dyadic or ramified in
  E / K_0 (OrderGenusSymbol), the rank m over the order and the
  name of the prime of K_0.

  References:
  - J. H. Conway and N. J. A. Sloane, Sphere Packings, Lattices and Groups,
    3rd ed., Grundlehren 290, Springer, 1999. (Chapter 15, Sections 7.3-7.6:
    the p-adic symbols, the oddity and the canonical 2-adic symbol)
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Section 3.3: Theorem
    3.3.6, the symbols (s, r, d) at the good primes; Definition 3.3.14, the
    norms at the ramified dyadic primes)
 */
struct LocalSymbol {
  std::vector<LocalJordanBlock> blocks;
  std::vector<int> norms;
  std::vector<int> oddities;
  std::optional<QuadDyadicData> qdyadic;
  int det() const {
    int res = 1;
    for (auto const &b : blocks) {
      res *= b.det;
    }
    return res;
  }
  int rank() const { return TotalRank(blocks); }
  // the valuation of the determinant, sum of scale * rank over the blocks
  int det_valuation() const {
    int res = 0;
    for (auto const &b : blocks) {
      res += b.scale * b.rank;
    }
    return res;
  }
  auto operator<=>(LocalSymbol const &) const = default;
};

/*
  The text of a local symbol: (s,r,+-) per block, with ,n the norm and ,o
  the oddity when the symbol carries them. It is read back by
  ParseHermSymbol (HermitianGenusSeed_parsing.h) for the symbols without
  oddities. At a dyadic prime of a quadratic lattice: (s,r,u,w,a,d,h) per
  block, the classes a of the norm generator and d of the determinant in
  hexadecimal, h the Hasse invariant, then f=[...].
 */
inline std::string LocalSymbolString(LocalSymbol const &sym) {
  std::ostringstream os;
  if (sym.qdyadic) {
    QuadDyadicData const &Q = *sym.qdyadic;
    for (size_t i = 0; i < sym.blocks.size(); i++) {
      auto const &b = sym.blocks[i];
      os << "(" << b.scale << "," << b.rank << "," << sym.norms[i] << ","
         << Q.weights[i] << "," << std::hex << Q.normgen_cls[i] << ","
         << Q.det_cls[i] << std::dec << "," << (Q.hasse[i] == 1 ? "+" : "-")
         << ")";
    }
    os << "f=[";
    for (size_t i = 0; i < Q.fvals.size(); i++) {
      os << (i > 0 ? "," : "") << Q.fvals[i];
    }
    os << "]";
    return os.str();
  }
  for (size_t i = 0; i < sym.blocks.size(); i++) {
    auto const &b = sym.blocks[i];
    os << "(" << b.scale << "," << b.rank << "," << (b.det == 1 ? "+" : "-");
    if (!sym.norms.empty()) {
      os << "," << sym.norms[i];
    }
    if (!sym.oddities.empty()) {
      os << ",o" << sym.oddities[i];
    }
    os << ")";
  }
  return os.str();
}

/*
  Whether two local symbols at the same dyadic prime of quadratic lattices
  over K (qdyadic set, the same square classes) are those of isometric
  lattices: the spaces are isometric (the same rank, determinant class and
  Hasse invariant, O'Meara 63:20), and the conditions of O'Meara 93:28 hold
  (Kirschmer, Theorem 3.3.13; Hecke.jl, == of QuadLocalGenus): the same
  ranks, scales, u_i and w_i; d(a_i / b_i) >= w_i - u_i for the norm
  generators a_i, b_i; and for the partial determinants d_i, e_i of the
  first i + 1 components, d(d_i / e_i) >= f_i, with, when f_i > 2 e + u_i -
  w_i (or with i + 1 for i), the space of the first i + 1 components of
  the first lattice embedded in that of the second plus <b_i> (resp.
  <b_{i+1}>), here by the equality of the Hasse invariants of the spaces
  L^(i) + <c> and M^(i) + <b>, c the class making their determinants
  equal. The Hasse invariant of an orthogonal sum is h(X) h(Y) (dX, dY).
 */
inline bool QuadDyadicSymbolEquivalent(LocalSymbol const &a,
                                       LocalSymbol const &b) {
#ifdef SANITY_CHECK_LOCAL_SYMBOL
  if (!a.qdyadic || !b.qdyadic || a.qdyadic->sq != b.qdyadic->sq) {
    std::cerr << "LOCSYM: two dyadic quadratic symbols of different square "
                 "classes\n";
    throw TerminalException{1};
  }
#endif
  QuadDyadicData const &A = *a.qdyadic;
  QuadDyadicData const &B = *b.qdyadic;
  DyadicSquareClassData const &D = A.sq;
  size_t t = a.blocks.size();
  if (t != b.blocks.size()) {
    return false;
  }
  for (size_t i = 0; i < t; i++) {
    if (a.blocks[i].scale != b.blocks[i].scale ||
        a.blocks[i].rank != b.blocks[i].rank) {
      return false;
    }
  }
  if (a.norms != b.norms || A.weights != B.weights) {
    return false;
  }
  // the spaces: the Hasse invariant and the determinant class of the sum
  // of the first n_comp components
  struct HasseDet {
    int hasse;
    uint64_t det_cls;
    bool operator==(HasseDet const &) const = default;
  };
  auto hasse_det = [&](QuadDyadicData const &Q, size_t n_comp) -> HasseDet {
    int h = 1;
    uint64_t d = 0;
    for (size_t i = 0; i < n_comp; i++) {
      h *= Q.hasse[i] * DyadicHilbert(D, d, Q.det_cls[i]);
      d ^= Q.det_cls[i];
    }
    return {h, d};
  };
  if (hasse_det(A, t) != hasse_det(B, t)) {
    return false;
  }
  for (size_t k = 0; k < t; k++) {
    uint64_t r = A.normgen_cls[k] ^ B.normgen_cls[k];
    if (DyadicUnitDefect(D, r) < A.weights[k] - b.norms[k]) {
      return false;
    }
  }
  int e = D.e;
  for (size_t i = 0; i + 1 < t; i++) {
    auto [h1, d1] = hasse_det(A, i + 1);
    auto [h2, d2] = hasse_det(B, i + 1);
    uint64_t dq = d1 ^ d2;
#ifdef SANITY_CHECK_LOCAL_SYMBOL
    if (dq & 1) {
      std::cerr << "LOCSYM: partial determinants of different valuations\n";
      throw TerminalException{1};
    }
#endif
    if (DyadicUnitDefect(D, dq) < A.fvals[i]) {
      return false;
    }
    // L^(i) + <d1 d2 c> against M^(i) + <c>
    auto embeds = [&](uint64_t c) -> bool {
      return h1 * DyadicHilbert(D, d1, d1 ^ d2 ^ c) ==
             h2 * DyadicHilbert(D, d2, c);
    };
    if (A.fvals[i] > 2 * e + a.norms[i + 1] - B.weights[i + 1] &&
        !embeds(B.normgen_cls[i + 1])) {
      return false;
    }
    if (A.fvals[i] > 2 * e + a.norms[i] - B.weights[i] &&
        !embeds(B.normgen_cls[i])) {
      return false;
    }
  }
  return true;
}

// A prime of K_0 of a genus symbol: its rational prime, its name and its
// local symbol.
template <typename Tint> struct GenusSymbolEntry {
  Tint ell;
  std::string name;
  LocalSymbol sym;
};

template <typename Tint> struct OrderGenusSymbol {
  int m;
  std::vector<GenusSymbolEntry<Tint>> entries;
};

/*
  Whether the genus of a symbol of integral quadratic lattices over K (or
  over Z) is even, its norm ideal in 2 O_K: at every dyadic prime P, of
  ramification index e, the norm valuations of the blocks are at least e
  (they are the u_i of the qdyadic symbols, and over Z at 2 the norms s
  or s + 1 of the blocks of type I or II, e = 1). The symbol has an entry
  at every dyadic prime, and the norm is the scale at the others.
 */
template <typename Tint>
bool QuadOrderGenusSymbolIsEven(OrderGenusSymbol<Tint> const &g) {
  for (auto const &ent : g.entries) {
    if (ent.ell != 2) {
      continue;
    }
    int e = ent.sym.qdyadic ? ent.sym.qdyadic->sq.e : 1;
    for (int u : ent.sym.norms) {
      if (u < e) {
        return false;
      }
    }
  }
  return true;
}

/*
  Whether two genus symbols of quadratic lattices over the same order (or
  over Z) are those of one genus: the same rank and primes, and at each
  prime equal symbols, or equivalent ones at a dyadic prime of K
  (QuadDyadicSymbolEquivalent). Not for Hermitian lattices, whose symbols
  at the ramified primes are compared by HermLocalSymbolEquivalent.
 */
template <typename Tint>
bool QuadOrderGenusSymbolEquivalent(OrderGenusSymbol<Tint> const &a,
                                    OrderGenusSymbol<Tint> const &b) {
  if (a.m != b.m || a.entries.size() != b.entries.size()) {
    return false;
  }
  for (size_t i = 0; i < a.entries.size(); i++) {
    GenusSymbolEntry<Tint> const &x = a.entries[i];
    GenusSymbolEntry<Tint> const &y = b.entries[i];
    if (x.ell != y.ell || x.name != y.name) {
      return false;
    }
    if (x.sym.qdyadic) {
      if (!y.sym.qdyadic || !QuadDyadicSymbolEquivalent(x.sym, y.sym)) {
        return false;
      }
    } else if (!(x.sym == y.sym)) {
      return false;
    }
  }
  return true;
}

template <typename Tint>
std::string OrderGenusSymbolString(OrderGenusSymbol<Tint> const &G) {
  std::ostringstream os;
  os << "m=" << G.m;
  for (auto const &e : G.entries) {
    os << "; " << e.name << ": " << LocalSymbolString(e.sym);
  }
  return os.str();
}

// clang-format off
#endif  // SRC_GENERA_LOCALSYMBOL_H_
// clang-format on
