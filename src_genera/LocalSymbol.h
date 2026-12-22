// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALSYMBOL_H_
#define SRC_GENERA_LOCALSYMBOL_H_

// clang-format off
#include "LocalJordanBlock.h"
#include <sstream>
#include <string>
#include <vector>
// clang-format on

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
    elsewhere.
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
  int det() const {
    int res = 1;
    for (auto const &b : blocks) {
      res *= b.det;
    }
    return res;
  }
  int rank() const { return TotalRank(blocks); }
  auto operator<=>(LocalSymbol const &) const = default;
};

/*
  The text of a local symbol: (s,r,+-) per block, with ,n the norm and ,o
  the oddity when the symbol carries them. It is read back by
  ParseHermSymbol (HermitianGenusSeed_parsing.h) for the symbols without
  oddities.
 */
inline std::string LocalSymbolString(LocalSymbol const &sym) {
  std::ostringstream os;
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
