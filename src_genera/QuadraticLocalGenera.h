// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICLOCALGENERA_H_
#define SRC_GENERA_QUADRATICLOCALGENERA_H_

// clang-format off
#include "QuadraticDyadicSymbol.h"
#include "HermitianGenera.h"
#include "COMB_Combinatorics.h"
#include <array>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_LOCAL_GENERA
#endif

/*
  The local genera of quadratic lattices over a number field K at a prime P,
  of rank m, of determinant of valuation dv and with the scales of the
  Jordan components in [min_scale, max_scale], as Hecke.jl's
  quadratic_local_genera gives them.

  At an odd P a local genus is its Jordan blocks (s, r, eps), eps the square
  class of det / pi^{s r} (O'Meara 92:2): every choice of the eps.

  At a dyadic P (e = v_P(2)), a local genus is an orthogonal sum of pi^s
  times unimodular lattices, one per scale. The unimodular lattices of rank
  r are those of Kirschmer, Proposition 3.3.11: by their weight w, norm
  generator alpha, determinant d and Witt invariant, with Gram matrices
  sums of the binary A(a, b) = [[a, 1], [1, b]] and at an odd r one rank
  one lattice <c> (QuadUnimodularGramDyadic). The list of the possible
  (w, alpha, d, Witt) (QuadUnimodularBlocksDyadic) is that of Hecke.jl
  (_unimodular_jordan_block): d over the unit square classes; for an odd r
  the norm is O, w is e (r = 1) or an odd w < e, or e for an even e; for an
  even r the norm valuation n is in [0, e], w in [n, e] of the parity
  opposite to n, or e, alpha over the classes pi^n u up to the equivalence
  a ~ b when d(a / b) >= w - n and (a, -a disc) = (b, -b disc). Each
  sequence of choices gives a lattice, of which the local symbol
  (QuadDyadicLocalSymbol) is computed, and the equivalent symbols
  (QuadDyadicSymbolEquivalent) are kept once, the first lattice of each
  being its representative.

  The unit square classes are the classes of DyadicSquareClasses with the
  bit of pi not set; D = 1 + 4 delta, of quadratic defect 4, is the Kummer
  generator of the unramified quadratic extension, rho = (1 - D) / 4 a unit;
  the class of a unit u normalized so that u - 1 generates its quadratic
  defect is the unit of QuadDefectUnit (Hecke: _find_special_class).

  References:
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Proposition 3.3.11 and
    Remark 3.3.12: the unimodular lattices at a dyadic prime)
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (92:2, the lattices at an odd prime; 93:28, the
    dyadic ones)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (QuadForm/Quad/Genus.jl: _unimodular_jordan_block,
    _quadratic_unimodular_lattice_dyadic, local_jordan_decompositions)
 */

// A local genus: its symbol, and at a dyadic prime a Gram matrix over K of
// a lattice of it (empty at an odd prime).
template <typename T> struct QuadLocalGenus {
  LocalSymbol sym;
  FieldGram<T> gram;
};

// A unimodular lattice at a dyadic prime by its invariants (Kirschmer,
// Proposition 3.3.11): weight w, norm generator alpha, determinant d, Witt
// invariant witt.
template <typename T> struct QuadUnimodularDyadic {
  int w;
  ElemE<T> alpha;
  ElemE<T> d;
  int witt;
};

// A unit square class, its code (bit 0 not set), and a unit u of it.
template <typename T> struct DyadicUnitClass {
  uint64_t cls;
  ElemE<T> u;
};

// The units of the square classes, in the order of the classes.
template <typename T>
std::vector<DyadicUnitClass<T>>
DyadicUnitClassRepresentatives(DyadicSquareClasses<T> const &C,
                               NumberField<T> const &K) {
  int dim = C.data.dim();
  if (dim >= 64) {
    std::cerr << "QLGEN: the listing of the 2^" << dim - 1
              << " unit square classes is not done\n";
    throw TerminalException{1};
  }
  std::vector<DyadicUnitClass<T>> res;
  for (uint64_t x = 0; x < (uint64_t(1) << dim); x += 2) {
    ElemE<T> u = EOne(K);
    for (int b = 1; b < dim; b++) {
      if ((x >> b) & 1) {
        u = EMul(u, C.reps[b], K);
      }
    }
    res.push_back({x, u});
  }
  return res;
}

// The binary A(a, b) = [[a, 1], [1, b]], and the rank one <a>.
template <typename T>
FieldGram<T> QuadBinaryGram(ElemE<T> const &a, ElemE<T> const &b,
                            NumberField<T> const &K) {
  FieldGram<T> G(2, K);
  G(0, 0) = a;
  G(0, 1) = EOne(K);
  G(1, 0) = EOne(K);
  G(1, 1) = b;
  return G;
}

template <typename T>
FieldGram<T> QuadRankOneGram(ElemE<T> const &a, NumberField<T> const &K) {
  FieldGram<T> G(1, K);
  G(0, 0) = a;
  return G;
}

/*
  The Gram matrix of the unimodular lattice of rank m with the invariants
  (w, alpha, d, witt) at the dyadic prime P (Kirschmer, Proposition 3.3.11
  and Remark 3.3.12; Hecke.jl: _quadratic_unimodular_lattice_dyadic).
 */
template <typename T>
FieldGram<T> QuadUnimodularGramDyadic(PrimeIdealLocal<T> &P,
                                 DyadicSquareClasses<T> const &C, int m,
                                 QuadUnimodularDyadic<T> const &U) {
  NumberField<T> const &K = P.K;
  FiniteField const &F = P.F;
  if (m == 1) {
    return QuadRankOneGram(U.d, K);
  }
  [[maybe_unused]] int e = P.e;
  ElemE<T> zero = EZero(K);
  ElemE<T> D = C.reps[DyadicTraceBit(C.data.e, C.data.f)];
  ElemE<T> rho = EScale(T(1) / T(4), ESub(EOne(K), D, K), K);
  ElemE<T> pw = PiPower(U.w, P);
  ElemE<T> pw_inv = EInv(pw, K);
  std::vector<FieldGram<T>> mats;
  if (m % 2 != 0) {
    int r = (m - 1) / 2;
    ElemE<T> sgn = (r % 2 == 0) ? EOne(K) : ENeg(EOne(K), K);
    if (U.witt == 1) {
      mats.push_back(QuadBinaryGram(pw, zero, K));
      mats.push_back(QuadRankOneGram(EMul(sgn, U.d, K), K));
    } else {
      mats.push_back(QuadBinaryGram(pw, EMul(EScale(T(4), rho, K), pw_inv, K), K));
      mats.push_back(QuadRankOneGram(EMul(EInv(D, K), EMul(sgn, U.d, K), K), K));
    }
    for (int i = 0; i < r - 1; i++) {
      mats.push_back(QuadBinaryGram(zero, zero, K));
    }
    return FieldGramBlockDiagonal(mats, K);
  }
  int r = m / 2;
  ElemE<T> dd = (m % 4 == 0 || m % 4 == 1) ? U.d : ENeg(U.d, K);
  ElemE<T> gamma = ESub(QuadDefectUnit(dd, P, F).unit, EOne(K), K);
  ElemE<T> ainv = EInv(U.alpha, K);
  // the norm generator alpha is nonzero
  int va = LocalVal(U.alpha, P).value();
  if ((va + U.w) % 2 == 0) {
#ifdef SANITY_CHECK_QUADRATIC_LOCAL_GENERA
    if (U.w != e) {
      std::cerr << "QLGEN: an even v(alpha) + w with w != e\n";
      throw TerminalException{1};
    }
#endif
    mats.push_back(QuadBinaryGram(U.alpha, ENeg(EMul(gamma, ainv, K), K), K));
    for (int i = 0; i < r - 1; i++) {
      mats.push_back(QuadBinaryGram(zero, zero, K));
    }
  } else if (r == 1) {
    mats.push_back(QuadBinaryGram(U.alpha, ENeg(EMul(gamma, ainv, K), K), K));
  } else {
    ElemE<T> opg = EAdd(EOne(K), gamma, K);
    if (U.witt == HilbertSymbolDyadic(U.alpha, opg, P, F)) {
      mats.push_back(QuadBinaryGram(U.alpha, ENeg(EMul(gamma, ainv, K), K), K));
      mats.push_back(QuadBinaryGram(pw, zero, K));
    } else {
      mats.push_back(QuadBinaryGram(
          U.alpha, ENeg(EMul(ESub(gamma, EScale(T(4), rho, K), K), ainv, K), K), K));
      mats.push_back(QuadBinaryGram(pw, EMul(EScale(T(4), rho, K), pw_inv, K), K));
    }
    for (int i = 0; i < r - 2; i++) {
      mats.push_back(QuadBinaryGram(zero, zero, K));
    }
  }
  return FieldGramBlockDiagonal(mats, K);
}

/*
  The possible invariants (w, alpha, d, witt) of a unimodular lattice of
  rank m at the dyadic prime P (Hecke.jl: _unimodular_jordan_block; see the
  head of the file). Two may give isometric lattices: the local genera are
  kept up to equivalence afterwards.
 */
template <typename T>
std::vector<QuadUnimodularDyadic<T>>
QuadUnimodularBlocksDyadic(PrimeIdealLocal<T> &P,
                           DyadicSquareClasses<T> const &C, int m) {
  NumberField<T> const &K = P.K;
  FiniteField const &F = P.F;
  int e = P.e;
  DyadicSquareClassData const &SD = C.data;
  std::vector<DyadicUnitClass<T>> U =
      DyadicUnitClassRepresentatives(C, K);
  std::vector<QuadUnimodularDyadic<T>> res;
  if (m % 2 != 0) {
    int r = (m - 1) / 2;
    std::vector<int> weights;
    if (m == 1) {
      weights.push_back(e);
    } else {
      for (int i = 1; i <= e; i += 2) {
        weights.push_back(i);
      }
      if (e % 2 == 0) {
        weights.push_back(e);
      }
    }
    ElemE<T> D = C.reps[DyadicTraceBit(SD.e, SD.f)];
    ElemE<T> invD = EInv(D, K);
    ElemE<T> sgn = (r % 2 == 0) ? EOne(K) : ENeg(EOne(K), K);
    for (int w : weights) {
      for (auto const &[cls, d] : U) {
        res.push_back({w, EMul(sgn, d, K), d, 1});
        // Hecke.jl takes the Witt invariant -1 only for w != e, which
        // misses lattices: over Z_2 (e = 1) it omits <1, 1, 1>, <1, 1, 5>,
        // <3, 3, 3> and <3, 3, 7>
        if (m > 1) {
          res.push_back({w, EMul(invD, EMul(sgn, d, K), K), d, -1});
        }
      }
    }
    return res;
  }
  int r = m / 2;
  for (int n = 0; n <= e; n++) {
    std::vector<int> weights;
    for (int j = n; j <= e; j++) {
      if ((j - n) % 2 != 0) {
        weights.push_back(j);
      }
    }
    if ((e - n) % 2 == 0 && (weights.empty() || weights.back() != e)) {
      weights.push_back(e);
    }
    ElemE<T> pn = PiPower(n, P);
    for (int w : weights) {
      for (auto const &[cls_d, d] : U) {
        ElemE<T> dis = (m % 4 == 0 || m % 4 == 1) ? d : ENeg(d, K);
        ElemE<T> gamma = ESub(QuadDefectUnit(dis, P, F).unit, EOne(K), K);
        if (LocalVal(gamma, P) < w + n) {
          continue;
        }
#ifdef SANITY_CHECK_QUADRATIC_LOCAL_GENERA
        if ((n + w) % 2 == 0 && w != e) {
          std::cerr << "QLGEN: an even n + w with w != e\n";
          throw TerminalException{1};
        }
#endif
        // the norm generators pi^n u up to d(a / b) >= w - n and the same
        // (a, -a dis) (Hecke.jl: _representatives_for_equivalence_and_witt)
        uint64_t c_cls = DyadicSquareClassOf(ENeg(dis, K), C, P);
        uint64_t pn_cls = (n % 2 != 0) ? uint64_t(1) : uint64_t(0);
        // the classes of the norm generators kept, with their Hilbert
        // symbols
        struct KeptClass {
          uint64_t cls;
          int hilbert;
        };
        std::vector<KeptClass> kept;
        std::vector<ElemE<T>> normgens;
        for (auto const &[cls_u, u] : U) {
          uint64_t a_cls = pn_cls ^ cls_u;
          int hi = DyadicHilbert(SD, a_cls, a_cls ^ c_cls);
          bool is_new = true;
          for (auto const &[cls_k, hk] : kept) {
            if (hk == hi && DyadicUnitDefect(SD, cls_u ^ cls_k) >= w - n) {
              is_new = false;
              break;
            }
          }
          if (is_new) {
            kept.push_back({cls_u, hi});
            normgens.push_back(EMul(pn, u, K));
          }
        }
        for (size_t k = 0; k < normgens.size(); k++) {
          ElemE<T> const &ng = normgens[k];
          int hi = kept[k].hilbert;
          bool odd = (n + w) % 2 != 0;
          if (r == 1 && odd) {
            bool ok = (w == e) || (e > w && !EIsZero(gamma, K) &&
                                   w == LocalVal(gamma, P) - n);
            if (!ok) {
              continue;
            }
          }
          if ((m == 2 && odd) || !odd) {
            res.push_back({w, ng, d, hi});
          } else {
            res.push_back({w, ng, d, 1});
            res.push_back({w, ng, d, -1});
          }
        }
      }
    }
  }
  return res;
}

/*
  The local genera at the dyadic prime P: the sequences (s, r) of scales in
  [min_scale, max_scale], of total rank m and sum s r = dv
  (HermGeneraScaleRanks), each block pi^s times a unimodular lattice of
  QuadUnimodularBlocksDyadic, the equivalent symbols kept once.
 */
template <typename T>
std::vector<QuadLocalGenus<T>>
QuadLocalGeneraDyadic(PrimeIdealLocal<T> &P, DyadicSquareClasses<T> const &C,
                      int m, int dv, int min_scale, int max_scale) {
  NumberField<T> const &K = P.K;
  std::vector<std::vector<std::array<int, 2>>> l_sr;
  HermGeneraScaleRanks(m, min_scale, max_scale, dv, l_sr);
  std::unordered_map<int, std::vector<QuadUnimodularDyadic<T>>> blocks_of_rank;
  std::vector<QuadLocalGenus<T>> res;
  for (auto const &sr : l_sr) {
    std::vector<std::vector<FieldGram<T>>> choices;
    for (auto const &[s, r] : sr) {
      if (blocks_of_rank.count(r) == 0) {
        blocks_of_rank[r] = QuadUnimodularBlocksDyadic(P, C, r);
      }
      ElemE<T> ps = PiPower(s, P);
      std::vector<FieldGram<T>> l;
      for (auto const &U : blocks_of_rank[r]) {
        l.push_back(QuadUnimodularGramDyadic(P, C, r, U).scaled(ps, K));
      }
      choices.push_back(std::move(l));
    }
    std::vector<int> sizes;
    for (auto const &l : choices) {
      sizes.push_back(UniversalScalarConversion<int, size_t>(l.size()));
    }
    BlockIterationMultiple BlIter(sizes);
    for (std::vector<int> const &idx : BlIter) {
      std::vector<FieldGram<T>> parts;
      for (size_t i = 0; i < choices.size(); i++) {
        parts.push_back(choices[i][idx[i]]);
      }
      FieldGram<T> G = FieldGramBlockDiagonal(parts, K);
      LocalSymbol sym = QuadDyadicLocalSymbol(G, P, C);
#ifdef SANITY_CHECK_QUADRATIC_LOCAL_GENERA
      if (sym.blocks.size() != sr.size()) {
        std::cerr << "QLGEN: a lattice of another Jordan type\n";
        throw TerminalException{1};
      }
      for (size_t i = 0; i < sr.size(); i++) {
        if (sym.blocks[i].scale != sr[i][0] || sym.blocks[i].rank != sr[i][1]) {
          std::cerr << "QLGEN: a lattice of another Jordan type\n";
          throw TerminalException{1};
        }
      }
#endif
      bool is_new = true;
      for (auto const &g : res) {
        if (QuadDyadicSymbolEquivalent(g.sym, sym)) {
          is_new = false;
          break;
        }
      }
      if (is_new) {
        res.push_back({std::move(sym), std::move(G)});
      }
    }
  }
  return res;
}

/*
  The local genera at an odd prime: the blocks (s, r, eps) of the sequences
  of HermGeneraScaleRanks, with both classes eps for each block.
 */
template <typename T>
std::vector<QuadLocalGenus<T>> QuadLocalGeneraOdd(int m, int dv, int min_scale,
                                                  int max_scale) {
  std::vector<std::vector<std::array<int, 2>>> l_sr;
  HermGeneraScaleRanks(m, min_scale, max_scale, dv, l_sr);
  std::vector<QuadLocalGenus<T>> res;
  for (auto const &sr : l_sr) {
    size_t t = sr.size();
    if (t >= 63) {
      std::cerr << "QLGEN: more than 62 Jordan blocks is not done\n";
      throw TerminalException{1};
    }
    for (uint64_t mask = 0; mask < (uint64_t(1) << t); mask++) {
      QuadLocalGenus<T> g;
      for (size_t i = 0; i < t; i++) {
        g.sym.blocks.push_back({sr[i][0], sr[i][1], ((mask >> i) & 1) ? -1 : 1});
      }
      res.push_back(std::move(g));
    }
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICLOCALGENERA_H_
// clang-format on
