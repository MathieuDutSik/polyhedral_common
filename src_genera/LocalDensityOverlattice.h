// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALDENSITYOVERLATTICE_H_
#define SRC_GENERA_LOCALDENSITYOVERLATTICE_H_

// clang-format off
#include "CheckedArithmetic.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "LocalDensityBadPrimes.h"
#include "LocalJordanBlock.h"
#include "MAT_MatrixInt.h"
#include "MAT_MatrixModPrime.h"
#include "MatrixUtilities.h"
#include "RustHash.h"
#include <algorithm>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
// clang-format on

#ifdef TIMINGS
# define TIMINGS_LOCAL_DENSITY_OVERLATTICE
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
#endif

/*
  The local densities alpha_p(S, T) of the representations of lattices, by
  the gluing into a unimodular lattice over the overlattices and the Siegel
  series at the unimodular targets, the local symbols (with the canonical
  2-adic symbol), and the representation masses M_S / mass(G) they give.

  References:
  - J. H. Conway and N. J. A. Sloane, Sphere Packings, Lattices and Groups,
    3rd ed., Grundlehren 290, Springer, 1999. (Chapter 15, Sections 7.5-7.6:
    the equivalences of Jordan decompositions, the canonical 2-adic symbol)
  - C. L. Siegel, Über die analytische Theorie der quadratischen Formen, Ann. of
    Math. (2) 36 (1935), 527-606. (local densities, representation masses)
  - Y. Kitaoka, Arithmetic of Quadratic Forms, Cambridge Tracts in Math. 106,
    Cambridge University Press, 1993. (Section 5.6: the local densities,
    Lemmas 5.6.4-5.6.5; Section 6.8: the Minkowski-Siegel formula)
  - V. V. Nikulin, Integral symmetric bilinear forms and some of their
    applications, Math. USSR Izv. 14 (1980), 103-167. (discriminant forms,
    gluing)
  - The Sage Developers, SageMath, the Sage Mathematics Software System,
    https://www.sagemath.org. (canonical_2_adic_reduction, symbol_tuple_list)
 */

//
// Local isometry classes
//

// The Jordan invariants at an odd prime: for every level, its rank and the
// Legendre symbol of the product of its units (of T / 2; the factor 2 is a
// unit and changes the classes of both sides alike).
template <typename Tint> struct OddUnitLevel {
  int rank = 0;
  // the product of the units of the level, modulo p
  Tint unit_product = Tint(1);
};

template <typename Tint>
std::vector<LocalJordanBlock>
OddLocalSymbolFromClasses(std::vector<PadicClass<Tint>> const &classes,
                          Tint const &p) {
  std::map<int, OddUnitLevel<Tint>> levels;
  for (auto const &c : classes) {
    OddUnitLevel<Tint> &lv = levels[c.val];
    lv.rank++;
    lv.unit_product = ResidueProduct(lv.unit_product, c.unit, p);
  }
  std::vector<LocalJordanBlock> res;
  for (auto const &[val, lv] : levels) {
    res.push_back({val, lv.rank, jacobi_symbol(lv.unit_product, p)});
  }
  return res;
}

template <typename T, typename Tint>
std::vector<LocalJordanBlock> OddLocalSymbol(MyMatrix<T> const &Gram,
                                               Tint const &p) {
  return OddLocalSymbolFromClasses(OddDiagonalClasses<T, Tint>(Gram, p), p);
}

/*
  The canonical 2-adic symbol of an even lattice (Conway-Sloane, Sphere
  Packings, Lattices and Groups, ch. 15, Sec. 7.5-7.6; the reduction follows
  Sage's canonical_2_adic_reduction): one quintuple (scale exponent, rank,
  determinant, type, oddity) per Jordan component, the determinants reduced
  to +-1, the oddities fused over the compartments and the signs walked to
  the front of every train. Two 2-adic lattices are isometric iff their
  canonical symbols are equal.
 */
inline std::vector<TwoAdicComponent>
CanonicalTwoAdicReduction(std::vector<TwoAdicComponent> sym) {
  for (auto &c : sym) {
    c.sign = (c.sign == 1 || c.sign == 7) ? 1 : -1;
  }
  // compartments: maximal runs of odd components of consecutive scales
  std::vector<std::vector<int>> compartments;
  {
    int i = 0, r = UniversalScalarConversion<int, size_t>(sym.size());
    while (i < r) {
      if (sym[i].type == 1) {
        int v = sym[i].scale;
        std::vector<int> c;
        while (i < r && sym[i].type == 1 && sym[i].scale == v) {
          c.push_back(i);
          i++;
          v++;
        }
        compartments.push_back(c);
      } else {
        i++;
      }
    }
  }
  for (auto const &compart : compartments) {
    int oddity = 0;
    for (int i : compart) {
      oddity += sym[i].oddity;
      sym[i].oddity = 0;
    }
    sym[compart[0]].oddity = ResModSigned(oddity, 8);
  }
  // trains
  std::vector<std::vector<int>> trains;
  {
    std::vector<TwoAdicComponent> ext = sym;
    ext.push_back({sym.back().scale + 1, 0, 1, 0, 0});
    std::vector<int> new_train{0};
    for (size_t i = 1; i + 1 < ext.size(); i++) {
      auto const &prev = ext[i - 1];
      auto const &cur = ext[i];
      if (cur.scale - prev.scale > 2) {
        trains.push_back(new_train);
        new_train = {UniversalScalarConversion<int, size_t>(i)};
      } else if (cur.scale - prev.scale == 2 && cur.type * prev.type == 0) {
        trains.push_back(new_train);
        new_train = {UniversalScalarConversion<int, size_t>(i)};
      } else if (prev.type == 0 && cur.type == 0) {
        trains.push_back(new_train);
        new_train = {UniversalScalarConversion<int, size_t>(i)};
      } else {
        new_train.push_back(UniversalScalarConversion<int, size_t>(i));
      }
    }
    trains.push_back(new_train);
  }
  for (auto const &train : trains) {
    int t = UniversalScalarConversion<int, size_t>(train.size());
    for (int i = 0; i < t - 1; i++) {
      int t1 = train[t - i - 1];
      if (sym[t1].sign == -1) {
        sym[t1].sign = 1;
        sym[t1 - 1].sign *= -1;
        for (auto const &compart : compartments) {
          bool in = std::find(compart.begin(), compart.end(), t1 - 1) != compart.end() ||
                    std::find(compart.begin(), compart.end(), t1) != compart.end();
          if (in) {
            sym[compart[0]].oddity =
                ResModSigned(sym[compart[0]].oddity + 4, 8);
          }
        }
      }
    }
  }
  return sym;
}

// The 2-adic symbol of an even Gram matrix, from one Jordan splitting:
// a unit u at level e of T / 2 is an odd component 2^{e+1} u of T; the
// binary blocks h (det -1 = 7) and y (det 3) of level e are components of
// scale 2^e. Neither adds to the oddity: <u> + y = <3u, -u, -u> and
// <u> + h = <u, 1, -1> have the oddity u of <u>. The determinants are kept
// mod 8 (Sage's symbol_tuple_list); they depend on the decomposition, the
// canonical symbol below does not.
template <typename Tint>
std::vector<TwoAdicComponent>
TwoAdicSymbolFromSplitting(std::vector<SiegelJordanBlock<Tint>> const &blocks) {
  std::map<int, TwoAdicComponent> comp;
  for (auto const &b : blocks) {
    int s = (b.kind == SiegelBlockKind::Unit) ? b.e + 1 : b.e;
    auto iter = comp.find(s);
    if (iter == comp.end()) {
      iter = comp.emplace(s, TwoAdicComponent{s, 0, 1, 0, 0}).first;
    }
    auto &c = iter->second;
    if (b.kind == SiegelBlockKind::Unit) {
      int u8 = UniversalScalarConversion<int, T_residue>(
          ResModOf(b.unit, T_residue(8)));
      c.rank += 1;
      c.sign = (c.sign * u8) % 8;
      c.type = 1;
      c.oddity = (c.oddity + u8) % 8;
    } else if (b.kind == SiegelBlockKind::H) {
      c.rank += 2;
      c.sign = (c.sign * 7) % 8;
    } else {
      c.rank += 2;
      c.sign = (c.sign * 3) % 8;
    }
  }
  std::vector<TwoAdicComponent> sym;
  for (auto &kv : comp) {
    if (kv.second.type == 0) {
      kv.second.oddity = 0;
    }
    sym.push_back(kv.second);
  }
  return sym;
}

template <typename T, typename Tint>
std::vector<TwoAdicComponent> TwoAdicSymbolRaw(MyMatrix<T> const &Gram) {
  return TwoAdicSymbolFromSplitting(JordanSplitting2<T, Tint>(Gram / T(2)));
}

template <typename T, typename Tint>
std::vector<TwoAdicComponent> TwoAdicSymbol(MyMatrix<T> const &Gram) {
  return CanonicalTwoAdicReduction(TwoAdicSymbolRaw<T, Tint>(Gram));
}

// The local symbol at p flattened to integers: equal iff locally isometric
template <typename T, typename Tint>
std::vector<int> LocalSymbolKey(MyMatrix<T> const &Gram, Tint const &p) {
  std::vector<int> key;
  if (p == 2) {
    for (auto const &c : TwoAdicSymbol<T, Tint>(Gram)) {
      key.insert(key.end(), {c.scale, c.rank, c.sign, c.type, c.oddity});
    }
  } else {
    for (auto const &c : OddLocalSymbol<T, Tint>(Gram, p)) {
      key.insert(key.end(), {c.scale, c.rank, c.det});
    }
  }
  return key;
}

/*
  The largest modulus M = p^{v_det+5} of LocalSymbolKeyModular: its residues
  below 2^30 keep the products of the 2 x 2 pivots below 2^60, in int64_t.
 */
inline constexpr T_residue LOCAL_SYMBOL_KEY_MAX_MODULUS = T_residue(1) << 30;

/*
  The local symbol key of Gram from its residues modulo M = p^{v_det+5},
  v_det the valuation of its determinant, or nothing when M exceeds
  LOCAL_SYMBOL_KEY_MAX_MODULUS or the precision does not suffice. The
  entries of Gram are of type int64_t, T_residue or an unbounded integer.
 */
template <typename Tval, typename Tint>
std::optional<std::vector<int>>
LocalSymbolKeyModular(MyMatrix<Tval> const &Gram, Tint const &p_T, int v_det) {
  if (p_T > UniversalScalarConversion<Tint, T_residue>(
                LOCAL_SYMBOL_KEY_MAX_MODULUS)) {
    return {};
  }
  T_small_prime p = UniversalScalarConversion<T_small_prime, Tint>(p_T);
  PrimeField const F_p{p};
  int n = Gram.rows();
  int K = v_det + 5;
  T_residue M = 1;
  for (int i = 0; i < K; i++) {
    if (M > LOCAL_SYMBOL_KEY_MAX_MODULUS / p) {
      return {};
    }
    M *= p;
  }
  ResidueRing const R_M{M};
  ModMatrix A(n, n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if constexpr (std::is_same_v<Tval, int64_t>) {
        A(i, j) = ResModSigned(Gram(i, j), M);
      } else if constexpr (std::is_same_v<Tval, T_residue>) {
        A(i, j) = Gram(i, j) % M;
      } else {
        A(i, j) = ResModOf<Tval>(Gram(i, j), M);
      }
    }
  }
  std::vector<int> active(n);
  for (int i = 0; i < n; i++) {
    active[i] = i;
  }
  auto remove = [&](int i) -> void {
    active.erase(std::find(active.begin(), active.end(), i));
  };
  T_residue pe_div;
  std::vector<SiegelJordanBlock<int64_t>> blocks2;
  std::vector<PadicClass<int64_t>> classes;
  T_residue inv2 = (p == 2) ? 0 : EInv(T_residue(2), F_p);
  while (!active.empty()) {
    int best_v = K + 1, bi = -1, bj = -1;
    for (int i : active) {
      for (int j : active) {
        if (j < i) {
          continue;
        }
        int v = ResValuation(A(i, j), p, K);
        // a diagonal pivot when it has the minimal valuation
        if (v < best_v || (v == best_v && i == j && bi != bj)) {
          best_v = v;
          bi = i;
          bj = j;
        }
      }
    }
    if (best_v >= K - 3) {
      // a degenerate matrix, or precision exhausted
      return {};
    }
    int e = best_v;
    pe_div = CheckedPow<T_residue>(p, e);
    if (bi != bj && p != 2) {
      // x_i <- x_i + x_j makes the diagonal of valuation e
      int i = bi, j = bj;
      for (int k : active) {
        A(i, k) = EAdd(A(i, k), A(j, k), R_M);
      }
      for (int k : active) {
        A(k, i) = (k == i) ? A(k, i) : A(i, k);
      }
      A(i, i) = EAdd(A(i, i), A(j, i), R_M);
      bj = bi;
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
      if (ResValuation(A(i, i), p, K) != e) {
        std::cerr << "LDOV: the diagonal pivot has the wrong valuation\n";
        throw TerminalException{1};
      }
#endif
    }
    if (bi == bj) {
      int i = bi;
      T_residue u = A(i, i) / pe_div;
      T_residue Mq = M / pe_div;
      ResidueRing const R_Mq{Mq};
      T_residue uinv = EInv(u, R_Mq);
      remove(i);
      for (int j : active) {
        T_residue fj = EMul(A(j, i) / pe_div, uinv, R_Mq);
        for (int k : active) {
          A(j, k) = ESub(A(j, k), EMul(fj, A(i, k), R_M), R_M);
        }
      }
      if (p == 2) {
        blocks2.push_back({e - 1, SiegelBlockKind::Unit, ResToSigned(u % 8)});
      } else {
        classes.push_back({e, ResToSigned(EMul(u % p, inv2, F_p))});
      }
    } else {
      int i = bi, j = bj;
      // the determinant a c - b^2 and the numerators below are exact
      // signed integers, below 2^60 as M <= LOCAL_SYMBOL_KEY_MAX_MODULUS
      int64_t a = ResToSigned(A(i, i)), b = ResToSigned(A(i, j));
      int64_t c = ResToSigned(A(j, j));
      int64_t pe2 = ResToSigned(pe_div) * ResToSigned(pe_div);
      int64_t d = a * c - b * b;
      T_residue Mq = M / pe_div;
      ResidueRing const R_Mq{Mq};
      T_residue d_red = ResModSigned(d / pe2, Mq);
      T_residue dinv = EInv(d_red, R_Mq);
      remove(i);
      remove(j);
      // x_k <- x_k - on_i x_i - on_j x_j
      struct ClearCoef {
        T_residue on_i;
        T_residue on_j;
      };
      std::vector<ClearCoef> coef;
      for (int k : active) {
        int64_t A_ik = ResToSigned(A(i, k)), A_jk = ResToSigned(A(j, k));
        int64_t num_a = c * A_ik - b * A_jk;
        int64_t num_b = a * A_jk - b * A_ik;
        T_residue al = EMul(ResModSigned(num_a / pe2, Mq), dinv, R_Mq);
        T_residue be = EMul(ResModSigned(num_b / pe2, Mq), dinv, R_Mq);
        coef.push_back({al, be});
      }
      for (size_t x = 0; x < active.size(); x++) {
        int kx = active[x];
        for (int l : active) {
          T_residue sub = EAdd(EMul(coef[x].on_i, A(i, l), R_M),
                               EMul(coef[x].on_j, A(j, l), R_M), R_M);
          A(kx, l) = ESub(A(kx, l), sub, R_M);
        }
      }
      bool is_y = (d_red % 8 == 3);
      blocks2.push_back({e, is_y ? SiegelBlockKind::Y : SiegelBlockKind::H, 0});
    }
  }
  std::vector<int> key;
  if (p == 2) {
    for (auto const &c : CanonicalTwoAdicReduction(TwoAdicSymbolFromSplitting(blocks2))) {
      key.insert(key.end(), {c.scale, c.rank, c.sign, c.type, c.oddity});
    }
  } else {
    for (auto const &c : OddLocalSymbolFromClasses(classes, ResToSigned(p))) {
      key.insert(key.end(), {c.scale, c.rank, c.det});
    }
  }
  return key;
}

template <typename T, typename Tint>
bool LocallyIsometric(MyMatrix<T> const &G1, MyMatrix<T> const &G2, Tint const &p) {
  return LocalSymbolKey<T, Tint>(G1, p) == LocalSymbolKey<T, Tint>(G2, p);
}

/*
  alpha_p(S, L) for a lattice L that is not unimodular at p, from Siegel
  series only.

  Split L_p = U + P with U the unimodular Jordan component (even unimodular
  at p = 2) and P the rest, and let R = P(-1), the form P negated, whose
  discriminant form is minus that of L. Gluing L + R along the graph of that
  isometry gives a lattice N unimodular at p (even unimodular at p = 2) of
  rank n + rank P, with det N = (-1)^{rank P} det U up to squares. Every
  primitive embedding of R in N has a complement of rank n, of discriminant
  form that of L and of determinant that of L, hence isometric to L; and the
  vectors of N orthogonal to a primitive copy of R are, modulo p^k, exactly
  the complement modulo p^k. Counting the representations of S + R by N
  whose R-part is primitive therefore gives
      alpha_p(S, L) = alpha_p^{R-prim}(S + R, N) / alpha_p^*(R, N),
  the normalizations matching since (n + rank R) - rank R = n.

  Both are primitive densities. Sorting the representations of S + L0 by
  the saturation Lambda of their L0-part (an integral, even at p = 2,
  overlattice of L0 of p-power index):
      alpha_p(S + L0, N) = sum_{Lambda >= L0} p^{(m+1-n) v[Lambda:L0]}
                           alpha_p^{Lambda-prim}(S + Lambda, N),
  m = rank S (the Jacobian of X_R = Y G is |det G|^{n_N} on the vectors and
  |det G|^{rank R + 1 + m} on the Gram matrices). The full densities are
  Siegel series (AlphaUnimodularTarget), and the relation is inverted over
  the finite poset of the overlattices of R.
 */

// The unimodular / non-unimodular split of a Gram matrix at p.
template <typename T, typename Tint> struct UnimodularSplit {
  // the rank of the unimodular component, and its determinant class
  int r_U;
  Tint detU_unit;
  // the Gram matrix of the rest, integral, in the normalization of the input
  MyMatrix<T> P;
};

template <typename T, typename Tint>
UnimodularSplit<T, Tint> ComputeUnimodularSplit(MyMatrix<T> const &Tgram,
                                          Tint const &p) {
  UnimodularSplit<T, Tint> res;
  res.r_U = 0;
  Tint M = UnitModulus(p);
  res.detU_unit = 1;
  std::vector<MyMatrix<T>> blocksP;
  T p_T = UniversalScalarConversion<T, Tint>(p);
  if (p == 2) {
    SiegelJordanBlocks<Tint> q = JordanBlocks2<T, Tint>(Tgram / T(2));
    for (auto const &b : q.blocks) {
      if (b.kind == SiegelBlockKind::Unit) {
        // 2^e u in T / 2, so 2^{e+1} u in T: never unimodular for even T
        MyMatrix<T> G(1, 1);
        G(0, 0) = MyPowSigned(T(2), b.e + 1) * UniversalScalarConversion<T, Tint>(b.unit);
        blocksP.push_back(G);
        continue;
      }
      MyMatrix<T> G(2, 2);
      T scale = MyPowSigned(T(2), b.e);
      if (b.kind == SiegelBlockKind::H) {
        G(0, 0) = 0;
        G(1, 1) = 0;
      } else {
        G(0, 0) = 2 * scale;
        G(1, 1) = 2 * scale;
      }
      G(0, 1) = scale;
      G(1, 0) = scale;
      if (b.e == 0) {
        res.r_U += 2;
        res.detU_unit = ResidueProduct(
            res.detU_unit,
            (b.kind == SiegelBlockKind::H) ? Tint(7) : Tint(3), M);
      } else {
        blocksP.push_back(G);
      }
    }
  } else {
    std::vector<PadicClass<Tint>> D = OddDiagonalClasses<T, Tint>(Tgram, p);
    for (auto const &c : D) {
      // the diagonal entry 2 c of T
      if (c.val == 0) {
        res.r_U++;
        Tint two_unit = 2 * c.unit;
        res.detU_unit = ResidueProduct(res.detU_unit, two_unit, M);
      } else {
        MyMatrix<T> G(1, 1);
        G(0, 0) = T(2) * MyPowSigned(p_T, c.val) *
                  UniversalScalarConversion<T, Tint>(c.unit);
        blocksP.push_back(G);
      }
    }
  }
  int mP = 0;
  for (auto const &G : blocksP) {
    mP += G.rows();
  }
  res.P = ZeroMatrix<T>(mP, mP);
  int pos = 0;
  for (auto const &G : blocksP) {
    for (int i = 0; i < G.rows(); i++) {
      for (int j = 0; j < G.rows(); j++) {
        res.P(pos + i, pos + j) = G(i, j);
      }
    }
    pos += G.rows();
  }
  return res;
}

// The integral (even at p = 2) overlattices of p-power index of the lattice
// with Gram matrix R, as bases (rows) in the coordinates of R.
template <typename T> struct OverlatticeSet {
  std::vector<MyMatrix<T>> basis;
  std::vector<MyMatrix<T>> gram;
  std::vector<int> val;
};

template <typename T> bool LatticeContained(MyMatrix<T> const &B1,
                                            MyMatrix<T> const &B2) {
  return IsIntegralMatrix(B1 * Inverse(B2));
}

// A basis of the left kernel {c : c G = 0 mod p} of an integral G, one
// vector per free unknown of the echelon form of the system: the vector of
// the free unknown f has a 1 at f and 0 at the other free unknowns.
template <typename T, typename Tint>
ModMatrix KernelBasisModP(MyMatrix<T> const &G, Tint const &p_T) {
  T_small_prime p = UniversalScalarConversion<T_small_prime, Tint>(p_T);
  // the columns of G mod p, as the rows of the system c G = 0
  RowSpaceModP rs =
      ComputeRowSpaceModP(ModMatrixOfMatrix(G.transpose(), p), p);
  return FreeKernelBasisModP(rs, G.rows(), p);
}

// The vectors c of (Z/p)^m with c G = 0 mod p, one per line (first non-zero
// coordinate 1).
template <typename T, typename Tint>
std::vector<ModVector> ProjectiveKernelModP(MyMatrix<T> const &G,
                                            Tint const &p_T) {
  int m = G.rows();
  ModMatrix basis = KernelBasisModP(G, p_T);
  T_small_prime p = UniversalScalarConversion<T_small_prime, Tint>(p_T);
  PrimeField const F_p{p};
  int t = basis.rows();
  std::vector<ModVector> dirs;
  uint64_t total = CheckedPow<uint64_t>(p, t);
  for (uint64_t idx = 1; idx < total; idx++) {
    ModVector coef(t);
    uint64_t w = idx;
    for (int i = 0; i < t; i++) {
      coef[i] = w % p;
      w /= p;
    }
    int first = 0;
    while (coef[first] == 0) {
      first++;
    }
    if (coef[first] != 1) {
      continue;
    }
    ModVector c(m, 0);
    for (int i = 0; i < t; i++) {
      if (coef[i] != 0) {
        for (int j = 0; j < m; j++) {
          c[j] = EAdd(c[j], EMul(coef[i], basis(i, j), F_p), F_p);
        }
      }
    }
    dirs.push_back(c);
  }
  return dirs;
}

template <typename T, typename Tint>
OverlatticeSet<T> EnumerateOverlattices(MyMatrix<T> const &R, Tint const &p) {
  int m = R.rows();
  bool even = (p == 2);
  T p_T = UniversalScalarConversion<T, Tint>(p);
  OverlatticeSet<T> os;
  os.basis.push_back(IdentityMat<T>(m));
  os.gram.push_back(R);
  os.val.push_back(0);
  std::vector<std::unordered_set<MyMatrix<Tint>>> seen;
  for (size_t pos = 0; pos < os.basis.size(); pos++) {
    MyMatrix<T> B = os.basis[pos];
    // v = c B / p lies in the dual of Lambda iff c G_Lambda = 0 mod p, so the
    // extensions of index p come from the left kernel of G_Lambda mod p
    std::vector<ModVector> dirs = ProjectiveKernelModP(os.gram[pos], p);
    for (auto const &c : dirs) {
      MyVector<T> v = ZeroVector<T>(m);
      for (int i = 0; i < m; i++) {
        if (c[i] != 0) {
          T c_i = UniversalScalarConversion<T, T_residue>(c[i]);
          for (int j = 0; j < m; j++) {
            v(j) += c_i * B(i, j);
          }
        }
      }
      v /= p_T;
      MyVector<T> Rv = R * v;
      bool ok = true;
      for (int i = 0; i < m && ok; i++) {
        T prod(0);
        for (int j = 0; j < m; j++) {
          prod += B(i, j) * Rv(j);
        }
        if (!IsInteger(prod)) {
          ok = false;
        }
      }
      if (!ok) {
        continue;
      }
      T nv = v.dot(Rv);
      if (!IsInteger(nv) || (even && !IsInteger(nv / T(2)))) {
        continue;
      }
      MyMatrix<T> Ext = ConcatenateMatVec(B, v);
      MyMatrix<T> Bnew = GetZbasis(Ext);
      int val_new = os.val[pos] + 1;
      // an overlattice of index p^val lies in p^{-val} Z^m: the Hermite
      // normal form of p^val Bnew identifies it
      MyMatrix<T> Bscaled = Bnew * MyPow<T>(p_T, val_new);
      MyMatrix<Tint> key = ComputeRowHermiteNormalForm(
                               UniversalMatrixConversion<Tint, T>(Bscaled))
                               .second;
      if (UniversalScalarConversion<int, size_t>(seen.size()) <= val_new) {
        seen.resize(val_new + 1);
      }
      if (seen[val_new].insert(key).second) {
        os.basis.push_back(Bnew);
        os.gram.push_back(Bnew * R * Bnew.transpose());
        os.val.push_back(val_new);
      }
    }
  }
  return os;
}

/*
  The density of the definition at a unimodular target. At p = 2,
  AlphaUnimodularTarget is 2^{m-1} times it, the convention under which the
  global constant of LocalDensity.h is c = 2; the gluing below needs the
  densities themselves, since its two sides have different ranks.
 */
template <typename T, typename Tint>
T TrueAlphaUnimodularTarget(MyMatrix<T> const &S, Tint const &p, int k, int xi_T,
                            SiegelSeriesCache<T, Tint> &cache) {
  T val = AlphaUnimodularTarget<T, Tint>(S, p, k, xi_T, cache);
  if (p == 2) {
    val /= MyPowSigned(T(2), S.rows() - 1);
  }
  return val;
}

/*
  The primitive densities alpha^{Lambda-prim}(S + Lambda, N) for all the
  overlattices Lambda of R, by inversion of
      f(L0) = sum_{Lambda >= L0} p^{c v[Lambda:L0]} g(Lambda),  c = m+1-n.
  Returns g(R).
 */
template <typename T, typename Tint>
T PrimitiveDensityOverlattices(MyMatrix<T> const &S, OverlatticeSet<T> const &os,
                               Tint const &p, int k_N, int xi_N, int n,
                               SiegelSeriesCache<T, Tint> &cache) {
  int m = S.rows();
  int c = m + 1 - n;
  T p_T = UniversalScalarConversion<T, Tint>(p);
  size_t K = os.basis.size();
  std::vector<T> f(K), g(K);
  for (size_t i = 0; i < K; i++) {
    MyMatrix<T> G = (m == 0) ? os.gram[i] : BlockDiagonal(S, os.gram[i]);
    f[i] = TrueAlphaUnimodularTarget<T, Tint>(G, p, k_N, xi_N, cache);
  }
  // from the largest overlattices down
  std::vector<size_t> order(K);
  for (size_t i = 0; i < K; i++) {
    order[i] = i;
  }
  std::sort(order.begin(), order.end(),
            [&](size_t a, size_t b) { return os.val[a] > os.val[b]; });
  for (size_t idx : order) {
    T val = f[idx];
    for (size_t j = 0; j < K; j++) {
      if (os.val[j] > os.val[idx] &&
          LatticeContained(os.basis[idx], os.basis[j])) {
        val -= MyPowSigned(p_T, c * (os.val[j] - os.val[idx])) * g[j];
      }
    }
    g[idx] = val;
  }
  return g[0];
}

/*
  The same g(R) from the elementary overlattices alone. The interval
  [R, Lambda] of the poset of overlattices is the lattice of subgroups of
  Lambda / R, whose Moebius function vanishes unless Lambda / R = (Z/p)^k,
  where it is (-1)^k p^{k(k-1)/2} (P. Hall), so
      g(R) = sum_k (-1)^k p^{k(k-1)/2 + c k}
                   sum_{Lambda / R = (Z/p)^k} f(Lambda),
  and f(Lambda), a Siegel series of S + Lambda, depends only on the local
  class of Lambda: the elementary overlattices are tabulated once, by
  (k, class), with a count and one representative.

  They are R + W, W a subspace of V = D(R)[p] (the vectors c / p, c in the
  left kernel of the Gram matrix mod p): R + W is integral iff
  c G d^t = 0 mod p^2 on W, and even iff moreover c G c^t = 0 mod 2 p^2
  (automatic at odd p). Both depend on c modulo p only. The subspaces are
  enumerated in reduced row echelon form, each from its canonical parent,
  the span of its rows but the last.
 */
template <typename T> struct ElementaryOverlatticeClass {
  int k;
  size_t count;
  MyMatrix<T> gram;
};

// An overlattice of index p^v and local symbol key sym (LocalSymbolKey).
struct IndexSymbolKey {
  int v;
  std::vector<int> sym;
  bool operator==(IndexSymbolKey const &) const = default;
};

template <RustHasher H> void rust_hash(IndexSymbolKey const &x, H &h) {
  rust_hash(x.v, h);
  rust_hash(x.sym, h);
}

/*
  Whether the sums of m^2 products x_i R_ij y_j, |x_i|, |y_j| <= bound, fit in
  int64_t (with a margin). The two functions below compute with Tval =
  int64_t when it is so, and with the unbounded Tint otherwise.
 */
template <typename T, typename Tint>
bool OverlatticeFitsInt64(MyMatrix<T> const &R, Tint const &bound) {
  Tint m_T(R.rows());
  Tint max_R(1);
  for (int i = 0; i < R.rows(); i++) {
    for (int j = 0; j < R.cols(); j++) {
      Tint val = T_abs(UniversalScalarConversion<Tint, T>(R(i, j)));
      if (val > max_R) {
        max_R = val;
      }
    }
  }
  Tint total = m_T * m_T * max_R * bound * bound;
  return total < MyPow<Tint>(Tint(2), 61);
}

template <typename T, typename Tint, typename Tval>
std::vector<ElementaryOverlatticeClass<T>>
ElementaryOverlatticeClassesKernel(MyMatrix<T> const &R, Tint const &p) {
  int m = R.rows();
  // the kernel basis as signed integers: the lifts below are integral
  ModMatrix kb_mod = KernelBasisModP(R, p);
  int t = kb_mod.rows();
  std::vector<std::vector<Tval>> kb(t, std::vector<Tval>(m));
  for (int i = 0; i < t; i++) {
    for (int j = 0; j < m; j++) {
      kb[i][j] = UniversalScalarConversion<Tval, int64_t>(ResToSigned(kb_mod(i, j)));
    }
  }
  Tval p_V = UniversalScalarConversion<Tval, Tint>(p);
  size_t p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
  Tval p2 = p_V * p_V;
  Tval mod_q = (p == 2) ? Tval(Tval(2) * p2) : p2;
  // ResInt of a possibly negative value, in [0, mod)
  auto reduce = [](Tval const &x, Tval const &mod) -> Tval {
    Tval r = ResInt(x, mod);
    if (r < 0) {
      r += mod;
    }
    return r;
  };
  std::vector<std::vector<Tval>> Ri = MatrixToRows<Tval>(R);
  auto form = [&](std::vector<Tval> const &x,
                  std::vector<Tval> const &y) -> Tval {
    Tval s(0);
    for (int i = 0; i < m; i++) {
      if (x[i] != 0) {
        for (int j = 0; j < m; j++) {
          s += x[i] * Ri[i][j] * y[j];
        }
      }
    }
    return s;
  };
  // q on the basis mod 2p^2 (p^2 at odd p), b mod p^2
  std::vector<Tval> Qd(t);
  std::vector<std::vector<Tval>> Bm(t, std::vector<Tval>(t));
  for (int i = 0; i < t; i++) {
    for (int j = 0; j < t; j++) {
      Bm[i][j] = reduce(form(kb[i], kb[j]), p2);
    }
    Qd[i] = reduce(form(kb[i], kb[i]), mod_q);
  }
  auto q_of = [&](std::vector<Tval> const &a) -> Tval {
    Tval s(0);
    for (int i = 0; i < t; i++) {
      if (a[i] == 0) {
        continue;
      }
      s += a[i] * a[i] * Qd[i];
      for (int j = i + 1; j < t; j++) {
        s += Tval(2) * a[i] * a[j] * Bm[i][j];
      }
    }
    return reduce(s, mod_q);
  };
  auto b_of = [&](std::vector<Tval> const &a,
                  std::vector<Tval> const &a2) -> Tval {
    Tval s(0);
    for (int i = 0; i < t; i++) {
      if (a[i] != 0) {
        for (int j = 0; j < t; j++) {
          s += a[i] * a2[j] * Bm[i][j];
        }
      }
    }
    return reduce(s, p2);
  };
  // the free column of each kernel vector: kb[i] has a 1 there and 0 at
  // the free columns of the others
  std::vector<int> free_col(t);
  for (int i = 0; i < t; i++) {
    free_col[i] = -1;
    for (int c = 0; c < m && free_col[i] < 0; c++) {
      bool ok = (kb[i][c] == 1);
      for (int i2 = 0; i2 < t && ok; i2++) {
        if (i2 != i && kb[i2][c] != 0) {
          ok = false;
        }
      }
      if (ok) {
        free_col[i] = c;
      }
    }
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
    if (free_col[i] < 0) {
      std::cerr << "LDOV: kernel basis without a free column\n";
      throw TerminalException{1};
    }
#endif
  }
  std::unordered_map<IndexSymbolKey, size_t> index;
  std::vector<ElementaryOverlatticeClass<T>> classes;
  int v_det_R = rational_prime_valuation(DeterminantMat(R), p);
  // A basis of R + W: the rows of W lifted to c_r / p replace the basis
  // vectors e_i at the free columns of their pivots (a row of W in reduced
  // echelon form has a 1 at its pivot and 0 at the other pivots, so the
  // lift has a 1 at that free column and 0 at the others). The Gram matrix
  // is integral.
  auto record = [&](std::vector<std::vector<Tval>> const &rows,
                    std::vector<int> const &pivots) -> void {
    int k = UniversalScalarConversion<int, size_t>(rows.size());
    std::vector<std::vector<Tval>> lifts(k, std::vector<Tval>(m, Tval(0)));
    std::vector<bool> replaced(m, false);
    for (int r = 0; r < k; r++) {
      for (int i = 0; i < t; i++) {
        if (rows[r][i] != 0) {
          for (int j = 0; j < m; j++) {
            lifts[r][j] += rows[r][i] * kb[i][j];
          }
        }
      }
      replaced[free_col[pivots[r]]] = true;
    }
    // each basis vector: a lift of a row of W, or a basis vector e_i
    struct BasisVector {
      bool lift;
      int index;
    };
    std::vector<BasisVector> vecs;
    for (int i = 0; i < m; i++) {
      if (!replaced[i]) {
        vecs.push_back({false, i});
      }
    }
    for (int r = 0; r < k; r++) {
      vecs.push_back({true, r});
    }
    std::vector<Tval> Rx(m);
    MyMatrix<Tval> gram(m, m);
    for (int a = 0; a < m; a++) {
      // R times the vector a (times p for a lift)
      for (int j = 0; j < m; j++) {
        Rx[j] = vecs[a].lift ? Tval(0) : Ri[vecs[a].index][j];
      }
      if (vecs[a].lift) {
        for (int j = 0; j < m; j++) {
          for (int i = 0; i < m; i++) {
            Rx[j] += lifts[vecs[a].index][i] * Ri[i][j];
          }
        }
      }
      for (int b = 0; b < m; b++) {
        Tval val = vecs[b].lift ? Tval(0) : Rx[vecs[b].index];
        if (vecs[b].lift) {
          for (int j = 0; j < m; j++) {
            val += lifts[vecs[b].index][j] * Rx[j];
          }
        }
        if (vecs[a].lift) {
          val /= p_V;
        }
        if (vecs[b].lift) {
          val /= p_V;
        }
        gram(a, b) = val;
      }
    }
    std::optional<std::vector<int>> opt =
        LocalSymbolKeyModular<Tval, Tint>(gram, p, v_det_R - 2 * k);
    std::vector<int> sym =
        opt ? *opt
            : LocalSymbolKey<T, Tint>(UniversalMatrixConversion<T, Tval>(gram),
                                      p);
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE_EXTENSIVE
    if (opt && *opt != LocalSymbolKey<T, Tint>(
                           UniversalMatrixConversion<T, Tval>(gram), p)) {
      std::cerr << "LDOV: the modular local symbol disagrees\n";
      throw TerminalException{1};
    }
#endif
    IndexSymbolKey key{k, sym};
    auto iter = index.find(key);
    if (iter == index.end()) {
      index[key] = classes.size();
      classes.push_back({k, 1, UniversalMatrixConversion<T, Tval>(gram)});
    } else {
      classes[iter->second].count++;
    }
  };
  std::vector<std::vector<Tval>> rows;
  std::vector<int> pivots;
#ifdef TIMINGS_LOCAL_DENSITY_OVERLATTICE
  MicrosecondTime time;
  int64_t n_subspace = 0, n_candidate = 0;
  int64_t time_record = 0;
#endif
  std::function<void()> rec = [&]() -> void {
#ifdef TIMINGS_LOCAL_DENSITY_OVERLATTICE
    n_subspace++;
    MicrosecondTime time_rec;
#endif
    record(rows, pivots);
#ifdef TIMINGS_LOCAL_DENSITY_OVERLATTICE
    time_record += time_rec.eval_int64();
#endif
    int start = pivots.empty() ? 0 : pivots.back() + 1;
    for (int j = start; j < t; j++) {
      bool blocked = false;
      for (auto const &r : rows) {
        if (r[j] != 0) {
          blocked = true;
        }
      }
      if (blocked) {
        continue;
      }
      // the free coordinates of the new row: after j, off the pivots
      std::vector<int> free_pos;
      for (int f = j + 1; f < t; f++) {
        if (std::find(pivots.begin(), pivots.end(), f) == pivots.end()) {
          free_pos.push_back(f);
        }
      }
      size_t n_assign = CheckedPow<size_t>(
          p_s, UniversalScalarConversion<int, size_t>(free_pos.size()));
      std::vector<Tval> a(t, Tval(0));
      a[j] = 1;
      for (size_t idx = 0; idx < n_assign; idx++) {
        size_t w = idx;
        for (int f : free_pos) {
          a[f] = UniversalScalarConversion<Tval, size_t>(w % p_s);
          w /= p_s;
        }
#ifdef TIMINGS_LOCAL_DENSITY_OVERLATTICE
        n_candidate++;
#endif
        if (q_of(a) != 0) {
          continue;
        }
        bool ortho = true;
        for (auto const &r : rows) {
          if (b_of(a, r) != 0) {
            ortho = false;
            break;
          }
        }
        if (!ortho) {
          continue;
        }
        rows.push_back(a);
        pivots.push_back(j);
        rec();
        rows.pop_back();
        pivots.pop_back();
      }
    }
  };
  rec();
#ifdef TIMINGS_LOCAL_DENSITY_OVERLATTICE
  std::cerr << "LDOV: ElementaryOverlatticeClasses t=" << t << " subspaces="
            << n_subspace << " candidates=" << n_candidate
            << " classes=" << classes.size() << " record=" << time_record
            << "us total=" << time << "\n";
#endif
  return classes;
}

template <typename T, typename Tint>
std::vector<ElementaryOverlatticeClass<T>>
ElementaryOverlatticeClasses(MyMatrix<T> const &R, Tint const &p) {
  // the lifts have entries below m p^2, and q_of and b_of sum products of
  // two residues modulo p by one modulo 2 p^2
  Tint bound = UniversalScalarConversion<Tint, Eigen::Index>(R.rows()) * p * p;
  Tint two_bound = 2 * bound;
  if (OverlatticeFitsInt64<T, Tint>(R, bound) &&
      OverlatticeFitsInt64<T, Tint>(IdentityMat<T>(R.rows()), two_bound)) {
    return ElementaryOverlatticeClassesKernel<T, Tint, int64_t>(R, p);
  }
  return ElementaryOverlatticeClassesKernel<T, Tint, Tint>(R, p);
}

template <typename T, typename Tint>
T PrimitiveDensityElementary(
    MyMatrix<T> const &S,
    std::vector<ElementaryOverlatticeClass<T>> const &classes, Tint const &p,
    int k_N, int xi_N, int n, SiegelSeriesCache<T, Tint> &cache) {
  int m = S.rows();
  int c = m + 1 - n;
  T p_T = UniversalScalarConversion<T, Tint>(p);
  T g(0);
  for (auto const &cls : classes) {
    MyMatrix<T> G = (m == 0) ? cls.gram : BlockDiagonal(S, cls.gram);
    T f = TrueAlphaUnimodularTarget<T, Tint>(G, p, k_N, xi_N, cache);
    T coef = MyPowSigned(p_T, cls.k * (cls.k - 1) / 2 + c * cls.k) *
             UniversalScalarConversion<T, size_t>(cls.count);
    if (cls.k % 2 == 1) {
      coef = -coef;
    }
    g += coef * f;
  }
  return g;
}

/*
  alpha_p(S, L) by the gluing into a unimodular lattice, in the convention of
  AlphaUnimodularTarget (at p = 2, 2^{m-1} times the density of the
  definition). Nothing when the rank of N would be odd (only possible at odd
  p; the Siegel series bridge is pinned for even rank).
 */
template <typename T, typename Tint>
std::optional<T> OverlatticeDensity(MyMatrix<T> const &S, MyMatrix<T> const &Tgram,
                                    Tint const &p, SiegelSeriesCache<T, Tint> &cache) {
  int n = Tgram.rows();
  UnimodularSplit<T, Tint> us = ComputeUnimodularSplit<T, Tint>(Tgram, p);
  int mP = us.P.rows();
  int n_N = n + mP;
  if (n_N % 2 != 0) {
    return {};
  }
  // det N = (-1)^{mP} det U up to squares
  Tint detN = SignedPower(mP, us.detU_unit);
  int xi_N = kronecker_symbol<Tint>(SignedPower(n_N / 2, detN), p);
  if (mP == 0) {
    return AlphaUnimodularTarget<T, Tint>(S, p, n / 2, xi_N, cache);
  }
  // the result is returned in the convention of AlphaUnimodularTarget
  T conv = (p == 2) ? MyPowSigned(T(2), S.rows() - 1) : T(1);
  MyMatrix<T> R = -us.P;
  std::vector<ElementaryOverlatticeClass<T>> classes =
      ElementaryOverlatticeClasses<T, Tint>(R, p);
  MyMatrix<T> empty(0, 0);
  T num = PrimitiveDensityElementary<T, Tint>(S, classes, p, n_N / 2, xi_N, n,
                                              cache);
  T den = PrimitiveDensityElementary<T, Tint>(empty, classes, p, n_N / 2,
                                              xi_N, n, cache);
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE_EXTENSIVE
  std::cerr << "LDOV: SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE_EXTENSIVE, the "
               "Moebius inversion over all the overlattices\n";
  OverlatticeSet<T> os = EnumerateOverlattices<T, Tint>(R, p);
  T num_all = PrimitiveDensityOverlattices<T, Tint>(S, os, p, n_N / 2, xi_N, n,
                                                    cache);
  T den_all = PrimitiveDensityOverlattices<T, Tint>(empty, os, p, n_N / 2,
                                                    xi_N, n, cache);
  if (num_all != num || den_all != den) {
    std::cerr << "LDOV: elementary overlattices give " << num << " / " << den
              << ", all overlattices " << num_all << " / " << den_all << "\n";
    throw TerminalException{1};
  }
  std::cerr << "LDOV: SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE_EXTENSIVE, done\n";
#endif
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
  // R embeds primitively in N, which is built by gluing L and R
  if (den == 0) {
    std::cerr << "LDOV: R has no primitive embedding in N\n";
    throw TerminalException{1};
  }
#endif
  return conv * num / den;
}

/*
  What the gluing needs of a genus at p, computed once: the overlattices of
  R, the class of N, and the denominator alpha^*(R, N).
 */
template <typename T, typename Tint> struct OverlatticeGenusData {
  Tint p;
  int n;
  int n_N;
  int xi_N;
  bool unimodular;
  std::vector<ElementaryOverlatticeClass<T>> classes;
  T den;
};

template <typename T, typename Tint>
std::optional<OverlatticeGenusData<T, Tint>>
ComputeOverlatticeGenusData(MyMatrix<T> const &Tgram, Tint const &p,
                            SiegelSeriesCache<T, Tint> &cache) {
  OverlatticeGenusData<T, Tint> data;
  data.p = p;
  data.n = Tgram.rows();
  UnimodularSplit<T, Tint> us = ComputeUnimodularSplit<T, Tint>(Tgram, p);
  int mP = us.P.rows();
  data.n_N = data.n + mP;
  if (data.n_N % 2 != 0) {
    return {};
  }
  Tint detN = SignedPower(mP, us.detU_unit);
  data.xi_N = kronecker_symbol<Tint>(SignedPower(data.n_N / 2, detN), p);
  data.unimodular = (mP == 0);
  if (!data.unimodular) {
    data.classes = ElementaryOverlatticeClasses<T, Tint>(-us.P, p);
    MyMatrix<T> empty(0, 0);
    data.den = PrimitiveDensityElementary<T, Tint>(
        empty, data.classes, p, data.n_N / 2, data.xi_N, data.n, cache);
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
    if (data.den == 0) {
      std::cerr << "LDOV: R has no primitive embedding in N\n";
      throw TerminalException{1};
    }
#endif
  }
  return data;
}

// alpha_p(S, L) from the genus data, in the convention of
// AlphaUnimodularTarget.
template <typename T, typename Tint>
T OverlatticeDensityFromData(MyMatrix<T> const &S,
                             OverlatticeGenusData<T, Tint> const &data,
                             SiegelSeriesCache<T, Tint> &cache) {
  Tint const &p = data.p;
  if (data.unimodular) {
    return AlphaUnimodularTarget<T, Tint>(S, p, data.n / 2, data.xi_N, cache);
  }
  T conv = (p == 2) ? MyPowSigned(T(2), S.rows() - 1) : T(1);
  T num = PrimitiveDensityElementary<T, Tint>(S, data.classes, p,
                                              data.n_N / 2, data.xi_N, data.n,
                                              cache);
  return conv * num / data.den;
}

/*
  alpha_p(S, T) by exhaustive counting modulo p^k, for tiny cases only (the
  loop is over p^{k n m} matrices): the density of the definition, as an
  oracle (at p = 2 the other functions differ from it by 2^{m-1}).
  Returns the value at level k and fails unless it equals the value at k-1.
 */
template <typename T, typename Tint>
std::optional<T> BruteForceDensity(MyMatrix<T> const &S, MyMatrix<T> const &Tgram,
                                   Tint const &p, int k) {
  int n = Tgram.rows();
  int m = S.rows();
  int64_t p_s = UniversalScalarConversion<int64_t, Tint>(p);
  auto count_at = [&](int kk) -> T {
    int64_t q = CheckedPow<int64_t>(p_s, kk);
    int64_t total = CheckedPow<int64_t>(q, n * m);
    // the values of X^T T X are taken modulo 2q, as residues, so that no
    // product overflows; Ti and Si are reduced modulo 2q once
    Tint q2_T = Tint(2) * UniversalScalarConversion<Tint, int64_t>(q);
    T_residue q2 = UniversalScalarConversion<T_residue, Tint>(q2_T);
    ResidueRing const R_q2{q2};
    std::vector<T_residue> Ti(n * n), Si(m * m);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        Ti[i * n + j] = ResModOf(UniversalScalarConversion<Tint, T>(Tgram(i, j)), q2);
      }
    }
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < m; j++) {
        Si[i * m + j] = ResModOf(UniversalScalarConversion<Tint, T>(S(i, j)), q2);
      }
    }
    std::vector<T_residue> X(n * m);
    int64_t cnt = 0;
    for (int64_t idx = 0; idx < total; idx++) {
      int64_t w = idx;
      for (int i = 0; i < n * m; i++) {
        X[i] = UniversalScalarConversion<T_residue, int64_t>(w % q);
        w /= q;
      }
      bool ok = true;
      for (int a = 0; a < m && ok; a++) {
        for (int b = a; b < m && ok; b++) {
          T_residue val = 0;
          for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
              val = EAdd(val,
                         EMul(EMul(X[i * m + a], Ti[i * n + j], R_q2),
                              X[j * m + b], R_q2),R_q2);
            }
          }
          T_residue mod =
              (a == b) ? q2 : UniversalScalarConversion<T_residue, int64_t>(q);
          if (ESub(val, Si[a * m + b], R_q2) % mod != 0) {
            ok = false;
          }
        }
      }
      if (ok) {
        cnt++;
      }
    }
    T p_T = UniversalScalarConversion<T, Tint>(p);
    return UniversalScalarConversion<T, int64_t>(cnt) / MyPowSigned(p_T, kk * (n * m - m * (m + 1) / 2));
  };
  T v1 = count_at(k - 1);
  T v2 = count_at(k);
  if (v1 != v2) {
    return {};
  }
  return v2;
}

//
// M_R for R of full rank
//

// For every S and p, the number of even overlattices of S of each index p^v
// and local symbol at p: the enumeration does not depend on the genus.
template <typename T, typename Tint> struct FullRankOverlatticeCache {
  using SymbolCount = std::unordered_map<IndexSymbolKey, size_t>;
  std::unordered_map<Tint, std::unordered_map<MyMatrix<T>, SymbolCount>> counts;
  // the counts at one index p^h, by (p, h), then S
  struct PrimeIndex {
    Tint p;
    int h;
    bool operator==(PrimeIndex const &) const = default;
    template <RustHasher H> friend void rust_hash(PrimeIndex const &x, H &h) {
      rust_hash(x.p, h);
      rust_hash(x.h, h);
    }
  };
  std::unordered_map<
      PrimeIndex,
      std::unordered_map<MyMatrix<T>, std::unordered_map<std::vector<int>, size_t>>>
      counts_at_index;
};

template <typename T, typename Tint>
typename FullRankOverlatticeCache<T, Tint>::SymbolCount const &
OverlatticeSymbolCount(MyMatrix<T> const &S, Tint const &p,
                       FullRankOverlatticeCache<T, Tint> &cache) {
  auto &by_S = cache.counts[p];
  auto iter = by_S.find(S);
  if (iter != by_S.end()) {
    return iter->second;
  }
  typename FullRankOverlatticeCache<T, Tint>::SymbolCount sc;
  OverlatticeSet<T> os = EnumerateOverlattices<T, Tint>(S, p);
  for (size_t i = 0; i < os.basis.size(); i++) {
    sc[{os.val[i], LocalSymbolKey<T, Tint>(os.gram[i], p)}]++;
  }
  return by_S.emplace(S, std::move(sc)).first->second;
}

// The canonical row Hermite normal form (positive pivots, the entries above
// a pivot reduced to [0, pivot)) of an integral matrix of full column rank
// m, as its m x m upper triangle; small entries, int64.
// The rows of M span a lattice containing P Z^m, so that the entries may be
// reduced modulo P right of the pivots: they and the products stay below
// P^2. The result, the Hermite normal form, is the same.
template <typename Tval>
std::vector<Tval> HermiteNormalFormModulusP(std::vector<std::vector<Tval>> M,
                                            int m, Tval const &P) {
  auto reduce_after = [&](std::vector<Tval> &row, int c) -> void {
    for (int j = c + 1; j < m; j++) {
      row[j] = row[j] % P;
    }
  };
  int nr = UniversalScalarConversion<int, size_t>(M.size());
  int row = 0;
  for (int c = 0; c < m && row < nr; c++) {
    int piv = -1;
    for (int i = row; i < nr; i++) {
      if (M[i][c] != 0) {
        piv = i;
        break;
      }
    }
    if (piv < 0) {
      continue;
    }
    std::swap(M[row], M[piv]);
    for (int i = row + 1; i < nr; i++) {
      while (M[i][c] != 0) {
        Tval q = M[row][c] / M[i][c];
        for (int j = c; j < m; j++) {
          M[row][j] -= q * M[i][j];
        }
        reduce_after(M[row], c);
        std::swap(M[row], M[i]);
      }
    }
    if (M[row][c] < 0) {
      for (int j = c; j < m; j++) {
        M[row][j] = -M[row][j];
      }
    }
    for (int i = 0; i < row; i++) {
      Tval q = M[i][c] / M[row][c];
      if (M[i][c] - q * M[row][c] < 0) {
        q -= 1;
      }
      if (q != 0) {
        for (int j = c; j < m; j++) {
          M[i][j] -= q * M[row][j];
        }
        reduce_after(M[i], c);
      }
    }
    row++;
  }
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
  if (row != m) {
    std::cerr << "LDOV: HermiteNormalFormModulusP expects a full rank matrix\n";
    throw TerminalException{1};
  }
#endif
  std::vector<Tval> key;
  for (int i = 0; i < m; i++) {
    for (int j = i; j < m; j++) {
      key.push_back(M[i][j]);
    }
  }
  return key;
}

/*
  The even (integral at odd p) overlattices of index p^h of the lattice
  with Gram matrix R, counted by local symbol. Each is carried as the
  Hermite normal form of P B, P = p^h and B a basis in the coordinates of
  R (integral, since p^h kills Lambda / R), level by level, each level
  deduplicated; the extensions of Lambda come from the left kernel of its
  Gram matrix mod p, as in EnumerateOverlattices, but only up to the index
  needed, and the class from the modular Jordan splitting.
 */
template <typename T, typename Tint, typename Tval>
std::unordered_map<std::vector<int>, size_t>
OverlatticeClassCountsAtIndexKernel(MyMatrix<T> const &R, Tint const &p, int h) {
  int m = R.rows();
  std::vector<std::vector<Tval>> Ri = MatrixToRows<Tval>(R);
  Tval p_V = UniversalScalarConversion<Tval, Tint>(p);
  // p^h fits in Tval, by OverlatticeFitsInt64 for int64_t
  Tval P = UniversalScalarConversion<Tval, Tint>(MyPow<Tint>(p, h));
  Tval P2 = P * P;
  Tval mod_even((p == 2) ? 2 : 1);
  auto unpack = [&](std::vector<Tval> const &key) {
    std::vector<std::vector<Tval>> M(m, std::vector<Tval>(m, Tval(0)));
    size_t pos = 0;
    for (int i = 0; i < m; i++) {
      for (int j = i; j < m; j++) {
        M[i][j] = key[pos++];
      }
    }
    return M;
  };
  // the products x R y^t of the rows of M, divided by P^2, and the rows of
  // M R
  struct GramAndMR {
    MyMatrix<Tval> G;
    std::vector<std::vector<Tval>> MR;
  };
  auto gram_of = [&](std::vector<std::vector<Tval>> const &M) -> GramAndMR {
    MyMatrix<Tval> G(m, m);
    std::vector<std::vector<Tval>> MR(m, std::vector<Tval>(m, Tval(0)));
    for (int i = 0; i < m; i++) {
      for (int k = 0; k < m; k++) {
        if (M[i][k] != 0) {
          for (int j = 0; j < m; j++) {
            MR[i][j] += M[i][k] * Ri[k][j];
          }
        }
      }
    }
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < m; j++) {
        Tval v(0);
        for (int k = 0; k < m; k++) {
          v += MR[i][k] * M[j][k];
        }
        G(i, j) = v / P2;
      }
    }
    return {G, MR};
  };
  std::vector<std::vector<Tval>> frontier;
  {
    std::vector<std::vector<Tval>> M0(m, std::vector<Tval>(m, Tval(0)));
    for (int i = 0; i < m; i++) {
      M0[i][i] = P;
    }
    frontier.push_back(HermiteNormalFormModulusP<Tval>(M0, m, P));
  }
  for (int level = 0; level < h; level++) {
    std::unordered_set<std::vector<Tval>> seen;
    std::vector<std::vector<Tval>> next;
    for (auto const &key : frontier) {
      std::vector<std::vector<Tval>> M = unpack(key);
      auto [G, MR] = gram_of(M);
      for (auto const &c : ProjectiveKernelModP(G, p)) {
        std::vector<Tval> v(m, Tval(0));
        for (int i = 0; i < m; i++) {
          if (c[i] != 0) {
            for (int j = 0; j < m; j++) {
              v[j] += UniversalScalarConversion<Tval, T_residue>(c[i]) * M[i][j];
            }
          }
        }
        bool ok = true;
        for (int j = 0; j < m && ok; j++) {
          if (v[j] % p_V != 0) {
            ok = false;
          }
          v[j] /= p_V;
        }
        if (!ok) {
          continue;
        }
        // integrality with Lambda and evenness of the new vector
        std::vector<Tval> vR(m, Tval(0));
        for (int k = 0; k < m; k++) {
          if (v[k] != 0) {
            for (int j = 0; j < m; j++) {
              vR[j] += v[k] * Ri[k][j];
            }
          }
        }
        for (int i = 0; i < m && ok; i++) {
          Tval s(0);
          for (int j = 0; j < m; j++) {
            s += vR[j] * M[i][j];
          }
          if (s % P2 != 0) {
            ok = false;
          }
        }
        Tval nv(0);
        for (int j = 0; j < m; j++) {
          nv += vR[j] * v[j];
        }
        if (!ok || nv % (P2 * mod_even) != 0) {
          continue;
        }
        std::vector<std::vector<Tval>> Mext = M;
        Mext.push_back(v);
        std::vector<Tval> knew = HermiteNormalFormModulusP<Tval>(Mext, m, P);
        if (seen.insert(knew).second) {
          next.push_back(std::move(knew));
        }
      }
    }
    frontier = std::move(next);
  }
  int v_det = rational_prime_valuation(DeterminantMat(R), p);
  std::unordered_map<std::vector<int>, size_t> counts;
  for (auto const &key : frontier) {
    MyMatrix<Tval> G = gram_of(unpack(key)).G;
    std::optional<std::vector<int>> opt =
        LocalSymbolKeyModular<Tval, Tint>(G, p, v_det - 2 * h);
    std::vector<int> sym =
        opt ? *opt
            : LocalSymbolKey<T, Tint>(UniversalMatrixConversion<T, Tval>(G), p);
    counts[sym]++;
  }
  return counts;
}

template <typename T, typename Tint>
std::unordered_map<std::vector<int>, size_t>
OverlatticeClassCountsAtIndex(MyMatrix<T> const &R, Tint const &p, int h) {
  // the vectors have entries of absolute value below m p P
  Tint bound = UniversalScalarConversion<Tint, Eigen::Index>(R.rows()) *
               MyPow<Tint>(p, h + 1);
  if (OverlatticeFitsInt64<T, Tint>(R, bound)) {
    return OverlatticeClassCountsAtIndexKernel<T, Tint, int64_t>(R, p, h);
  }
  return OverlatticeClassCountsAtIndexKernel<T, Tint, Tint>(R, p, h);
}

/*
  M_S = sum_{L in G} r(S, L) / |Aut L| for S of full rank n: an embedding
  S -> L identifies L with an overlattice of S, and counting the pairs (L,
  embedding) with weight 1 / |Aut L| gives exactly the number of even
  overlattices of S, in S tensor Q, that lie in the genus G. An overlattice
  is given prime by prime, so the count is the product over the primes p
  dividing det S of the number of overlattices of p-power index (the index
  sqrt(det S / det T)_p) locally isometric to T at p.
 */
template <typename T, typename Tint>
T FullRankRepresentationMass(MyMatrix<T> const &S, MyMatrix<T> const &Tgram,
                             FullRankOverlatticeCache<T, Tint> &cache) {
  Tint detS = DeterminantTint<T, Tint>(S);
  Tint detT = DeterminantTint<T, Tint>(Tgram);
  if (detT == 0 || ResInt(detS, detT) != 0) {
    return T(0);
  }
  T ratio = UniversalScalarConversion<T, Tint>(QuoInt(detS, detT));
  T count(1);
  for (Tint const &p : BadPrimes<Tint>(Tint(1), detS)) {
    int v = rational_prime_valuation(ratio, p);
    if (v % 2 != 0) {
      return T(0);
    }
    if (ResInt(detS, p) != 0) {
      // p = 2 with det S odd: both even unimodular at 2, of the same class
      continue;
    }
    auto &by_S = cache.counts_at_index[{p, v / 2}];
    auto it_S = by_S.find(S);
    if (it_S == by_S.end()) {
      it_S = by_S.emplace(S, OverlatticeClassCountsAtIndex<T, Tint>(S, p, v / 2))
                 .first;
    }
    std::vector<int> keyT = LocalSymbolKey<T, Tint>(Tgram, p);
    auto iter = it_S->second.find(keyT);
    size_t n_p = (iter == it_S->second.end()) ? 0 : iter->second;
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE_EXTENSIVE
    std::cerr << "LDOV: SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE_EXTENSIVE, the "
                 "full rank count against all the overlattices\n";
    auto const &sc = OverlatticeSymbolCount<T, Tint>(S, p, cache);
    auto iter_all = sc.find({v / 2, keyT});
    size_t n_all = (iter_all == sc.end()) ? 0 : iter_all->second;
    if (n_all != n_p) {
      std::cerr << "LDOV: " << n_p << " overlattices at the index, " << n_all
                << " among all\n";
      throw TerminalException{1};
    }
    std::cerr << "LDOV: SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE_EXTENSIVE, done\n";
#endif
    if (n_p == 0) {
      return T(0);
    }
    count *= UniversalScalarConversion<T, size_t>(n_p);
  }
  return count;
}

/*
  M_S / mass(G) for the genus G of the even lattice Tgram of even rank n and
  a positive definite even S of rank m with n - m >= 1, from the local
  densities alone:
      c * (generic part) * prod_{p | 2 det S det T} alpha_p(S, T),
  alpha_p from the Siegel series where T is unimodular at p, from the unit
  chain and the reduction formula at the odd primes dividing det T, and
  from the gluing into an even unimodular lattice at p = 2 when det T is
  even, with c = 2, or c = 1 when n - m = 1. For n = m see
  FullRankRepresentationMass.
 */
template <typename T, typename Tint> struct GenusDensityDataFull {
  GenusDensityData<Tint> odd;
  std::optional<OverlatticeGenusData<T, Tint>> two_adic;
};

template <typename T, typename Tint>
GenusDensityDataFull<T, Tint>
ComputeGenusDensityDataFull(MyMatrix<T> const &Tgram,
                            SiegelSeriesCache<T, Tint> &cache) {
  GenusDensityDataFull<T, Tint> data;
  data.odd = ComputeGenusDensityData<T, Tint>(Tgram);
  if (ResInt(data.odd.detT, Tint(2)) == 0) {
    data.two_adic = ComputeOverlatticeGenusData<T, Tint>(Tgram, Tint(2), cache);
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
    if (!data.two_adic) {
      std::cerr << "LDOV: the gluing at p = 2 gave a lattice of odd rank\n";
      throw TerminalException{1};
    }
#endif
  }
  return data;
}

// alpha_p(S, T) for T the genus of the data, in the conventions of
// AlphaUnimodularTarget, at a prime p | 2 det S det T.
template <typename T, typename Tint>
T LocalDensityAtPrime(MyMatrix<T> const &S, GenusDensityDataFull<T, Tint> const &data,
                      Tint const &p, LocalDensityCache<T, Tint> &cache) {
  Tint const &detT = data.odd.detT;
  if (ResInt(detT, p) != 0) {
    int k = data.odd.n / 2;
    int xi_T = kronecker_symbol<Tint>(SignedPower(k, detT), p);
    return AlphaUnimodularTarget<T, Tint>(S, p, k, xi_T, cache.siegel);
  }
  if (p == 2) {
    return OverlatticeDensityFromData<T, Tint>(S, *data.two_adic, cache.siegel);
  }
  return DensityOddDiagonal<T, Tint>(OddDiagonalClasses<T, Tint>(S, p),
                               data.odd.odd_diagonal.at(p), p, cache.bad);
}

template <typename T, typename Tint>
T MassRatioFromDensitiesFull(MyMatrix<T> const &S,
                             GenusDensityDataFull<T, Tint> const &data,
                             LocalDensityCache<T, Tint> &cache) {
  int n = data.odd.n;
  int m = S.rows();
  if (n % 2 != 0) {
    std::cerr << "LDOV: the mass ratio from the densities of a genus of odd "
                 "rank is not done\n";
    throw TerminalException{1};
  }
#ifdef SANITY_CHECK_LOCAL_DENSITY_OVERLATTICE
  if (n - m < 1) {
    std::cerr << "LDOV: the mass ratio needs n - m >= 1\n";
    throw TerminalException{1};
  }
#endif
  Tint detS = DeterminantTint<T, Tint>(S);
  Tint const &detT = data.odd.detT;
  // Siegel's constant: 2 in the conventions of LocalDensity.h, halved when
  // n = m + 1 (checked on the certified representation masses of eleven odd
  // and sixteen even rank-14 genera, ranks 12 and 13)
  T eps = (n - m == 1) ? T(1) : T(2);
  T val = eps * GenericDensityPart<T, Tint>(n, m, detS, detT);
  for (Tint const &p : BadPrimes<Tint>(detS, detT)) {
    val *= LocalDensityAtPrime<T, Tint>(S, data, p, cache);
  }
  return val;
}

// clang-format off
#endif  // SRC_GENERA_LOCALDENSITYOVERLATTICE_H_
// clang-format on
