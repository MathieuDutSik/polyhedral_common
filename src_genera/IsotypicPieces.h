// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ISOTYPICPIECES_H_
#define SRC_GENERA_ISOTYPICPIECES_H_

// clang-format off
#include "MaximalLattices.h"
#include "ValuationOfZero.h"
#include "GenusSymbol.h"
#include "MatrixUtilities.h"
#include <algorithm>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_ISOTYPIC_PIECES
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_ISOTYPIC_PIECES
#endif

/*
  The isotypic pieces of a finite group G, abelian or not: the even
  positive definite G-lattices P whose rational G-module is rho^c, rho an
  irreducible rational representation, up to isometry of pairs (P, G).

  Three complete searches, each a proof that no piece is missed:
  - IsotypicPiecesCertified, rho absolutely irreducible (End_G(M) = Q):
    Lambda' = End(M), starts M (x) X / p^e, steps down;
  - IsotypicPiecesMaximalOrder, End_G(M) with self-adjoint part Q (Schur
    index 2, K^+ = Q): a maximal order Lambda'_p, starts moved up to the
    maximal lattices (unique), steps down;
  - IsotypicPiecesTwisted, End_G(M) a field K with self-adjoint part larger
    than Q: the twists of M'' under the Hermite bound, steps up, steps down.
  A representation none applies to is an error (IsometryGlueFactors.h):
  there is no search that could miss pieces, and thus genera, silently.
  The G-lattices and their steps are in GroupLattice.h, the maximal orders
  and maximal lattices in MaximalLattices.h.

  References:
  - I. Reiner, Maximal Orders, London Math. Soc. Monographs 5, Academic
    Press, 1975. (Corollary 10.4: the existence of maximal orders; Section
    12, Theorem 12.8: the unique maximal order of a local skewfield; Section
    17: the maximal orders of M_r(D) over a complete local ring)
  - J. Voight, Quaternion Algebras, GTM 288, Springer, 2021. (Definition
    14.5.7 and Main Theorem 14.6.1: the totally definite algebras and their
    ramification; Proposition 13.3.4 and Theorem 13.3.11: the unique maximal
    order of a local division algebra)
  - M. Kneser, Klassenzahlen definiter quadratischer Formen, Arch. Math. 8
    (1957), 241-250. (the neighbours of the steps)
  - G. Shimura, Arithmetic of unitary groups, Ann. of Math. (2) 79 (1964),
    369-409. (the Hermitian spaces over a local field)
 */
/*
  The key of a start X (genus symbol gs, determinant d): its local symbols
  at the odd primes outside those of G, its 2-adic symbol when 2 is not a
  prime of G, and at each prime p of G the rational class of X over Q_p,
  the square class of d (valuation mod 2, the unit part modulo p, or
  modulo 8 at 2) and the Hasse invariant.
 */
template <typename T, typename Tint>
std::vector<Tint> StartKey(GenusSymbol<Tint> const &gs, Tint const &d,
                           std::vector<Tint> const &group_primes,
                           std::ostream &os) {
  std::set<Tint> gp(group_primes.begin(), group_primes.end());
  auto z = [](int x) -> Tint { return UniversalScalarConversion<Tint, int>(x); };
  std::vector<Tint> key{z(gs.rank), gs.even ? Tint(1) : Tint(0)};
  for (auto const &[p, comps] : gs.sym_odd) {
    if (gp.count(p) == 0) {
      key.push_back(p);
      for (auto const &cc : comps) {
        key.push_back(z(cc.scale));
        key.push_back(z(cc.rank));
        key.push_back(z(cc.det));
      }
    }
  }
  key.push_back(Tint(-1));
  if (gp.count(Tint(2)) == 0) {
    for (auto const &cc : gs.sym2) {
      key.push_back(z(cc.scale));
      key.push_back(z(cc.rank));
      key.push_back(z(cc.sign));
      key.push_back(z(cc.type));
      key.push_back(z(cc.oddity));
    }
  }
  key.push_back(Tint(-1));
  std::vector<T> diag =
      RationalDiagonalForm(GenusSymbolRepresentative<T, Tint>(gs, os));
  for (Tint const &p : gp) {
    PadicClass<Tint> c =
        PadicFromRational<T, Tint>(UniversalScalarConversion<T, Tint>(d), p);
    // the Legendre symbol of the unit part at an odd p
    Tint unit_cls = (p == 2) ? c.unit : z(jacobi_symbol(c.unit, p));
    key.push_back(p);
    key.push_back(z(c.val % 2));
    key.push_back(unit_cls);
    key.push_back(z(HasseInvariantDiagonal<T, Tint>(diag, p)));
  }
  return key;
}

/*
  The certified search, for rho of Schur index 1 (ListGens(Z[G]) of full
  rank n^2 in End(M) = M_n(Z)).

  Let Lambda be the image of Z_p[G] in End(V_rho) and Lambda' = End(M_p) =
  M_n(Z_p), a maximal order containing it, p^a the exponent of Lambda' /
  Lambda (ConductorExponent). For a G-lattice L, N = Lambda' L is a
  Lambda'-lattice and p^a N subset Lambda L = L subset N. By Morita, N = M
  (x) X with the form b_M (x) q, and as p^a N is in L, integral, q has
  values in p^{-2a - v} (v the valuation of the content of b_M): N is an M
  (x) X with its form divided by p^e, X integral, 0 <= e <= 2a + v, and
  v_p det N >= v_p det L - 2 a rank L. L is reached from N by a chain of
  maximal G-sublattices, whose determinants grow from det N to det L. So
  every piece of determinant D is found by the steps down from the
  starts M (x) X / prod p^e_p, X over the genera (odd and even) of rank c
  whose determinant puts that of the start between v_p(D) - 2 a_p rank and
  v_p(D) at each prime p of G (and right outside them), cutting the lattices
  whose determinant goes beyond the largest admissible valuation: a finite
  and complete search, up to the completeness of the genus symbols and the
  Morita equivalence. One pair per class, by the canonical form (of the
  form scaled to be integral).
 */

// v_p of the exponent of M_n(Z) / span(g, g in G), or nullopt when the
// span is not of full rank n^2.
template <typename T, typename Tint>
std::optional<int> ConductorExponent(GroupLattice<T> const &M, Tint const &p) {
  int n = M.gram.rows();
  std::vector<MyMatrix<T>> ListP;
  for (auto const &g : M.gens) {
    ListP.push_back(g.transpose());
  }
  std::vector<MyMatrix<T>> elts =
      GroupElementsAndInverses(ListP).elements;
  MyMatrix<T> B = GetZbasis(FlattenMatrices(elts));
  if (B.rows() != n * n) {
    return {};
  }
  Tint e = UniversalScalarConversion<Tint, T>(MatrixDenominator(Inverse(B)));
  return IntegerValuation(e, p);
}

// The largest valuation at p of the determinants of dets.
template <typename T, typename Tint>
int MaxValuationOfDets(std::vector<Tint> const &dets, Tint const &p) {
  int h = 0;
  for (auto const &D : dets) {
    h = std::max(h, RationalValuation<T, Tint>(UniversalScalarConversion<T, Tint>(D), p));
  }
  return h;
}

/*
  The determinants of X, outside the primes of G, of the pieces M (x) X of
  c copies of determinant in dets: det(M (x) X) = det(M)^c det(X)^n with n
  the rank of M, so the part of D prime to G divided by that of det(M)^c,
  when it is an n-th power, gives its n-th root.
 */
template <typename T, typename Tint>
std::set<Tint> PieceDetsOutside(GroupLattice<T> const &M, int c,
                                std::vector<Tint> const &dets,
                                std::vector<Tint> const &group_primes) {
  int n = M.gram.rows();
  auto out_part = [&](Tint x) -> Tint {
    for (auto const &p : group_primes) {
      RemovePrimePower(x, p);
    }
    return x;
  };
  // M is integral: its determinant is an integer
  Tint det_M_out =
      out_part(UniversalScalarConversion<Tint, T>(DeterminantMat(M.gram)));
  Tint M_part = MyPow<Tint>(det_M_out, c);
  std::set<Tint> res;
  for (auto const &D : dets) {
    Tint D_out = out_part(D);
    if (ResInt(D_out, M_part) != 0) {
      continue;
    }
    Tint rest = D_out / M_part;
    Tint root(1);
    bool ok = true;
    if (rest > 1) {
      for (auto const &[q, e] : FactorsIntMap(rest)) {
        if (UniversalScalarConversion<int, size_t>(e) % n != 0) {
          ok = false;
          break;
        }
        root *= MyPow<Tint>(q, UniversalScalarConversion<int, size_t>(e) / n);
      }
    }
    if (ok) {
      res.insert(root);
    }
  }
  return res;
}

/*
  The canonical form of a G-lattice L (its form scaled to be integral, as
  the lattices of the searches have rational forms): the key, the Gram
  matrix then the generators in the canonical basis, and L in that basis.
 */
template <typename T> struct PieceCanonical {
  std::vector<MyMatrix<T>> key;
  GroupLattice<T> L;
};

template <typename T, typename Tint, typename Tgroup>
PieceCanonical<T>
PieceCanonicalKey(GroupLattice<T> const &L, std::ostream &os) {
  std::vector<MyMatrix<T>> ListP;
  for (auto const &g : L.gens) {
    ListP.push_back(g.transpose());
  }
  MyMatrix<T> A = MatrixDenominator(L.gram) * L.gram;
  MyMatrix<Tint> B = PairCanonicalBasis<T, Tint, Tgroup>(
      A, ListP, DefaultPairMethods().canonical, os);
  GroupLattice<T> Lc =
      GroupLatticeInBasis(L, UniversalMatrixConversion<T, Tint>(B));
  std::vector<MyMatrix<T>> key{Lc.gram};
  key.insert(key.end(), Lc.gens.begin(), Lc.gens.end());
  return {std::move(key), std::move(Lc)};
}

/*
  The steps down from the starts with the determinant cut (valuations at
  the primes of G at most hi), one pair per class by the canonical form of
  the form scaled to be integral; the even lattices of determinant in dets.
 */
template <typename T, typename Tint, typename Tgroup>
std::vector<GroupLattice<T>>
StepsDownWithCut(std::vector<GroupLattice<T>> const &starts,
                 std::vector<Tint> const &dets,
                 std::vector<Tint> const &group_primes,
                 std::vector<int> const &hi, std::ostream &os) {
  std::set<std::vector<MyMatrix<T>>> known;
  std::vector<GroupLattice<T>> queue, res;
  auto insert = [&](GroupLattice<T> const &L) -> void {
    T det = DeterminantMat(L.gram);
    for (size_t ip = 0; ip < group_primes.size(); ip++) {
      if (RationalValuation<T, Tint>(det, group_primes[ip]) > hi[ip]) {
        return;
      }
    }
    auto [key, Lc] = PieceCanonicalKey<T, Tint, Tgroup>(L, os);
    if (known.insert(key).second) {
      queue.push_back(Lc);
    }
  };
  for (auto const &N : starts) {
    insert(N);
  }
#ifdef DEBUG_ISOTYPIC_PIECES
  size_t n_start = queue.size();
#endif
  for (size_t pos = 0; pos < queue.size(); pos++) {
    GroupLattice<T> L = queue[pos];
    for (auto const &p : group_primes) {
      T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
      size_t n_down = 0;
      std::vector<GroupLattice<T>> neigh = FlipNeighbors(L, p_s, n_down, true, false);
      for (size_t i = 0; i < n_down; i++) {
        insert(neigh[i]);
      }
    }
  }
  for (auto const &L : queue) {
    // the lattices of the steps have rational forms; an even integral one
    // has an integer determinant
    if (!IsEvenIntegralGram(L.gram)) {
      continue;
    }
    Tint det_L = UniversalScalarConversion<Tint, T>(DeterminantMat(L.gram));
    if (std::binary_search(dets.begin(), dets.end(), det_L)) {
      res.push_back(L);
    }
  }
#ifdef DEBUG_ISOTYPIC_PIECES
  os << "ISOM_PIECES: " << n_start << " starts, " << queue.size()
     << " lattices, " << res.size() << " pieces of admissible determinant\n";
#endif
  return res;
}

template <typename T, typename Tint, typename Tgroup>
std::optional<std::vector<GroupLattice<T>>>
IsotypicPiecesCertified(GroupLattice<T> const &M, int c,
                        std::vector<Tint> const &dets,
                        std::vector<Tint> const &group_primes,
                        std::ostream &os) {
  int n = M.gram.rows();
  int rank = n * c;
  // per prime of G: a_p, the content and det valuations of M, the range
  std::vector<int> a, v_cont, v_detM, hi, lo;
  for (auto const &p : group_primes) {
    std::optional<int> opt = ConductorExponent<T, Tint>(M, p);
    if (!opt) {
      return {};
    }
    a.push_back(*opt);
    int vc = VALUATION_OF_ZERO;
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        if (M.gram(i, j) != 0) {
          vc = std::min(vc, RationalValuation<T, Tint>(M.gram(i, j), p));
        }
      }
    }
    v_cont.push_back(vc);
    v_detM.push_back(RationalValuation<T, Tint>(DeterminantMat(M.gram), p));
    int l = VALUATION_OF_ZERO;
    for (auto const &D : dets) {
      l = std::min(l, RationalValuation<T, Tint>(UniversalScalarConversion<T, Tint>(D), p));
    }
    hi.push_back(MaxValuationOfDets<T, Tint>(dets, p));
    lo.push_back(l - 2 * a.back() * rank);
  }
  std::set<Tint> dets_X_out = PieceDetsOutside<T, Tint>(M, c, dets, group_primes);
  // the starts: per prime of G, the scaling e and the valuation of det X
  // a start: the scaling of the form and the part of det X at the primes
  // of G done so far
  struct StartChoice {
    Tint scale;
    Tint det_X;
  };
  std::vector<StartChoice> choices{{Tint(1), Tint(1)}};
  for (size_t ip = 0; ip < group_primes.size(); ip++) {
    Tint const &p = group_primes[ip];
    std::vector<StartChoice> next;
    for (int e = 0; e <= 2 * a[ip] + v_cont[ip]; e++) {
      // v(det N) = c v(det M) + n v(det X) - rank e in [lo, hi]
      for (int vx = 0;; vx++) {
        int v_det_N = c * v_detM[ip] + n * vx - rank * e;
        if (v_det_N > hi[ip]) {
          break;
        }
        if (v_det_N < lo[ip]) {
          continue;
        }
        for (auto const &[sc, dx] : choices) {
          next.push_back({sc * MyPow<Tint>(p, e), dx * MyPow<Tint>(p, vx)});
        }
      }
    }
    choices = next;
  }
  std::vector<GroupLattice<T>> starts;
  for (auto const &d_out : dets_X_out) {
    for (auto const &[sc, dx] : choices) {
      for (bool even : {true, false}) {
        for (auto const &gs : EnumerateGenusSymbols<Tint>(c, d_out * dx, even)) {
          MyMatrix<T> X = GenusSymbolRepresentative<T, Tint>(gs, os);
          GroupLattice<T> N = TensorWithLattice(M, X);
          N.gram /= UniversalScalarConversion<T, Tint>(sc);
          starts.push_back(N);
        }
      }
    }
  }
#ifdef DEBUG_ISOTYPIC_PIECES
  os << "ISOM_PIECES: certified, " << starts.size() << " X\n";
#endif
  return StepsDownWithCut<T, Tint, Tgroup>(starts, dets, group_primes, hi, os);
}

/*
  The complete search for any Schur index, through a maximal order.

  B = Q rho(G) in End(V_rho), Lambda = Z rho(G). At a prime p of G,
  MaximalOrderAt finds a maximal order Lambda'_p of B_p containing Lambda:
  if Lambda is not maximal, Lambda + p^{a-1} Lambda' (Lambda' maximal
  containing it, p^a Lambda' in Lambda, a >= 1 minimal) is a ring between
  Lambda and p^{-1} Lambda, so some x in p^{-1} Lambda generates with
  Lambda a ring inside p^{-1} Lambda, larger than Lambda; and none exists
  once Lambda is maximal.

  For a G-lattice L, N = Lambda'_p L satisfies p^a N in L in N, and as p^a
  N in L is integral, the form on N has values in p^{-2a}: N lies in a
  maximal p^{-2a}-integral Lambda'_p-lattice. Those are unique up to the
  isometries of the hermitian space, the centralizer of G (Eichler for the
  split Morita cases, Shimura for the hermitian spaces over a local
  division algebra). So a start whose completion at each prime p of G is
  such a maximal lattice, and whose completions at the other primes are
  those of the pieces (M (x) X, X over the local symbols there, Morita at
  p not dividing |G|), contains a lattice of the genus of every piece,
  reached by the steps down with the determinant cut. For rho of Schur
  index 2 (Albert type III, a definite quaternion algebra with its
  canonical involution) the positive hermitian forms of rank c are all
  isometric, so a single rational class.
 */

/*
  The twists of M: for a in the self-adjoint part S of End_G(M) (K when
  End_G(rho) = K is a totally real field, K^+ for a CM field, Q for a
  quaternion algebra with its canonical involution), M(a) is M with the
  form b_M(a x, y), positive when a is totally positive. A form over K of
  rank c is diagonal, <a_1, ..., a_c>, so the sums of twists M(a_i) reach
  every rational class, which M (x) X, X over Z, does not when S != Q.

  The a are the integral elements of S (a Z-basis of S cap M_n(Z)) with
  Tr(a^2) <= bound, totally positive: a search by a box, the bound making
  room for the norms asked for (up to the unit squares, a reduced a has a
  trace of the order of n N(a)^{1/n}).
 */
/*
  The pieces by the maximal orders (any Schur index, see the comment
  above): nullopt when a maximal order is beyond the bounds.
 */
template <typename T, typename Tint, typename Tgroup>
std::optional<std::vector<GroupLattice<T>>>
IsotypicPiecesMaximalOrder(GroupLattice<T> const &M, int c,
                           std::vector<Tint> const &dets,
                           std::vector<Tint> const &group_primes,
                           std::ostream &os) {
  int n = M.gram.rows();
  // when S is larger than Q (and the commutant not a field, else the
  // twists are used), the M (x) X do not reach every rational class: no
  // complete search
  if (SelfAdjointCommutantBasis<T, Tint>(M).size() > 1) {
    return {};
  }
  std::vector<MaximalOrderData<T, Tint>> orders;
  std::vector<int> hi;
  for (auto const &p : group_primes) {
    // the maximal lattices are unique at p (MaximalLattices.h), or this
    // search is no proof
    if (!MaximalLatticesUniqueAt<T, Tint>(M, p)) {
#ifdef DEBUG_ISOTYPIC_PIECES
      os << "ISOM_PIECES: maximal orders, the maximal lattices are not "
            "unique at p="
         << p << "\n";
#endif
      return {};
    }
    std::optional<MaximalOrderData<T, Tint>> opt =
        MaximalOrderAt<T, Tint>(M, p, MAXIMAL_ORDER_MAX_COSETS);
    if (!opt) {
      return {};
    }
#ifdef DEBUG_ISOTYPIC_PIECES
    os << "ISOM_PIECES: maximal order at p=" << p << ", a=" << opt->a
       << ", dim " << opt->basis.size() << "\n";
#endif
    orders.push_back(*opt);
    hi.push_back(MaxValuationOfDets<T, Tint>(dets, p));
  }
  std::set<Tint> dets_X_out = PieceDetsOutside<T, Tint>(M, c, dets, group_primes);
  /*
    One X per local symbol outside the primes of G and rational class at
    them, with v_p(det X) = e_p <= max_e at each prime p of G. Every rational
    class at p contains an integral lattice with v_p(det) <= 2: a maximal
    integral Z_p-lattice has a Jordan decomposition with the scales 1 and p
    only (x in a component of scale p^k, k >= 2, gives the integral
    overlattice L + Z_p x / p), and its p-modular part p M has no x with
    b_M(x, x) in p Z_p, x primitive (else again L + Z_p x / p is
    integral): M is of rank at most 2 at an odd p (a form of rank 3 over
    F_p is isotropic), at most 1 at p = 2 (a unimodular Z_2-lattice of
    rank 2 has a primitive vector of even norm). Changing X at p only (a
    lattice is given by its completions) keeps its symbols at the other
    primes, and the start is moved up to the maximal lattices at p anyway.
    So max_e = 2 would do; 3 is one more.
   */
  int const max_e = 3;
  std::vector<Tint> extra{Tint(1)};
  for (auto const &p : group_primes) {
    std::vector<Tint> next;
    for (auto const &x : extra) {
      for (int e = 0; e <= max_e; e++) {
        next.push_back(x * MyPow<Tint>(p, e));
      }
    }
    extra = next;
  }
  // by the key of StartKey: the smallest det X and its genus symbol
  struct StartX {
    Tint d_X;
    GenusSymbol<Tint> gs;
  };
  std::map<std::vector<Tint>, StartX> starts_X;
  for (auto const &d_out : dets_X_out) {
    for (auto const &e : extra) {
      Tint d_X = d_out * e;
      for (bool even : {true, false}) {
        for (auto const &gs : EnumerateGenusSymbols<Tint>(c, d_X, even)) {
          // the local symbols outside the primes of G and the rational
          // class at them
          std::vector<Tint> key = StartKey<T, Tint>(gs, d_X, group_primes, os);
          auto iter = starts_X.find(key);
          if (iter == starts_X.end() || d_X < iter->second.d_X) {
            starts_X[key] = {d_X, gs};
          }
        }
      }
    }
  }
  // the starts M (x) X (coordinates i c + k), moved up to the maximal
  // lattices at the primes of G (UpToMaximalLattice)
  std::vector<GroupLattice<T>> starts;
  for (auto const &[key, val] : starts_X) {
    MyMatrix<T> X = GenusSymbolRepresentative<T, Tint>(val.gs, os);
    GroupLattice<T> L = TensorWithLattice(M, X);
    for (size_t ip = 0; ip < group_primes.size(); ip++) {
      L = UpToMaximalLattice<T, Tint>(L, orders[ip], group_primes[ip], n, true);
    }
    starts.push_back(L);
  }
#ifdef DEBUG_ISOTYPIC_PIECES
  os << "ISOM_PIECES: maximal orders, " << starts_X.size() << " X\n";
#endif
  return StepsDownWithCut<T, Tint, Tgroup>(starts, dets, group_primes, hi, os);
}

/*
  The complete search through the twists, when End_G(M) is a field K (rho
  of Schur index 1) whose self-adjoint part S is larger than Q (K totally
  real != Q, or K^+ != Q).

  M is first replaced by M' = O_K M (O_K the maximal order of the
  commutant, CommutativeMaximalOrder), locally free over O_K of rank n / d, d
  = [K : Q], with b_M' = Tr_{K/Q} h' for a K-valued form h'. Let P be a
  piece with c copies, of determinant at most D. X = Hom_G(M', P) is an
  O_K-module of rank c with the form h, b_P(x m, y m') = Tr h'(h(x, y) m,
  m'), and Q(x) = Tr_{K/Q} h(x, x) is positive on X, of rank R = c d over
  Z. Y = X(M') = X (x)_{O_K} M' has det(Y) = det_Q(X)^{n/d} det(M')^c /
  |d_K|^{c n / d}, and [P : Y] <= f = prod_{p | |G|} p^{2 a_p rank P}: with
  Lambda' a maximal order containing Lambda = Z rho(G), p^a Lambda' in
  Lambda, N = Lambda' P, the Lambda'-maps Lambda' M' -> N restricted to M'
  and multiplied by p^a lie in X, and they cover p^a N (Lambda' M' is a
  progenerator), so Y contains p^{2a} N, thus p^{2a} P. Hence det_Q(X) <=
  (D f^2 |d_K|^{c n/d} / det(M')^c)^{d/n}, and by Hermite some x != 0 has
  Q(x) <= gamma_R det_Q(X)^{1/R}: x(M') is the twist M'(phi), phi = h(x, x),
  with Tr(phi) = (n / d) Q(x) as a matrix, det x(M') <= det(M') (Tr phi /
  n)^n. The twist is in N, not always in P: with s = prod p^{a_p}, s N is
  in P, so Y_P = P cap Q x(M') contains s Y_N, Y_N = N cap Q x(M'') the
  saturation of x(M'') (M'' = Lambda' M', of determinant det x(M'') or
  less), and det Y_P <= s^{2n} det x(M''). Y_P is primitive in the
  integral lattice P, so the complement P_2 = P cap x(M'')^perp has
  det P_2 <= det P det Y_P <= D det x(M'') s^{2n}: a piece of c - 1
  copies, Lambda' P_2 in N orthogonal to x(M''). (The complement in N,
  only p^{-2a}-integral, costs s^{4n}.)
  By induction P is an integral G-overlattice of an orthogonal sum of c
  twists under the bound, reached by steps up at the primes of its
  determinant. The starts, the sums of twists of integral Gram matrices
  A_M' phi under the bound, and their integral overlattices by steps up are
  a complete finite search, with no unit or class group of K.
 */

// gamma_R^R, the Hermite constants known exactly for R <= 8, and
// Hermite's bound (4/3)^{R (R - 1) / 2} beyond, as exact rationals.
template <typename T> T HermiteConstantPower(int R) {
  if (R <= 8) {
    static const int num[9] = {1, 1, 4, 2, 4, 8, 64, 64, 256};
    static const int den[9] = {1, 1, 3, 1, 1, 1, 3, 1, 1};
    return UniversalScalarConversion<T, int>(num[R]) /
           UniversalScalarConversion<T, int>(den[R]);
  }
  T four_thirds = T(4) / T(3);
  return MyPow<T>(four_thirds, R * (R - 1) / 2);
}

// The least integer r >= 0 with r^k >= y, for a rational y >= 0 and k >= 1:
// an upper bound of y^{1/k}, exact.
template <typename T, typename Tint> Tint IntegerRootCeil(T const &y, int k) {
  Tint yc = UniversalCeilScalarInteger<Tint, T>(y);
  Tint lo(0), hi(1);
  while (MyPow<Tint>(hi, k) < yc) {
    hi *= 2;
  }
  // lo^k < yc <= hi^k, or yc <= 0
  if (yc <= 0) {
    return Tint(0);
  }
  while (hi - lo > 1) {
    Tint mid = (lo + hi) / 2;
    if (MyPow<Tint>(mid, k) >= yc) {
      hi = mid;
    } else {
      lo = mid;
    }
  }
  return hi;
}

/*
  The G-lattice M'' = Lambda'_p O_K M at the primes p of G, M a G-lattice
  in rho whose commutant C (IntegralCommutantBasis) is a field K: O_K M by
  the maximal order of C (Round 2), then Lambda'_p M at each prime of G, a
  maximal order Lambda'_p containing Z rho(G) (MaximalOrderAt). The
  operators of the maximal orders are on the coordinates of M'': those of
  the earlier primes are carried through each change of basis as gens.
  With them s0 = prod p^{2 a_p}, p^{a_p} Lambda'_p in Z rho(G), and hi the
  largest valuations at the primes of G of the determinants dets. Nothing
  when a maximal order is beyond MAXIMAL_ORDER_MAX_COSETS.
 */
template <typename T, typename Tint> struct PieceModuleData {
  GroupLattice<T> M;
  std::vector<Tint> gp;
  std::vector<MaximalOrderData<T, Tint>> orders;
  T s0;
  std::vector<int> hi;
};

// The lattice spanned by the images of L by the operators (on the columns,
// in the coordinates of L).
template <typename T>
GroupLattice<T> SaturateByOperators(GroupLattice<T> const &L,
                                    std::vector<MyMatrix<T>> const &ops) {
  MyMatrix<T> Gen = IdentityMat<T>(L.gram.rows());
  for (auto const &u : ops) {
    Gen = Concatenate(Gen, MyMatrix<T>(u.transpose()));
  }
  return GroupLatticeOfRows(L, Gen);
}

template <typename T, typename Tint>
std::optional<PieceModuleData<T, Tint>>
PieceModuleOverMaximalOrders(GroupLattice<T> const &M_in,
                             std::vector<MyMatrix<T>> const &C,
                             std::vector<Tint> const &dets) {
  PieceModuleData<T, Tint> md;
  md.M = SaturateByOperators(M_in, CommutativeMaximalOrder<T, Tint>(C));
  md.gp = GroupLatticePrimes<T, Tint>(M_in);
  md.s0 = T(1);
  GroupLattice<T> &M = md.M;
  for (auto const &p : md.gp) {
    std::optional<MaximalOrderData<T, Tint>> opt =
        MaximalOrderAt<T, Tint>(M, p, MAXIMAL_ORDER_MAX_COSETS);
    if (!opt) {
      return {};
    }
    // M'' = Lambda'_p M, in a new basis: the operators of the orders,
    // those of p and those found before, are carried to it as the gens
    GroupLattice<T> Mx = M;
    for (auto const &o : md.orders) {
      Mx.gens.insert(Mx.gens.end(), o.basis.begin(), o.basis.end());
    }
    Mx.gens.insert(Mx.gens.end(), opt->basis.begin(), opt->basis.end());
    Mx = SaturateByOperators(Mx, opt->basis);
    size_t pos = M.gens.size();
    M.gram = Mx.gram;
    for (size_t i = 0; i < pos; i++) {
      M.gens[i] = Mx.gens[i];
    }
    for (auto &o : md.orders) {
      for (auto &lam : o.basis) {
        lam = Mx.gens[pos++];
      }
    }
    for (auto &lam : opt->basis) {
      lam = Mx.gens[pos++];
    }
    md.orders.push_back(*opt);
    md.s0 *= MyPow<T>(UniversalScalarConversion<T, Tint>(p), 2 * opt->a);
    md.hi.push_back(MaxValuationOfDets<T, Tint>(dets, p));
  }
#ifdef SANITY_CHECK_ISOTYPIC_PIECES
  // the operators of the maximal orders preserve M'', in its coordinates
  for (auto const &o : md.orders) {
    for (auto const &lam : o.basis) {
      if (!IsIntegralMatrix(lam)) {
        std::cerr << "ISOM_PIECES: an operator of a maximal order is not "
                     "integral on M''\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  return md;
}

template <typename T, typename Tint, typename Tgroup>
std::optional<std::vector<GroupLattice<T>>>
IsotypicPiecesTwisted(GroupLattice<T> const &M_in, int c,
                      std::vector<Tint> const &dets, std::ostream &os) {
  if (SelfAdjointCommutantBasis<T, Tint>(M_in).size() <= 1) {
    return {};
  }
  int n = M_in.gram.rows();
  // the commutant: a field K (commutative), else not this search
  std::vector<MyMatrix<T>> C = IntegralCommutantBasis<T, Tint>(M_in);
  for (auto const &x : C) {
    for (auto const &y : C) {
      if (x * y != y * x) {
        return {};
      }
    }
  }
  int d = UniversalScalarConversion<int, size_t>(C.size());
  // M is a K-vector space of dimension n / d
  int n_over_d = n / d;
  T nd = UniversalScalarConversion<T, int>(n_over_d);
  auto trace_form = [&](std::vector<MyMatrix<T>> const &B) -> MyMatrix<T> {
    return TraceGramMatrix(B, nd);
  };
  std::optional<PieceModuleData<T, Tint>> opt_md =
      PieceModuleOverMaximalOrders<T, Tint>(M_in, C, dets);
  if (!opt_md) {
    return {};
  }
  GroupLattice<T> const &M = opt_md->M;
  std::vector<Tint> const &gp = opt_md->gp;
  std::vector<MaximalOrderData<T, Tint>> const &orders = opt_md->orders;
  T const &s0 = opt_md->s0;
  std::vector<int> const &hi = opt_md->hi;
  std::vector<MyMatrix<T>> S = SelfAdjointCommutantBasis<T, Tint>(M);
  MyMatrix<T> const &A = M.gram;
  MyMatrix<T> Ainv = Inverse(A);
  T dK =
      T_abs(DeterminantMat(trace_form(IntegralCommutantBasis<T, Tint>(M))));
  T detM = DeterminantMat(A);
  // the bounds along the induction, exact upper bounds (the roots rounded
  // up): det(N) <= det(P) <= D, N = Lambda' P, then the complement P_2 in
  // P has det(P_2) <= D det(x M'') s^{2n}, s0 = s^2 (see above)
  T D_cur(0);
  for (auto const &dd : dets) {
    D_cur = std::max(D_cur, UniversalScalarConversion<T, Tint>(dd));
  }
  T bound_tr(0), bound_det(0);
  for (int i = 0; i < c; i++) {
    int ci = c - i;
    int R = ci * d;
    // det_Q(X) <= (D |d_K|^{ci n/d} / det(M'')^ci)^{d/n}
    T base = D_cur * MyPow<T>(dK, ci * n_over_d) / MyPow<T>(detM, ci);
    T detQX = UniversalScalarConversion<T, Tint>(
        IntegerRootCeil<T, Tint>(MyPow<T>(base, d), n));
    // min Q <= (gamma_R^R det_Q(X))^{1/R}, Tr(phi) = (n / d) Q(x)
    T minQ = UniversalScalarConversion<T, Tint>(
        IntegerRootCeil<T, Tint>(HermiteConstantPower<T>(R) * detQX, R));
    T tr = nd * minQ;
    bound_tr = std::max(bound_tr, tr);
    T det_x = detM * MyPow<T>(tr / UniversalScalarConversion<T, int>(n), n);
    bound_det = std::max(bound_det, det_x);
    D_cur *= det_x * MyPow<T>(s0, n);
  }
#ifdef DEBUG_ISOTYPIC_PIECES
  os << "ISOM_PIECES: twists, [K:Q] = " << d << ", |d_K| = " << dK
     << ", trace bound " << bound_tr << "\n";
#endif
  T Btr = UniversalScalarConversion<T, Tint>(
      UniversalCeilScalarInteger<Tint, T>(bound_tr));
  T bound2 = Btr * Btr;
  T const &det_max = bound_det;
  // the Gram matrices A phi, phi in S, of x(M'') in N: in (1/s0) Z
  std::vector<MyMatrix<T>> gramsS;
  for (auto const &Si : S) {
    gramsS.push_back(s0 * A * Si);
  }
  std::vector<MyMatrix<T>> GB =
      UnflattenMatrices(IntegralSpaceSaturation(FlattenMatrices(gramsS)), n);
  for (auto &G : GB) {
    G /= s0;
  }
  int k = UniversalScalarConversion<int, size_t>(GB.size());
  MyMatrix<T> Q(k, k);
  for (int a = 0; a < k; a++) {
    for (int b = 0; b < k; b++) {
      Q(a, b) = TraceOfProduct(MyMatrix<T>(Ainv * GB[a]),
                               MyMatrix<T>(Ainv * GB[b]));
    }
  }
  MyMatrix<T> Qinv = Inverse(Q);
  // the box of the coordinates: |v_a| <= sqrt(bound2 Qinv(a, a))
  std::vector<Tint> box(k);
  for (int a = 0; a < k; a++) {
    box[a] = IntegerSquareRoot(
        UniversalFloorScalarInteger<Tint, T>(bound2 * Qinv(a, a)));
  }
  std::set<std::vector<MyMatrix<T>>> seen_tw;
  std::vector<GroupLattice<T>> twists;
  std::vector<Tint> v(k);
  std::function<void(int)> rec = [&](int i) -> void {
    if (i == k) {
      MyMatrix<T> G = ZeroMatrix<T>(n, n);
      for (int u = 0; u < k; u++) {
        G += UniversalScalarConversion<T, Tint>(v[u]) * GB[u];
      }
      MyMatrix<T> phi = Ainv * G;
      T tr = phi.trace();
      T tr2 = TraceOfProduct(phi, phi);
      if (tr <= 0 || tr > Btr || tr2 > bound2) {
        return;
      }
      T detG = DeterminantMat(G);
      if (detG <= 0 || detG > det_max || !IsPositiveDefinite(G, os)) {
        return;
      }
      // the twist is kept in the coordinates of M'', those of the operators
      // of the maximal orders (up_to_maximal), not in its canonical basis
      GroupLattice<T> tw{G, M.gens};
      if (seen_tw.insert(PieceCanonicalKey<T, Tint, Tgroup>(tw, os).key)
              .second) {
        twists.push_back(tw);
      }
      return;
    }
    for (Tint x = -box[i]; x <= box[i]; x++) {
      v[i] = x;
      rec(i + 1);
    }
  };
  rec(0);
#ifdef DEBUG_ISOTYPIC_PIECES
  os << "ISOM_PIECES: twists, trace bound " << Btr << ", " << twists.size()
     << " twists\n";
#endif
  // the starts: the sums of c twists; at each prime of G up to a maximal
  // p^{-2a}-integral Lambda'_p-lattice
  std::set<std::vector<MyMatrix<T>>> known;
  std::vector<GroupLattice<T>> queue;
  auto insert = [&](GroupLattice<T> const &L) -> void {
    auto [key, Lc] = PieceCanonicalKey<T, Tint, Tgroup>(L, os);
    if (known.insert(key).second) {
      queue.push_back(Lc);
    }
  };
  // up to the maximal lattices at the primes of G where they are unique;
  // at the others (bad primes, MaximalLattices.h) the pieces are reached
  // by all the steps up from the sums of twists, as at the primes outside
  // G
  std::vector<bool> unique_at;
  for (auto const &p : gp) {
    unique_at.push_back(MaximalLatticesUniqueAt<T, Tint>(M, p));
#ifdef DEBUG_ISOTYPIC_PIECES
    if (!unique_at.back()) {
      os << "ISOM_PIECES: twists, the maximal lattices are not unique at p="
         << p << ", all the steps up there\n";
    }
#endif
  }
  auto up_to_maximal = [&](GroupLattice<T> L) -> GroupLattice<T> {
    for (size_t ip = 0; ip < gp.size(); ip++) {
      if (unique_at[ip]) {
        L = UpToMaximalLattice<T, Tint>(L, orders[ip], gp[ip], n, false);
      }
    }
    return L;
  };
  std::vector<size_t> idx(c, 0);
  std::function<void(int, size_t)> rec2 = [&](int i, size_t from) -> void {
    if (i == c) {
      GroupLattice<T> L = twists[idx[0]];
      for (int u = 1; u < c; u++) {
        L = DirectSumGroupLattice(L, twists[idx[u]]);
      }
      insert(up_to_maximal(L));
      return;
    }
    for (size_t t = from; t < twists.size(); t++) {
      idx[i] = t;
      rec2(i + 1, t);
    }
  };
  if (!twists.empty()) {
    rec2(0, 0);
  }
#ifdef DEBUG_ISOTYPIC_PIECES
  size_t n_start = queue.size();
#endif
  // the integral overlattices at the primes outside G and at the primes of
  // G where the maximal lattices are not unique
  std::set<Tint> gp_set;
  for (size_t ip = 0; ip < gp.size(); ip++) {
    if (unique_at[ip]) {
      gp_set.insert(gp[ip]);
    }
  }
  for (size_t pos = 0; pos < queue.size(); pos++) {
    GroupLattice<T> L = queue[pos];
    T det = DeterminantMat(L.gram);
    Tint num = UniversalScalarConversion<Tint, T>(T_abs(det) * GetDenominator(det));
    if (num <= 1) {
      continue;
    }
    T den = MatrixDenominator(L.gram);
    for (auto const &[q, e] : FactorsIntMap(num)) {
      if (e < 2 || gp_set.count(q) > 0) {
        continue;
      }
      GroupLattice<T> Ls = L;
      Ls.gram *= den;
      T_small_prime q_s = UniversalScalarConversion<T_small_prime, Tint>(q);
      size_t n_down = 0;
      for (auto N : FlipNeighbors(Ls, q_s, n_down, false, true)) {
        N.gram /= den;
        insert(N);
      }
    }
  }
#ifdef DEBUG_ISOTYPIC_PIECES
  os << "ISOM_PIECES: twists, " << n_start << " starts, " << queue.size()
     << " lattices before the steps down\n";
#endif
  return StepsDownWithCut<T, Tint, Tgroup>(queue, dets, gp, hi, os);
}

// clang-format off
#endif  // SRC_GENERA_ISOTYPICPIECES_H_
// clang-format on
