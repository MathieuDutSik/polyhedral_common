// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSSEED_H_
#define SRC_GENERA_HERMITIANGENUSSEED_H_

// clang-format off
#include "HermitianGenusSymbol.h"
#include "HermitianGenusSeed_parsing.h"
#include "Basic_random.h"
#include <algorithm>
#include <compare>
#include <limits>
#include <optional>
#include <random>
#include <cstdlib>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_HERMITIAN_GENUS_SEED
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_HERMITIAN_GENUS_SEED
#endif

/*
  The bounds of the descent of OrderSeedFromSpace, set by hand: they bound
  the cost of one step, the breadth first search going on from every
  lattice of a new symbol. In the second pass, per lattice and side:
  - HERM_SEED_MAX_LINES lines of L / P L, all of them when there are not
    more, otherwise as many random ones;
  - at most HERM_SEED_MAX_FORMS hyperplanes from the span of the form, or
    HERM_SEED_MAX_FORMS_SPLIT at a split prime of norm above
    HERM_SEED_LARGE_FIELD, where part of them is enough.
  The random lines come from an engine of seed HERM_SEED_RANDOM_SEED, the
  same on every run.
 */
constexpr size_t HERM_SEED_MAX_LINES = 3000;
constexpr size_t HERM_SEED_MAX_FORMS = 100000;
constexpr size_t HERM_SEED_MAX_FORMS_SPLIT = 1000;
constexpr uint64_t HERM_SEED_LARGE_FIELD = 1000;
constexpr uint64_t HERM_SEED_RANDOM_SEED = 1;

/*
  The search of the element a of the space diag(1, ..., 1, a) in
  HermSeedFromSymbol: the vectors of trace norm at most a bound that
  starts at 4 deg and doubles. Such an a exists for a valid symbol
  (Landherr), and the small ones are found first: HERM_SEED_MAX_SPACE_BOUND
  is a safety net, under SANITY_CHECK_HERMITIAN_GENUS_SEED.
 */
constexpr int HERM_SEED_MAX_SPACE_BOUND = 1000000;

/*
  A lattice in a genus of positive definite Hermitian lattices over the
  order O_E of a CM field, from its symbol (HermitianGenusSymbol.h), as
  representative(G) of Hecke.jl, at every prime (with the norm valuations
  at the dyadic ramified ones).

  1. The space. A Hermitian space of dimension m is determined, at a finite
     prime p of K_0, by the norm class of its determinant, and is definite
     at every real place when it is diag(1, ..., 1, a) with a totally
     positive. So a is searched among the small totally positive elements
     of O_{K_0} (the short vectors of Tr_{K_0}(x^2) on O_{K_0}, the fixed
     points of the conjugation) for a norm class -1 exactly at the primes
     where the symbol has its determinant -1 (the split primes have none);
     the product formula makes the number of those primes even, which the
     symbol must satisfy.
  2. A maximal lattice. From O_E^m with that form, the integral overlattices
     M + P^{-1} x of index N(P) are taken while there are some, at the
     primes above the divisors of 2 det, integral being for the norm: h(x,
     x) in O_{K_0} for all x, that is h(z_k, z_k) and Tr_{E/K_0} h(z_k, z_l)
     in O_{K_0} on a Z-basis. The norm-maximal lattices of a space are
     locally isometric (Kirschmer, Habilitation, Lemma 3.5.2), so every
     integral lattice of the space is, locally, isometric to a sublattice of
     M.
  3. The descent. At a prime p of K_0 where the local symbol of M is not
     that of the genus, a breadth first search over the sublattices of
     index N(P) (the kernels of the nonzero O_E-linear maps M -> O_E / P, at
     P and at conj(P)), one lattice being kept per local symbol: two
     lattices with the same symbol at p are locally isometric, so they have
     the same sublattices up to isometry and the search on the symbols is
     complete. The volume v_P(det) grows by one at each step, which bounds
     the search by that of the genus. The descent at p does not change the
     lattice at the other primes.
  4. Under SANITY_CHECK_HERMITIAN_GENUS_SEED, the result is checked against
     the symbol at every prime.

  References:
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (representative)
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Lemma 3.5.2: the maximal
    lattices form one genus; Theorem 3.3.6 and, at the ramified dyadic
    primes, Theorem 3.3.18; Remark 3.4.2(3): the definite space <1, ..., 1,
    d>; Algorithms 3.5.4-3.5.7: the maximal lattice and the descent)
 */

// The primes of O_E above each ell, kept so that their indices stay fixed.
template <typename T, typename Tint> struct HermPrimeCache {
  std::reference_wrapper<NumberFieldOrder<T, Tint> const> ord;
  std::map<Tint, std::vector<PrimeIdeal<Tint>>> primes;
  explicit HermPrimeCache(NumberFieldOrder<T, Tint> const &_ord) : ord(_ord) {}
  std::vector<PrimeIdeal<Tint>> const &at(Tint const &ell) {
    auto iter = primes.find(ell);
    if (iter == primes.end()) {
      iter = primes.emplace(ell, PrimeIdealsAbove(ord.get(), ell)).first;
    }
    return iter->second;
  }
};

// A prime of K_0: the rational prime and the index of a prime of E above it.
template <typename Tint> struct HermK0Ref {
  Tint ell;
  size_t i_P;
  std::weak_ordering operator<=>(HermK0Ref const &) const = default;
};

// The representative i_P of the prime of K_0 under the prime j of E.
template <typename Tint>
size_t HermK0Representative(std::vector<PrimeIdeal<Tint>> const &l_prime,
                            size_t j) {
  return std::min(j, l_prime[j].conj_index);
}

/*
  The prime of K_0 named by ell and the element elt (theta coordinates),
  or nothing with the reason in error (an input to report): ell is not a
  prime, no element names one of several primes above ell, the element
  has not deg coordinates or names no prime.
 */
template <typename T, typename Tint>
std::optional<HermK0Ref<Tint>>
HermResolvePrime(HermPrimeCache<T, Tint> &cache, Tint const &ell,
                 std::vector<T> const &elt, std::string &error) {
  NumberFieldOrder<T, Tint> const &ord = cache.ord;
  std::ostringstream os_ell;
  os_ell << ell;
  if (ell < 2 || !IsPrime(ell)) {
    error = os_ell.str() + " in a symbol is not a prime";
    return {};
  }
  std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell);
  std::vector<size_t> l_rep;
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (HermK0Representative(l_prime, j) == j) {
      l_rep.push_back(j);
    }
  }
  if (elt.empty()) {
    if (l_rep.size() != 1) {
      error = "several primes of K_0 above " + os_ell.str() +
              ", one must be named by an element";
      return {};
    }
    return HermK0Ref<Tint>{ell, l_rep[0]};
  }
  if (elt.size() != UniversalScalarConversion<size_t, int>(ord.deg)) {
    error = "the element naming a prime above " + os_ell.str() + " has " +
            std::to_string(elt.size()) +
            " coordinates, the field degree is " + std::to_string(ord.deg);
    return {};
  }
  MyVector<T> a_e = ord.to_e(ElemE<T>(elt));
  for (size_t j : l_rep) {
    if (EIsZero(PrimeIdealResidueRat(l_prime[j], a_e), l_prime[j].F)) {
      return HermK0Ref<Tint>{ell, j};
    }
  }
  error = "the element names no prime above " + os_ell.str();
  return {};
}

// The n_i of a dyadic ramified symbol: min_j 2 max(0, s_i - s_j) + 2 k_j.
inline std::vector<int> HermDyadicNi(LocalSymbol const &g) {
  size_t t = g.blocks.size();
  std::vector<int> ni(t);
  for (size_t i = 0; i < t; i++) {
    // the norms may be negative: no value of best can mean "not set"
    int best = 0;
    for (size_t j = 0; j < t; j++) {
      int v = 2 * std::max(0, g.blocks[i].scale - g.blocks[j].scale) + 2 * g.norms[j];
      if (j == 0 || v < best) {
        best = v;
      }
    }
    ni[i] = best;
  }
  return ni;
}

/*
  Whether two dyadic ramified symbols with the same scales and ranks are
  the same local genus (Hecke's == of HermLocalGenus), e = v_P(D_{E/K}).
 */
inline bool HermDyadicEquivalent(LocalSymbol const &g1,
                                 LocalSymbol const &g2, int e) {
  size_t t = g1.blocks.size();
  if (g1.det() != g2.det()) {
    return false;
  }
  for (size_t i = 0; i < t; i++) {
    bool normal1 = g1.blocks[i].scale == 2 * g1.norms[i];
    bool normal2 = g2.blocks[i].scale == 2 * g2.norms[i];
    if (normal1 != normal2) {
      return false;
    }
  }
  std::vector<int> ni1 = HermDyadicNi(g1), ni2 = HermDyadicNi(g2);
  if (ni1 != ni2) {
    return false;
  }
  int d1 = 1, d2 = 1;
  for (size_t i = 0; i + 1 < t; i++) {
    d1 *= g1.blocks[i].det;
    d2 *= g2.blocks[i].det;
    if (d1 * d2 != 1 &&
        2 * (e - 1) < ni1[i] + ni1[i + 1] - 2 * g1.blocks[i].scale) {
      return false;
    }
  }
  return true;
}

/*
  The equality of local symbols, as == of Hecke.jl: the same scales and
  ranks and the same determinant; at a ramified prime that is not dyadic,
  also the same determinants of the blocks of even scale (those of odd
  scale are hyperbolic); at a dyadic ramified prime (Kirschmer, Theorem
  3.3.6), the same normal blocks (scale twice the norm), the same
  invariants n_i = min_j 2 max(0, s_i - s_j) + 2 n_j, and where the partial
  determinants differ 2 (e - 1) >= n_i + n_{i+1} - 2 s_i, e the valuation
  of the different (diff_val).
 */
inline bool HermLocalSymbolEquivalent(LocalSymbol const &a,
                                      LocalSymbol const &b, bool ramified,
                                      bool dyadic = false, int diff_val = 0) {
  size_t t = a.blocks.size();
  if (t != b.blocks.size()) {
    return false;
  }
  for (size_t i = 0; i < t; i++) {
    if (a.blocks[i].scale != b.blocks[i].scale || a.blocks[i].rank != b.blocks[i].rank) {
      return false;
    }
  }
  if (a.det() != b.det()) {
    return false;
  }
  if (!ramified) {
    return true;
  }
  if (!dyadic) {
    for (size_t i = 0; i < t; i++) {
      if (a.blocks[i].scale % 2 == 0 && a.blocks[i].det != b.blocks[i].det) {
        return false;
      }
    }
    return true;
  }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SEED
  // the symbols parsed are checked by HermDyadicNormsError
  if (a.norms.size() != t || b.norms.size() != t) {
    std::cerr << "HERMSEED: a dyadic ramified symbol needs the norm "
                 "valuations\n";
    throw TerminalException{1};
  }
#endif
  return HermDyadicEquivalent(a, b, diff_val);
}

inline int HermLocalSymbolVolume(LocalSymbol const &a) {
  int v = 0;
  for (auto const &bl : a.blocks) {
    v += bl.scale * bl.rank;
  }
  return v;
}

// Whether the lattice L has its norm in O_{K_0}.
template <typename T, typename Tint>
bool HermIsNormIntegral(OrderLattice<T, Tint> const &L) {
  int n = L.n();
  MyMatrix<T> C = UniversalMatrixConversion<T, Tint>(L.ord.get().conj).transpose();
  for (int k = 0; k < n; k++) {
    MyVector<Tint> ek = ZeroVector<Tint>(n);
    ek(k) = 1;
    if (!IsIntegralVector(L.form(ek, ek))) {
      return false;
    }
    for (int l = k + 1; l < n; l++) {
      MyVector<Tint> el = ZeroVector<Tint>(n);
      el(l) = 1;
      MyVector<T> h = L.form(ek, el);
      if (!IsIntegralVector(MyVector<T>(h + C * h))) {
        return false;
      }
    }
  }
  return true;
}

/*
  Whether the lattice is one of those the seed walks through: norm integral
  for a Hermitian lattice; for a quadratic lattice (the identity involution)
  of integral scale, h(x, y) in O_K, as are the lattices of the genera
  (QuadraticGenera.h), and not only of a norm in O_K: the lattices of the
  norm O_K at a dyadic prime go far below the target (a scale pi^{-e}), and
  the walk from them is long.
 */
template <typename T, typename Tint>
bool OrderSeedIsIntegral(OrderLattice<T, Tint> const &L) {
  if (L.ord.get().conj != IdentityMat<Tint>(L.ord.get().deg)) {
    return HermIsNormIntegral(L);
  }
  int n = L.n();
  for (int k = 0; k < n; k++) {
    MyVector<Tint> ek = ZeroVector<Tint>(n);
    ek(k) = 1;
    for (int l = k; l < n; l++) {
      MyVector<Tint> el = ZeroVector<Tint>(n);
      el(l) = 1;
      if (!IsIntegralVector(L.form(ek, el))) {
        return false;
      }
    }
  }
  return true;
}

// The lattice M + I x for x in M and I a fractional ideal (rows on e), in
// the coordinates of M.
template <typename T, typename Tint>
MyMatrix<T> HermAddIdealTimes(OrderLattice<T, Tint> const &L,
                              MyMatrix<T> const &I, MyVector<Tint> const &x) {
  int n = L.n();
  int d = L.ord.get().deg;
  MyMatrix<T> Gens(n + I.rows(), n);
  Gens.topRows(n) = IdentityMat<T>(n);
  MyVector<T> x_T = UniversalVectorConversion<T, Tint>(x);
  std::vector<MyMatrix<T>> Omega_T =
      UniversalStdVectorMatrixConversion<T, Tint>(L.Omega);
  for (int r = 0; r < I.rows(); r++) {
    MyMatrix<T> Mc = ZeroMatrix<T>(n, n);
    for (int a = 0; a < d; a++) {
      if (I(r, a) != 0) {
        Mc += I(r, a) * Omega_T[a];
      }
    }
    MyVector<T> cx = Mc.transpose() * x_T;
    for (int k = 0; k < n; k++) {
      Gens(n + r, k) = cx(k);
    }
  }
  return GetZbasis(Gens);
}

// The vector of L of the residues z (a vector of L / C L of an
// OrderLineSpace, line_vector or vector_of_codes), in the coordinates of L.
template <typename Tint>
MyVector<Tint> HermLiftResidues(std::vector<int64_t> const &z) {
  int n = UniversalScalarConversion<int, size_t>(z.size());
  MyVector<Tint> x(n);
  for (int k = 0; k < n; k++) {
    x(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
  }
  return x;
}

/*
  The kernel of the O_E-linear map M -> O_E / P whose coordinates on the
  F_q-basis of the line space are c (codes), in the coordinates of M.
 */
template <typename T, typename Tint>
MyMatrix<T> HermHyperplaneSublattice(OrderLattice<T, Tint> const &L,
                                     OrderLineSpace const &ls,
                                     ModVector const &c) {
  int n = L.n();
  int64_t ell = ls.ell();
  uint64_t ell_u = ls.F.p;
  int f = ls.F.f;
  FiniteFieldCodes C = MakeFiniteFieldCodes(ls.F);
  std::vector<std::vector<int64_t>> func;
  for (int k = 0; k < n; k++) {
    std::vector<int64_t> z(n, 0);
    z[k] = 1;
    std::vector<uint64_t> coord = ls.coordinates(z);
    uint64_t val = 0;
    for (int j = 0; j < ls.m; j++) {
      val = EAdd(val, EMul(coord[j], c[j], C), C);
    }
    std::vector<int64_t> row(f, 0);
    for (int t = 0; t < f; t++) {
      row[t] = UniversalScalarConversion<int64_t, uint64_t>(val % ell_u);
      val /= ell_u;
    }
    func.push_back(row);
  }
  Tint ell_T = UniversalScalarConversion<Tint, int64_t>(ell);
  MyMatrix<Tint> Ker = NullspaceMatMod(RowsToMatrix<Tint>(func, f), ell_T);
  MyMatrix<T> Gens(Ker.rows() + n, n);
  Gens.topRows(Ker.rows()) = UniversalMatrixConversion<T, Tint>(Ker);
  Gens.bottomRows(n) =
      UniversalScalarConversion<T, Tint>(ell_T) * IdentityMat<T>(n);
  return GetZbasis(Gens);
}

/*
  The residue res_P(pi^{-s} h(x, y)) (code), for x, y in the coordinates of
  L with h(x, y) in P^s: pi a uniformizer of P prime to the other primes
  above ell.
 */
template <typename T, typename Tint> struct HermScaledResidue {
  std::reference_wrapper<OrderLattice<T, Tint> const> L;
  std::reference_wrapper<std::vector<PrimeIdeal<Tint>> const> l_prime;
  size_t i_P;
  // y -> y pi^{-1} (s > 0) or y pi (s <= 0), n_mul = |s| times
  MyMatrix<T> Mul;
  int n_mul;
  uint64_t operator()(MyVector<Tint> const &x, MyVector<Tint> const &y) const {
    OrderLattice<T, Tint> const &lat = L;
    std::vector<PrimeIdeal<Tint>> const &primes = l_prime;
    MyVector<T> u = lat.form(x, y);
    for (int t = 0; t < n_mul; t++) {
      u = Mul * u;
    }
    return FqEncode(HermResidueAtP(lat.ord.get(), primes, i_P, u), primes[i_P].F);
  }
};

template <typename T, typename Tint>
HermScaledResidue<T, Tint>
MakeHermScaledResidue(OrderLattice<T, Tint> const &L,
                      std::vector<PrimeIdeal<Tint>> const &l_prime,
                      size_t i_P, int scale) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  MyVector<Tint> pi = PrimeIdealUniformizer<T, Tint>(l_prime, i_P);
  MyMatrix<T> M_pi = UniversalMatrixConversion<T, Tint>(ord.mult_matrix(pi));
  // y -> y pi (product(pi, y) = mult_matrix(pi)^T y), and its inverse
  MyMatrix<T> M_pi_t = M_pi.transpose();
  return {L, l_prime, i_P,
          (scale <= 0) ? M_pi_t : MyMatrix<T>(Inverse(M_pi_t)),
          (scale <= 0) ? -scale : scale};
}

/*
  The residue matrix of the form at P on the F_q-basis w of ls (the lines of
  L / P L): R[j][k] = res_P(pi^{-s} h(w_j, w_k)) (codes), pi a uniformizer
  of P prime to the other primes above ell, s = scale such that pi^{-s} h
  is integral at P (s the least valuation of h(L, L) at P, or below it).
  With right_all the w_k are replaced by the Z-basis of L: at a split P,
  h(x, y) modulo P depends on x modulo P and on y modulo conj(P).
 */
template <typename T, typename Tint>
std::vector<std::vector<uint64_t>>
HermResidueFormMatrix(OrderLattice<T, Tint> const &L,
                      std::vector<PrimeIdeal<Tint>> const &l_prime,
                      size_t i_P, OrderLineSpace const &ls, int scale,
                      bool right_all = false) {
  int n = L.n();
  int m = ls.m;
  HermScaledResidue<T, Tint> res = MakeHermScaledResidue(L, l_prime, i_P, scale);
  std::vector<MyVector<Tint>> l_w;
  for (int j = 0; j < m; j++) {
    ModVector e(m, 0);
    e[j] = 1;
    l_w.push_back(HermLiftResidues<Tint>(ls.vector_of_codes(e)));
  }
  std::vector<MyVector<Tint>> l_right = l_w;
  if (right_all) {
    l_right.clear();
    for (int k = 0; k < n; k++) {
      MyVector<Tint> ek = ZeroVector<Tint>(n);
      ek(k) = 1;
      l_right.push_back(ek);
    }
  }
  int n_right = UniversalScalarConversion<int, size_t>(l_right.size());
  std::vector<std::vector<uint64_t>> R(m, std::vector<uint64_t>(n_right));
  for (int j = 0; j < m; j++) {
    for (int k = 0; k < n_right; k++) {
      R[j][k] = res(l_w[j], l_right[k]);
    }
  }
  return R;
}

// A reduced echelon basis (rows, codes) of the F_q-span of the vectors l_v.
inline std::vector<std::vector<uint64_t>>
HermFqSpanBasis(FiniteField const &F, std::vector<std::vector<uint64_t>> l_v) {
  FiniteFieldCodes C = MakeFiniteFieldCodes(F);
  uint64_t minus_one = ENeg(EOne(C), C);
  std::vector<std::vector<uint64_t>> basis;
  std::vector<int> pivots;
  for (auto &col : l_v) {
    int m = UniversalScalarConversion<int, size_t>(col.size());
    for (size_t b = 0; b < basis.size(); b++) {
      uint64_t c = col[pivots[b]];
      if (c != 0) {
        uint64_t f = EMul(c, minus_one, C);
        for (int j = 0; j < m; j++) {
          col[j] = EAdd(col[j], EMul(f, basis[b][j], C), C);
        }
      }
    }
    int piv = -1;
    for (int j = 0; j < m && piv < 0; j++) {
      if (col[j] != 0) {
        piv = j;
      }
    }
    if (piv < 0) {
      continue;
    }
    uint64_t inv = EInv(col[piv], C);
    for (int j = 0; j < m; j++) {
      col[j] = EMul(col[j], inv, C);
    }
    // keep the basis reduced at the new pivot
    for (size_t b = 0; b < basis.size(); b++) {
      uint64_t c = basis[b][piv];
      if (c != 0) {
        uint64_t f = EMul(c, minus_one, C);
        for (int j = 0; j < m; j++) {
          basis[b][j] = EAdd(basis[b][j], EMul(f, col[j], C), C);
        }
      }
    }
    basis.push_back(col);
    pivots.push_back(piv);
  }
  return basis;
}

// The lines of the span of the rows of basis (codes): their vectors.
inline std::vector<ModVector>
HermFqSpanLines(FiniteField const &F,
                std::vector<std::vector<uint64_t>> const &basis,
                size_t max_lines) {
  FiniteFieldCodes C = MakeFiniteFieldCodes(F);
  std::vector<ModVector> res;
  int r = UniversalScalarConversion<int, size_t>(basis.size());
  if (r == 0) {
    return res;
  }
  int m = UniversalScalarConversion<int, size_t>(basis[0].size());
  FqCheckCodes(F);
  size_t n_line = NumberProjectiveLinesCapped(r, F.q, max_lines);
  for (size_t idx = 0; idx < n_line; idx++) {
    ModVector a = ProjectiveLineOfIndex(r, F.q, idx);
    ModVector c(m, 0);
    for (int j = 0; j < m; j++) {
      uint64_t val = 0;
      for (int b = 0; b < r; b++) {
        val = EAdd(val, EMul(a[b], basis[b][j], C), C);
      }
      c[j] = val;
    }
    res.push_back(c);
  }
  return res;
}

/*
  The left kernel of R over F_q: the a with sum_j a_j R[j][k] = 0 for every
  k, as an echelon basis (rows, codes).
 */
inline std::vector<std::vector<uint64_t>>
HermFqLeftKernel(FiniteField const &F,
                 std::vector<std::vector<uint64_t>> const &R) {
  int m = UniversalScalarConversion<int, size_t>(R.size());
  FiniteFieldCodes C = MakeFiniteFieldCodes(F);
  uint64_t minus_one = ENeg(EOne(C), C);
  // row reduction of [R | I]: the rows of I next to the zero rows of R
  int nc = m == 0 ? 0 : UniversalScalarConversion<int, size_t>(R[0].size());
  std::vector<std::vector<uint64_t>> A(m, std::vector<uint64_t>(nc + m, 0));
  for (int j = 0; j < m; j++) {
    for (int k = 0; k < nc; k++) {
      A[j][k] = R[j][k];
    }
    A[j][nc + j] = 1;
  }
  int row = 0;
  for (int col = 0; col < nc && row < m; col++) {
    int piv = -1;
    for (int j = row; j < m && piv < 0; j++) {
      if (A[j][col] != 0) {
        piv = j;
      }
    }
    if (piv < 0) {
      continue;
    }
    std::swap(A[row], A[piv]);
    uint64_t inv = EInv(A[row][col], C);
    for (auto &x : A[row]) {
      x = EMul(x, inv, C);
    }
    for (int j = 0; j < m; j++) {
      if (j != row && A[j][col] != 0) {
        uint64_t f = EMul(A[j][col], minus_one, C);
        for (int c = 0; c < nc + m; c++) {
          A[j][c] = EAdd(A[j][c], EMul(f, A[row][c], C), C);
        }
      }
    }
    row++;
  }
  std::vector<std::vector<uint64_t>> ker;
  for (int j = row; j < m; j++) {
    ker.push_back(std::vector<uint64_t>(A[j].begin() + nc, A[j].end()));
  }
  return HermFqSpanBasis(F, ker);
}

/*
  The hyperplanes of L / P L given by the form, for the descent: with s
  the least scale of L at P (h(L, L) = P^s locally), the maps
  x -> res_P(pi^{-s} h(x, v)), v in L, are linear forms on L / P L (they
  vanish on P L). They span the dual of the scale-s Jordan block, so their
  kernels are the sublattices that change that block, which are few among
  all the hyperplanes of L / P L (the others are reached as well by the
  random lines of the descent). The forms are returned by their values on
  the F_q-basis of ls (codes, as HermHyperplaneSublattice takes them), one
  per line of their span, at most max_forms of them.
 */
template <typename T, typename Tint>
std::vector<ModVector>
HermFormHyperplanes(OrderLattice<T, Tint> const &L,
                    std::vector<PrimeIdeal<Tint>> const &l_prime,
                    size_t i_P, OrderLineSpace const &ls, int scale,
                    size_t max_forms) {
  std::vector<std::vector<uint64_t>> R =
      HermResidueFormMatrix(L, l_prime, i_P, ls, scale,
                            l_prime[i_P].type == PrimeIdealType::Split);
  int m = ls.m;
  int n_right = m == 0 ? 0 : UniversalScalarConversion<int, size_t>(R[0].size());
  // the columns R(., k) = (res_P(rho h(w_j, w_k)))_j
  std::vector<std::vector<uint64_t>> l_col;
  for (int k = 0; k < n_right; k++) {
    std::vector<uint64_t> col(m);
    for (int j = 0; j < m; j++) {
      col[j] = R[j][k];
    }
    l_col.push_back(col);
  }
  return HermFqSpanLines(ls.F, HermFqSpanBasis(ls.F, l_col), max_forms);
}

/*
  The hyperplanes of L / P L of each kind, built rather than searched for,
  at a prime P = conj(P) that is not dyadic. With W_t = { v in L : h(v, L)
  in P^t } and the residue form B_t(x, y) = res_P(pi^{-t} h(x, y)) on W_t
  (its radical is W_{t+1} + (P L cap W_t), its non-degenerate quotient the
  Jordan block of scale t), each v of W_t outside the radical gives the
  linear form x -> B_t(x, v) on L / P L, which vanishes on W_{t+1}: its
  kernel changes the block of scale t (Hecke.jl builds the same vectors in
  _locally_isometric_sublattice_inert). Per block: a v with B_t(v, v) = 0
  and, at a ramified P, a v with B_t(v, v) of each square class, otherwise
  one with B_t(v, v) != 0. The isotropic v at a large P are a fraction 1 / q
  of the lines, so no sample of lines finds them; here they come from a
  square root in F_q (the norm map of the residue extension is onto at an
  inert P). Each form is given by its values on the F_q-basis of ls
  (codes), normalized.
 */
template <typename T, typename Tint, typename Flattice>
std::vector<ModVector>
HermBlockHyperplanes(OrderLattice<T, Tint> const &L, MyMatrix<T> const &A,
                     Flattice const &lattice_of,
                     std::vector<PrimeIdeal<Tint>> const &l_prime,
                     size_t i_P, OrderLineSpace const &ls,
                     LocalSymbol const &sym) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  FiniteField const &F = ls.F;
  FiniteFieldCodes C = MakeFiniteFieldCodes(F);
  int n = L.n();
  int f = F.f;
  Tint const &ell = P.ell;
  uint64_t ell_u = F.p;
  // at a ramified P, and at a prime of a quadratic lattice (type
  // Trivial), the residue form is symmetric: B_t(lambda v, lambda v) =
  // lambda^2 B_t(v, v)
  bool ramified = P.type == PrimeIdealType::Ramified ||
                  P.type == PrimeIdealType::Trivial;
  std::vector<int> l_scale;
  for (auto const &bl : sym.blocks) {
    l_scale.push_back(bl.scale);
  }
  std::sort(l_scale.begin(), l_scale.end());
  std::vector<ModVector> res;
  std::set<ModVector> seen;
  auto basis_vector = [&](int k) -> MyVector<Tint> {
    MyVector<Tint> ek = ZeroVector<Tint>(n);
    ek(k) = 1;
    return ek;
  };
  T ell_T = UniversalScalarConversion<T, Tint>(ell);
  // the F_q-basis of ls, in the coordinates of L
  std::vector<MyVector<Tint>> l_w;
  for (int j = 0; j < ls.m; j++) {
    ModVector e(ls.m, 0);
    e[j] = 1;
    l_w.push_back(HermLiftResidues<Tint>(ls.vector_of_codes(e)));
  }
  // W_s in the coordinates of L
  MyMatrix<T> W = IdentityMat<T>(n);
  int s = l_scale.empty() ? 0 : l_scale[0];
  for (int t : l_scale) {
    // W_{s+1}: the kernel of v -> (B_s(e_k, v))_k on W_s / ell W_s
    while (s < t) {
      HermScaledResidue<T, Tint> res_s = MakeHermScaledResidue(L, l_prime, i_P, s);
      std::vector<std::vector<int64_t>> rows;
      for (int i = 0; i < n; i++) {
        MyVector<Tint> b =
            UniversalVectorConversion<Tint, T>(MyVector<T>(GetMatrixRow(W, i)));
        std::vector<int64_t> row(n * f);
        for (int k = 0; k < n; k++) {
          uint64_t c = res_s(basis_vector(k), b);
          for (int u = 0; u < f; u++) {
            row[k * f + u] = UniversalScalarConversion<int64_t, uint64_t>(c % ell_u);
            c /= ell_u;
          }
        }
        rows.push_back(row);
      }
      MyMatrix<Tint> Ker = NullspaceMatMod(RowsToMatrix<Tint>(rows, n * f), ell);
      MyMatrix<T> Gens(Ker.rows() + n, n);
      Gens.topRows(Ker.rows()) = UniversalMatrixConversion<T, Tint>(Ker) * W;
      Gens.bottomRows(n) = ell_T * W;
      W = GetZbasis(Gens);
      s++;
    }
    // the residue form B_t on W_t, on the F_q-basis of W_t / P W_t
    OrderLattice<T, Tint> LW = lattice_of(MyMatrix<T>(W * A));
    OrderLineSpace lsW = OrderLineSpaceOf(LW, P);
    HermScaledResidue<T, Tint> resW = MakeHermScaledResidue(LW, l_prime, i_P, t);
    int mW = lsW.m;
    auto vec_of = [&](ModVector const &c) -> MyVector<Tint> {
      return HermLiftResidues<Tint>(lsW.vector_of_codes(c));
    };
    auto B = [&](ModVector const &x, ModVector const &y) -> FqElt {
      return FqDecode(resW(vec_of(x), vec_of(y)), F);
    };
    auto unit = [&](int j) -> ModVector {
      ModVector e(mW, 0);
      e[j] = 1;
      return e;
    };
    // x + lambda y
    auto axpy = [&](ModVector const &x, FqElt const &lambda,
                    ModVector const &y) -> ModVector {
      uint64_t l = FqEncode(lambda, F);
      ModVector z = x;
      for (int j = 0; j < mW; j++) {
        z[j] = EAdd(z[j], EMul(l, y[j], C), C);
      }
      return z;
    };
    auto is_radical = [&](ModVector const &x) -> bool {
      for (int j = 0; j < mW; j++) {
        if (!EIsZero(B(unit(j), x), F)) {
          return false;
        }
      }
      return true;
    };
    // an orthogonal family of anisotropic vectors spanning the quotient,
    // and an isotropic vector met on the way
    std::vector<ModVector> O;
    std::vector<FqElt> dO;
    std::vector<ModVector> l_v;
    std::optional<ModVector> iso;
    for (int j = 0; j < mW; j++) {
      ModVector u = unit(j);
      for (size_t i = 0; i < O.size(); i++) {
        FqElt coef = EMul(B(u, O[i]), EInv(dO[i], F), F);
        u = axpy(u, ENeg(coef, F), O[i]);
      }
      FqElt du = B(u, u);
      if (!EIsZero(du, F)) {
        O.push_back(u);
        dO.push_back(du);
      } else if (!iso && !is_radical(u)) {
        iso = u;
      }
    }
    // the anisotropic vectors: one, or one per square class at a ramified P
    if (!O.empty()) {
      l_v.push_back(O[0]);
    }
    if (ramified && !O.empty()) {
      int cls0 = FqQuadraticCharacter(dO[0], F);
      bool other = false;
      for (size_t i = 1; i < O.size() && !other; i++) {
        if (FqQuadraticCharacter(dO[i], F) != cls0) {
          l_v.push_back(O[i]);
          other = true;
        }
      }
      // O[0] + lambda O[1] takes the values d_0 + lambda^2 d_1
      for (uint64_t code = 1; O.size() >= 2 && !other && code < F.q; code++) {
        ModVector x = axpy(O[0], FqDecode(code, F), O[1]);
        FqElt dx = B(x, x);
        if (!EIsZero(dx, F) && FqQuadraticCharacter(dx, F) != cls0) {
          l_v.push_back(x);
          other = true;
        }
      }
    }
    // an isotropic vector in the plane of O[0], O[1] (or the space of O[0],
    // O[1], O[2] at a ramified P)
    if (!iso && O.size() >= 2) {
      FqElt c = ENeg(EMul(dO[0], EInv(dO[1], F), F), F);
      if (ramified) {
        // d_0 + lambda^2 d_1 = 0
        std::optional<FqElt> r = FqSqrt(c, F);
        if (r) {
          ModVector x = axpy(O[0], *r, O[1]);
          if (EIsZero(B(x, x), F)) {
            iso = x;
          }
        }
        // d_0 + lambda^2 d_1 + mu^2 d_2 = 0
        for (uint64_t code = 0; !iso && O.size() >= 3 && code < F.q; code++) {
          ModVector x = axpy(O[0], FqDecode(code, F), O[1]);
          FqElt e = ENeg(EMul(B(x, x), EInv(dO[2], F), F), F);
          std::optional<FqElt> mu = FqSqrt(e, F);
          if (mu) {
            ModVector y = axpy(x, *mu, O[2]);
            if (EIsZero(B(y, y), F)) {
              iso = y;
            }
          }
        }
      } else {
        // N(lambda) = c, with lambda = mu r: N(mu) N(r) = N(mu) r^2 for r in
        // the residue field of K_0, the square roots of c / N(mu) when they
        // are there (for half of the mu)
        for (uint64_t code = 1; !iso && code < F.q; code++) {
          FqElt mu = FqDecode(code, F);
          ModVector mo = axpy(ModVector(mW, 0), mu, O[1]);
          FqElt n_mu = EMul(B(mo, mo), EInv(dO[1], F), F);
          std::optional<FqElt> r = FqSqrt(EMul(c, EInv(n_mu, F), F), F);
          if (r) {
            ModVector x = axpy(O[0], EMul(mu, *r, F), O[1]);
            if (EIsZero(B(x, x), F)) {
              iso = x;
            }
          }
        }
      }
    }
    if (iso) {
      l_v.insert(l_v.begin(), *iso);
    }
    // the forms x -> B_t(x, v) on L / P L
    HermScaledResidue<T, Tint> resL = MakeHermScaledResidue(L, l_prime, i_P, t);
    // W is integral: a sublattice of L
    MyMatrix<Tint> W_int = UniversalMatrixConversion<Tint, T>(W);
    for (auto const &x : l_v) {
      MyVector<Tint> vL = W_int.transpose() * vec_of(x);
      ModVector c(ls.m);
      for (int j = 0; j < ls.m; j++) {
        c[j] = resL(l_w[j], vL);
      }
      size_t i0 = 0;
      while (i0 < c.size() && c[i0] == 0) {
        i0++;
      }
      if (i0 == c.size()) {
        continue;
      }
      uint64_t inv = EInv(c[i0], C);
      for (auto &y : c) {
        y = EMul(y, inv, C);
      }
      if (seen.insert(c).second) {
        res.push_back(c);
      }
    }
  }
  return res;
}

/*
  The seed of the genus of the symbol: the realified ring of the space and
  the basis of the lattice in it.
 */
template <typename T, typename Tint> struct HermSeed {
  RealifiedRing<T, Tint> ring;
  // the form of the space, h = sum_k theta^k h[k]
  std::vector<MyMatrix<T>> h;
  MyMatrix<T> basis;
};

/*
  Whether the local symbols a and b at the prime of K_0 under l_prime[j]
  are those of isometric lattices: for a quadratic lattice (the prime of
  type Trivial) == at an odd prime and QuadDyadicSymbolEquivalent at a
  dyadic one, otherwise HermLocalSymbolEquivalent.
 */
template <typename T, typename Tint>
bool OrderLocalSymbolEquivalent(NumberFieldOrder<T, Tint> const &ord,
                                std::vector<PrimeIdeal<Tint>> const &l_prime,
                                size_t j, LocalSymbol const &a,
                                LocalSymbol const &b) {
  PrimeIdeal<Tint> const &P = l_prime[j];
  if (P.type == PrimeIdealType::Trivial) {
    if (P.ell != 2) {
      return a == b;
    }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SEED
    if (!a.qdyadic || !b.qdyadic) {
      std::cerr << "HERMSEED: a dyadic quadratic symbol without its dyadic "
                   "invariants\n";
      throw TerminalException{1};
    }
#endif
    return QuadDyadicSymbolEquivalent(a, b);
  }
  bool ramified = P.type == PrimeIdealType::Ramified;
  bool dyadic = ramified && P.ell == 2;
  int diff_val = dyadic ? HermDifferentVal(ord, l_prime, j) : 0;
  return HermLocalSymbolEquivalent(a, b, ramified, dyadic, diff_val);
}

/*
  The lattice of the space h (h = sum_k theta^k h[k] on E^m, of rank m)
  with the local symbols target at the primes of K_0 of its keys and
  unimodular at the others: steps 2 to 4 above, from the lattice O_E^m of
  the space. For a quadratic lattice over K (the identity involution,
  the primes of type Trivial) the same steps apply: the norm integral
  lattices are those with h(x, x) in O_K, M + P^{-1} x is one when h(x, M)
  is in P^{1 - e}, e = v_P(2), and h(x, x) in P^2; two symbols are
  compared by == at an odd prime and by QuadDyadicSymbolEquivalent at a
  dyadic one. The maximal lattices for the norm O_K are locally isometric
  (O'Meara 91:2), which makes the descent complete. Nothing when the
  descent does not reach a symbol of target: it is not that of an integral
  lattice of the space (a symbol of the input that is not one of a genus).
 */
template <typename T, typename Tint>
std::optional<HermSeed<T, Tint>>
OrderSeedFromSpace(NumberFieldOrder<T, Tint> const &ord,
                   HermPrimeCache<T, Tint> &cache, int m,
                   std::vector<MyMatrix<T>> const &h,
                   std::map<HermK0Ref<Tint>, LocalSymbol> target,
                   [[maybe_unused]] std::ostream &os) {
  HermSeed<T, Tint> seed;
  seed.ring = NumberFieldOrderRealifiedRing<T, Tint>(ord, m, h);
  seed.h = h;
  int n = seed.ring.n();
  seed.basis = IdentityMat<T>(n);
  auto lattice_of = [&](MyMatrix<T> const &A) -> OrderLattice<T, Tint> {
    return OrderLatticeOfBasis(ord, seed.ring, A);
  };
  // the trace form of the ambient space
  MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(seed.ring.B);
  // the primes to treat: those of the symbol and those above 2 det
  std::set<Tint> l_ell_all;
  for (Tint const &p : PrimeDivisors(DeterminantMat(seed.ring.B))) {
    l_ell_all.insert(p);
  }
  l_ell_all.insert(Tint(2));
  for (auto const &kv : target) {
    l_ell_all.insert(kv.first.ell);
  }
  LocalSymbol unimod;
  unimod.blocks.push_back({0, m, 1});
  // The primes where the lattice of the space (O_E^m, diag(1, ..., 1, a))
  // has the symbol already: nothing to do there (the steps 2 and 3 change
  // the lattice only at the primes above ell). This is every prime for
  // the genus of O_E^m.
  auto has_target_at = [&](Tint const &ell) -> bool {
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell);
    OrderLattice<T, Tint> L = lattice_of(seed.basis);
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (HermK0Representative(l_prime, j) != j) {
        continue;
      }
      HermK0Ref<Tint> ref{ell, j};
      LocalSymbol tgt = target.count(ref) ? target[ref] : unimod;
      bool dyadic =
          l_prime[j].type == PrimeIdealType::Ramified && ell == 2;
      if (dyadic && tgt.norms.empty()) {
        return false;
      }
      LocalSymbol sym = LocalSymbolOfOrderLattice(L, l_prime, j);
      if (!OrderLocalSymbolEquivalent(ord, l_prime, j, sym, tgt)) {
        return false;
      }
    }
    return true;
  };
  std::set<Tint> l_ell_done;
  for (Tint const &ell : l_ell_all) {
    if (has_target_at(ell)) {
      l_ell_done.insert(ell);
    }
  }
#ifdef DEBUG_HERMITIAN_GENUS_SEED
  os << "HERMSEED: " << l_ell_done.size() << " of the " << l_ell_all.size()
     << " primes have the symbol already\n";
#endif
  // 2. a maximal lattice, at the primes of E above them
  for (Tint const &ell : l_ell_all) {
    if (l_ell_done.count(ell)) {
      continue;
    }
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell);
    for (size_t j = 0; j < l_prime.size(); j++) {
      MyMatrix<T> P_inv = PrimeIdealInverse(ord, l_prime[j]);
      PrimeIdeal<Tint> const &P = l_prime[j];
      // L + P^{-1} x is norm integral only if its trace terms Tr h(y,
      // P^{-1} x), y in L, are integral, that is h(x, L) in P D^{-1}, D the
      // different of E / K_0: v_P(h(x, L)) >= t = 1 - v_P(D), for P =
      // conj(P). With s the scale of L at P (s >= t - 1 as L is norm
      // integral), when s = t - 1 that is the linear condition that x mod P
      // is in the radical of the residue form res_P(pi^{-s} h(x, w)): only
      // the lines of the radical are tried, instead of all the lines of
      // L / P L. Otherwise (s >= t) every line is tried. At a split P the
      // condition is h(x, L) in P as well (D = 1, t = 1), it is sufficient
      // too, and so one line of the radical is enough. Listing the q + 1
      // lines or more, q the norm of P, is not possible for a large P.
      // For a quadratic lattice (P of type Trivial) the lattices are of
      // integral scale (OrderSeedIsIntegral), so t = 1.
      int t_min = 1;
      if (P.type == PrimeIdealType::Ramified) {
        t_min = 1 - ((ell == 2) ? HermDifferentVal(ord, l_prime, j) : 1);
      }
      bool progress = true;
      while (progress) {
        progress = false;
        OrderLattice<T, Tint> L = lattice_of(seed.basis);
        OrderLineSpace ls = OrderLineSpaceOf(L, l_prime[j]);
        std::optional<std::vector<ModVector>> l_radical;
        bool split = P.type == PrimeIdealType::Split;
        {
          int sc = VALUATION_OF_ZERO;
          for (int k = 0; k < n; k++) {
            MyVector<Tint> ek = ZeroVector<Tint>(n);
            ek(k) = 1;
            // h(e_l, e_k) is the conjugate, of the same valuation at P when
            // P = conj(P)
            for (int l = split ? 0 : k; l < n; l++) {
              MyVector<Tint> el = ZeroVector<Tint>(n);
              el(l) = 1;
              sc = std::min(sc, PrimeIdealVal(ord, P, L.form(ek, el)));
            }
          }
          if (sc == t_min - 1) {
            std::vector<std::vector<uint64_t>> R =
                HermResidueFormMatrix(L, l_prime, j, ls, sc, split);
            size_t max_lines =
                split ? size_t(1) : std::numeric_limits<size_t>::max();
            l_radical = HermFqSpanLines(ls.F, HermFqLeftKernel(ls.F, R),
                                        max_lines);
          }
        }
        size_t n_cand =
            l_radical ? l_radical->size()
                      : NumberProjectiveLinesCapped(
                            ls.m, ls.F.q, std::numeric_limits<size_t>::max());
#ifdef DEBUG_HERMITIAN_GENUS_SEED
        os << "HERMSEED: the maximal lattice at " << P.name << ", " << n_cand
           << " candidate lines\n";
#endif
        for (size_t u = 0; u < n_cand && !progress; u++) {
          size_t idx = u;
          if (l_radical) {
            // the vector normalized (first nonzero coordinate 1)
            ModVector a = (*l_radical)[u];
            size_t i0 = 0;
            while (a[i0] == 0) {
              i0++;
            }
            FiniteFieldCodes C = MakeFiniteFieldCodes(ls.F);
            uint64_t inv = EInv(a[i0], C);
            for (auto &x : a) {
              x = EMul(x, inv, C);
            }
            idx = IndexOfProjectiveLine(a, ls.F.q);
          }
          MyVector<Tint> x = HermLiftResidues<Tint>(ls.line_vector(idx));
          MyMatrix<T> Bn = HermAddIdealTimes(L, P_inv, x);
          MyMatrix<T> A = Bn * seed.basis;
          // the norm integral lattices have an integral trace form
          MyMatrix<T> G_A = A * B_T * A.transpose();
          if (!IsIntegralMatrix(G_A)) {
            continue;
          }
          if (OrderSeedIsIntegral(lattice_of(A))) {
            seed.basis = A;
            progress = true;
          }
        }
      }
    }
  }
  // 3. the descent, prime of K_0 by prime of K_0
  for (Tint const &ell : l_ell_all) {
    if (l_ell_done.count(ell)) {
      continue;
    }
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell);
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (HermK0Representative(l_prime, j) != j) {
        continue;
      }
      HermK0Ref<Tint> ref{ell, j};
      bool dyadic =
          l_prime[j].type == PrimeIdealType::Ramified && ell == 2;
      LocalSymbol tgt = target.count(ref) ? target[ref] : unimod;
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SEED
      // the symbols parsed are checked by HermDyadicNormsError
      if (dyadic && tgt.norms.empty()) {
        std::cerr << "HERMSEED: the symbol at the dyadic ramified prime "
                  << ell << " needs the norm valuations\n";
        throw TerminalException{1};
      }
#endif
      int vol_tgt = HermLocalSymbolVolume(tgt);
      std::vector<size_t> l_side{j};
      if (l_prime[j].type == PrimeIdealType::Split) {
        l_side.push_back(l_prime[j].conj_index);
      }
      LocalSymbol sym0 = LocalSymbolOfOrderLattice(lattice_of(seed.basis), l_prime, j);
#ifdef DEBUG_HERMITIAN_GENUS_SEED
      os << "HERMSEED: at " << ell << " the maximal lattice has "
         << LocalSymbolString(sym0) << " (volume "
         << HermLocalSymbolVolume(sym0) << "), the target "
         << LocalSymbolString(tgt) << " (volume " << vol_tgt << ")\n";
#endif
      if (OrderLocalSymbolEquivalent(ord, l_prime, j, sym0, tgt)) {
        continue;
      }
      // Two passes of the search: first with the hyperplanes built per
      // Jordan block only (HermBlockHyperplanes, at a prime conj(P) = P
      // that is not dyadic, nor over 2 for a quadratic lattice), which are
      // few; then, if the symbol is not reached, with those of the span of
      // the form and with lines (all of them, or a random sample).
      bool quad_dyadic =
          l_prime[j].type == PrimeIdealType::Trivial && ell == 2;
      bool built = l_prime[j].type != PrimeIdealType::Split && !dyadic &&
                   !quad_dyadic;
      // At a dyadic prime of a quadratic lattice the walk goes below the
      // volume of the target, by sublattices of index P (the volume grows
      // by 2) down to 2 e below, and back up by overlattices (see below).
      int vol_slack = quad_dyadic ? 2 * l_prime[j].e : 0;
      std::optional<MyMatrix<T>> found;
      std::mt19937_64 engine(HERM_SEED_RANDOM_SEED);
      for (int pass = built ? 0 : 1; pass < 2 && !found; pass++) {
        // The lattices to visit, by (distance, order of arrival): FIFO,
        // except at a dyadic prime of a quadratic lattice, where the walk
        // by neighbors goes on from the lattices nearest to the volume of
        // the target first (the distance is the difference of volumes)
        struct QueueKey {
          int dist;
          size_t arrival;
          auto operator<=>(QueueKey const &) const = default;
        };
        std::map<QueueKey, MyMatrix<T>> queue;
        size_t n_arrived = 0;
        auto push = [&](LocalSymbol const &sym, MyMatrix<T> const &B) {
          int dist =
              quad_dyadic ? std::abs(HermLocalSymbolVolume(sym) - vol_tgt) : 0;
          queue.emplace(QueueKey{dist, n_arrived++}, B);
        };
        push(sym0, seed.basis);
        std::set<std::string> seen{LocalSymbolString(sym0)};
        while (!queue.empty() && !found) {
          MyMatrix<T> A = queue.begin()->second;
          queue.erase(queue.begin());
          OrderLattice<T, Tint> L = lattice_of(A);
          for (size_t side : l_side) {
            if (found) {
              break;
            }
            OrderLineSpace ls = OrderLineSpaceOf(L, l_prime[side]);
            size_t n_line = NumberProjectiveLinesCapped(
                ls.m, ls.F.q, HERM_SEED_MAX_LINES + 1);
            size_t n_try =
                (pass == 0) ? 0 : std::min(n_line, HERM_SEED_MAX_LINES);
            LocalSymbol sym_L = LocalSymbolOfOrderLattice(L, l_prime, j);
            std::vector<ModVector> l_form;
            if (built) {
              l_form = HermBlockHyperplanes(L, A, lattice_of, l_prime, side, ls,
                                            sym_L);
            }
            if (pass == 1) {
              // at a split prime there are no isotropic hyperplanes to look
              // for: over a large field a part of those of the span is enough
              bool split = l_prime[side].type == PrimeIdealType::Split;
              size_t max_forms = (split && ls.F.q > HERM_SEED_LARGE_FIELD)
                                     ? HERM_SEED_MAX_FORMS_SPLIT
                                     : HERM_SEED_MAX_FORMS;
              std::vector<ModVector> l_form_span = HermFormHyperplanes(
                  L, l_prime, side, ls, sym_L.blocks[0].scale, max_forms);
              l_form.insert(l_form.end(), l_form_span.begin(), l_form_span.end());
            }
            size_t n_form = l_form.size();
            for (size_t t = 0; t < n_form + n_try && !found; t++) {
              ModVector c;
              if (t < n_form) {
                c = l_form[t];
              } else if (n_line <= HERM_SEED_MAX_LINES) {
                c = ProjectiveLineOfIndex(ls.m, ls.F.q, t - n_form);
              } else {
                // a random non-zero vector: the lines are too many to count
                c.assign(ls.m, 0);
                while (std::all_of(c.begin(), c.end(),
                                   [](uint64_t x) { return x == 0; })) {
                  for (auto &x : c) {
                    x = random_index(engine, ls.F.q);
                  }
                }
              }
              MyMatrix<T> A_sub = HermHyperplaneSublattice(L, ls, c) * A;
              LocalSymbol sym =
                  LocalSymbolOfOrderLattice(lattice_of(A_sub), l_prime, j);
              if (HermLocalSymbolVolume(sym) > vol_tgt + vol_slack) {
                continue;
              }
              if (OrderLocalSymbolEquivalent(ord, l_prime, j, sym, tgt)) {
                found = A_sub;
                break;
              }
              std::string key = LocalSymbolString(sym);
              if (seen.insert(key).second) {
#ifdef DEBUG_HERMITIAN_GENUS_SEED
                os << "HERMSEED: at " << ell << " pass " << pass << " reached "
                   << key << " (volume " << HermLocalSymbolVolume(sym)
                   << ") at the candidate " << t + 1 << " (" << n_form
                   << " from the form, then " << n_try << " lines)\n";
#endif
                push(sym, A_sub);
              }
            }
            // At a dyadic prime of a quadratic lattice the descent alone
            // does not reach every symbol: an even unimodular lattice (H
            // over Z_2) is not a sublattice of the odd one of its space. So
            // the overlattices L + P^{-1} x of integral scale are tried too,
            // the walk being a walk by neighbors (sublattice then
            // overlattice).
            if (quad_dyadic && pass == 1 && !found) {
              MyMatrix<T> P_inv = PrimeIdealInverse(ord, l_prime[j]);
              for (size_t t = 0; t < n_try && !found; t++) {
                MyVector<Tint> x = HermLiftResidues<Tint>(ls.line_vector(t));
                MyMatrix<T> A_sup = HermAddIdealTimes(L, P_inv, x) * A;
                MyMatrix<T> G_sup = A_sup * B_T * A_sup.transpose();
                if (!IsIntegralMatrix(G_sup) ||
                    !OrderSeedIsIntegral(lattice_of(A_sup))) {
                  continue;
                }
                LocalSymbol sym =
                    LocalSymbolOfOrderLattice(lattice_of(A_sup), l_prime, j);
                if (OrderLocalSymbolEquivalent(ord, l_prime, j, sym, tgt)) {
                  found = A_sup;
                  break;
                }
                if (seen.insert(LocalSymbolString(sym)).second) {
                  push(sym, A_sup);
                }
              }
            }
          }
        }
      }
      if (!found) {
        // the symbol is not that of an integral lattice of the space
#ifdef DEBUG_HERMITIAN_GENUS_SEED
        os << "HERMSEED: no sublattice with the local symbol "
           << LocalSymbolString(tgt) << " at " << ell << "\n";
#endif
        return {};
      }
      seed.basis = *found;
    }
  }
  // 4. the check
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SEED
  OrderLattice<T, Tint> L = lattice_of(seed.basis);
  for (Tint const &ell : l_ell_all) {
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell);
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (HermK0Representative(l_prime, j) != j) {
        continue;
      }
      HermK0Ref<Tint> ref{ell, j};
      LocalSymbol tgt = target.count(ref) ? target[ref] : unimod;
      LocalSymbol sym = LocalSymbolOfOrderLattice(L, l_prime, j);
      if (!OrderLocalSymbolEquivalent(ord, l_prime, j, sym, tgt)) {
        std::cerr << "HERMSEED: the seed has the symbol "
                  << LocalSymbolString(sym) << " at " << ell
                  << " instead of " << LocalSymbolString(tgt) << "\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  return seed;
}

/*
  The reason why the symbol of str lacks a dyadic prime of K_0 ramified in
  E or the norm valuations of its blocks, which HermLocalSymbolEquivalent
  needs there; empty when it does not.
 */
template <typename T, typename Tint>
std::optional<std::string>
HermDyadicNormsError(HermPrimeCache<T, Tint> &cache,
                     std::map<HermK0Ref<Tint>, LocalSymbol> const &target,
                     std::string const &str) {
  Tint two(2);
  std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(two);
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (HermK0Representative(l_prime, j) != j ||
        l_prime[j].type != PrimeIdealType::Ramified) {
      continue;
    }
    auto iter = target.find(HermK0Ref<Tint>{two, j});
    if (iter == target.end() || iter->second.norms.empty()) {
      return "the symbol " + str + " must give the dyadic ramified prime " +
             l_prime[j].name + " with the norm valuations (s,r,+,n) of its "
             "blocks";
    }
  }
  return {};
}

/*
  A genus symbol by prime of K_0 (the primes absent being unimodular): its
  rank m, its local symbols, and the non-split primes where its
  determinant is not a norm.
 */
template <typename Tint> struct HermSymbolTarget {
  int m;
  std::map<HermK0Ref<Tint>, LocalSymbol> target;
  std::set<HermK0Ref<Tint>> non_norm;
};

/*
  The symbol str (ParseHermSymbol) by prime of K_0, or nothing with the
  reason in error (an input to report): str cannot be parsed, a prime is
  not resolved (HermResolvePrime), a local symbol is not of rank m, a prime
  is given twice, or a dyadic ramified prime lacks its norm valuations
  (HermDyadicNormsError).
 */
template <typename T, typename Tint>
std::optional<HermSymbolTarget<Tint>>
HermSymbolTargetOf(HermPrimeCache<T, Tint> &cache, std::string const &str,
                   std::string &error) {
  std::optional<HermSymbolInput<T, Tint>> opt_input =
      ParseHermSymbol<T, Tint>(str, error);
  if (!opt_input) {
    return {};
  }
  HermSymbolInput<T, Tint> const &input = *opt_input;
  HermSymbolTarget<Tint> res;
  res.m = input.m;
  for (size_t i = 0; i < input.l_ell.size(); i++) {
    std::optional<HermK0Ref<Tint>> opt_ref =
        HermResolvePrime(cache, input.l_ell[i], input.l_elt[i], error);
    if (!opt_ref) {
      return {};
    }
    HermK0Ref<Tint> ref = *opt_ref;
    PrimeIdeal<Tint> const &P = cache.at(ref.ell)[ref.i_P];
    int rk = 0;
    for (auto const &b : input.l_sym[i].blocks) {
      rk += b.rank;
    }
    if (rk != res.m) {
      error = "the local symbol at " + P.name + " of the symbol " + str +
              " is not of rank " + std::to_string(res.m);
      return {};
    }
    if (res.target.count(ref)) {
      error = "the symbol " + str + " gives the prime " + P.name + " twice";
      return {};
    }
    res.target[ref] = input.l_sym[i];
    if (input.l_sym[i].det() == -1 && P.type != PrimeIdealType::Split) {
      res.non_norm.insert(ref);
    }
  }
  std::optional<std::string> err_dyadic =
      HermDyadicNormsError(cache, res.target, str);
  if (err_dyadic) {
    error = *err_dyadic;
    return {};
  }
  return res;
}

/*
  The reason why there is no positive definite lattice of the symbol sym:
  its determinant is not a norm at an odd number of primes (the product
  formula, the real places being definite); empty when the number is even.
 */
template <typename Tint>
std::optional<std::string>
HermSymbolDefiniteError(HermSymbolTarget<Tint> const &sym) {
  if (sym.non_norm.size() % 2 != 0) {
    return std::string("the determinant is not a norm at an odd number of "
                       "primes, there is no such positive definite lattice");
  }
  return {};
}

/*
  The seed of the genus of the symbol str (HermSymbolTargetOf), or nothing
  with the reason in error (an input to report): the symbol is not valid,
  it is not that of a positive definite genus (HermSymbolDefiniteError),
  or the descent finds no lattice of it (OrderSeedFromSpace), its local
  symbols not being those of a lattice.
 */
template <typename T, typename Tint>
std::optional<HermSeed<T, Tint>>
HermSeedFromSymbol(NumberFieldOrder<T, Tint> const &ord,
                   std::string const &str, std::string &error,
                   std::ostream &os) {
  int d = ord.deg;
  HermPrimeCache<T, Tint> cache(ord);
  // the symbol, by prime of K_0
  std::optional<HermSymbolTarget<Tint>> opt_sym =
      HermSymbolTargetOf(cache, str, error);
  if (!opt_sym) {
    return {};
  }
  std::optional<std::string> err_definite = HermSymbolDefiniteError(*opt_sym);
  if (err_definite) {
    error = *err_definite;
    return {};
  }
  int m = opt_sym->m;
  std::map<HermK0Ref<Tint>, LocalSymbol> const &target = opt_sym->target;
  std::set<HermK0Ref<Tint>> const &non_norm = opt_sym->non_norm;
  // 1. the space diag(1, ..., 1, a)
  MyMatrix<Tint> Cm = ord.conj - IdentityMat<Tint>(d);
  MyMatrix<Tint> B0 = NullspaceIntMat(Cm);
  MyMatrix<Tint> Q = ord.trace_norm_form();
  MyMatrix<T> Q0 = UniversalMatrixConversion<T, Tint>(MyMatrix<Tint>(B0 * Q * B0.transpose()));
  // the primes where the norm class of a is tested: those of N(a), of the
  // discriminant (the ramified ones) and of the symbol
  std::set<Tint> l_ell_fixed;
  for (Tint const &p : PrimeDivisors(T_abs(DeterminantMat(Q)))) {
    l_ell_fixed.insert(p);
  }
  for (auto const &ref : non_norm) {
    l_ell_fixed.insert(ref.ell);
  }
  std::optional<MyVector<Tint>> opt_a;
  if (non_norm.empty()) {
    // a = 1, a norm everywhere: the space of O_E^m, whose lattice O_E^m
    // then has the symbol already at most primes
    MyVector<Tint> one = ZeroVector<Tint>(d);
    one(0) = 1;
    opt_a = one;
  }
  CVPSolver<T, Tint> solver(Q0, os);
  // such an a exists (Landherr, the number of the non_norm primes being
  // even): the bound is a safety net
  for (int bound = 4 * d; !opt_a; bound *= 2) {
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SEED
    if (bound >= HERM_SEED_MAX_SPACE_BOUND) {
      std::cerr << "HERMSEED: no element a for the space found\n";
      throw TerminalException{1};
    }
#endif
    // stops at the first element found
    auto f_try = [&](MyVector<Tint> const &v,
                     [[maybe_unused]] T const &norm) -> bool {
      for (int sgn : {1, -1}) {
        if (opt_a) {
          break;
        }
        MyVector<Tint> a =
            UniversalScalarConversion<Tint, int>(sgn) * (B0.transpose() * v);
        // totally positive: Tr(a y^2) > 0 on K_0
        MyMatrix<Tint> Ta = B0 * ord.mult_matrix(a) * Q * B0.transpose();
        // Q(b_i, b_j) = Tr(b_i conj(b_j)) = Tr(b_i b_j) on K_0, so Ta is the
        // form Tr(a y z)
        if (!IsPositiveDefinite(UniversalMatrixConversion<T, Tint>(Ta), os)) {
          continue;
        }
        Tint nrm = DeterminantMat(ord.mult_matrix(a));
        std::set<Tint> l_ell = l_ell_fixed;
        for (Tint const &p : PrimeDivisors(nrm)) {
          l_ell.insert(p);
        }
        std::set<HermK0Ref<Tint>> found;
        MyVector<T> a_T = UniversalVectorConversion<T, Tint>(a);
        for (Tint const &ell : l_ell) {
          std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell);
          for (size_t j = 0; j < l_prime.size(); j++) {
            if (HermK0Representative(l_prime, j) != j) {
              continue;
            }
            if (HermLocalNormClass(ord, l_prime, j, a_T) == -1) {
              found.insert({ell, j});
            }
          }
        }
        if (found == non_norm) {
          opt_a = a;
        }
      }
      return !opt_a;
    };
    solver.at_most_norm_vectors_f(UniversalScalarConversion<T, int>(bound),
                                  f_try);
  }
  std::vector<MyMatrix<T>> h(d, ZeroMatrix<T>(m, m));
  for (int i = 0; i < m - 1; i++) {
    h[0](i, i) = 1;
  }
  MyVector<T> a_th =
      ord.basis_theta.transpose() * UniversalVectorConversion<T, Tint>(*opt_a);
  for (int k = 0; k < d; k++) {
    h[k](m - 1, m - 1) = a_th(k);
  }
#ifdef DEBUG_HERMITIAN_GENUS_SEED
  os << "HERMSEED: the space diag(1, ..., 1, a), a = " << StringVector(a_th)
     << "\n";
#endif
  std::optional<HermSeed<T, Tint>> opt_seed =
      OrderSeedFromSpace<T, Tint>(ord, cache, m, h, target, os);
  if (!opt_seed) {
    error = "the descent finds no lattice of the symbol " + str +
            ": its local symbols are not those of an integral lattice";
  }
  return opt_seed;
}

// Whether L and L2 have the same local symbols at the primes l_prime above
// ell (one per prime of K_0), as a neighbor at a prime above ell must.
template <typename T, typename Tint>
bool HermSameLocalSymbolsAbove(OrderLattice<T, Tint> const &L,
                               OrderLattice<T, Tint> const &L2,
                               std::vector<PrimeIdeal<Tint>> const &l_prime) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  for (size_t jp = 0; jp < l_prime.size(); jp++) {
    if (HermK0Representative(l_prime, jp) != jp) {
      continue;
    }
    if (!OrderLocalSymbolEquivalent(ord, l_prime, jp,
                                    LocalSymbolOfOrderLattice(L2, l_prime, jp),
                                    LocalSymbolOfOrderLattice(L, l_prime, jp))) {
      return false;
    }
  }
  return true;
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENUSSEED_H_
// clang-format on
