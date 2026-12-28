// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALDENSITYBADPRIMES_H_
#define SRC_GENERA_LOCALDENSITYBADPRIMES_H_

// clang-format off
#include "CheckedArithmetic.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "LocalDensityOddPrime.h"
#include "SymmetricOrbitCounting.h"
#include "hash_functions.h"
#include <algorithm>
#include <compare>
#include <cstdint>
#include <functional>
#include <map>
#include <unordered_map>
#include <optional>
#include <set>
#include <vector>
// clang-format on

// The value of a character, or a small signed key standing for one (a
// Legendre symbol, a unit residue modulo 8).
using T_character = int64_t;

#ifdef SANITY_CHECK
# define SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES
#endif

// SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES_EXTENSIVE (not switched on by
// SANITY_CHECK): every value of the reduction formula is compared with the
// counting method whenever the latter fits its budget.

/*
  Local densities at a prime where T is not unimodular.

  RankOneDensity computes alpha_p(a, T) = lim_k p^{-k(n-1)} N_k(a),
  N_k(a) = #{x in (Z/p^k)^n : Q(x) = a mod p^k},  Q(x) = x^t T x / 2,
  exactly, by counting. The counting is cheap because N_k depends on a only
  through its class under multiplication by unit squares (x -> u x is a
  bijection), and there are few such classes modulo p^k: 0, and p^v u with
  u up to squares -- its Legendre symbol for odd p, u mod 8 (or mod 4, 2
  when p^{k-v} is small) for p = 2. The distribution of Q is the
  convolution of the distributions of the Jordan blocks of T, and a
  convolution of class functions only needs the number of ways a fixed
  element of a class is the sum of an element of a second class and one of
  a third, counted once per (p, k). The level k is raised until two
  consecutive levels give the same density, so the stabilization is checked
  rather than assumed.

  UnitChainDensity computes alpha_p(S, T) at an odd prime by splitting off
  the unit diagonal entries of S one at a time: a vector of T whose norm is
  a p-adic unit splits off, and by Witt cancellation its orthogonal
  complement is determined -- the unimodular Jordan component loses one
  dimension and its determinant is divided by the norm. Hence
      alpha_p(s_1 + ... + s_m, T) = alpha_p(s_1, T) alpha_p(s_2 + ..., T'),
  exact as long as every entry but the last is a unit. This is the method
  of the Sage prototype (density_oddbad.py), which reproduced 54 of 54
  extracted values and every reference value it accepted; it refuses S
  with two or more non-unit entries at p rather than guess.

  References:
  - C. L. Siegel, Über die analytische Theorie der quadratischen Formen, Ann. of
    Math. (2) 36 (1935), 527-606. (the local densities)
  - H. Katsurada, An explicit formula for Siegel series, Amer. J. Math. 121
    (1999), 415-452. (the Siegel series)
 */

//
// Class functions on Z / p^k under unit squares
//

struct ResidueClasses {
  T_small_prime p;
  int k;
  T_residue modulus;
  // class index of every residue, and the size of each class
  std::vector<int> class_of;
  std::vector<int64_t> size;
  // a representative of each class
  std::vector<T_residue> rep;
  // structure constants: n_sum[A][B][C] = #{(c1, c2) in A x B :
  // c1 + c2 = rep[C]}
  std::vector<std::vector<std::vector<int64_t>>> n_sum;
  int n_class() const {
    return UniversalScalarConversion<int, size_t>(size.size());
  }
};

// The class of a residue modulo p^k: its valuation v and the key of its
// unit part.
struct ResidueClassId {
  int val;
  T_character unit_key;
  bool operator==(ResidueClassId const &) const = default;
};

struct ResidueClassIdHash {
  size_t operator()(ResidueClassId const &x) const {
    size_t seed = 0;
    hash_utils::hash_combine(seed, std::hash<int>()(x.val));
    hash_utils::hash_combine(seed, std::hash<T_character>()(x.unit_key));
    return seed;
  }
};

// The class key of a residue c modulo p^k: (v, unit key), v = k for c = 0.
inline ResidueClassId ResidueClassKey(T_residue c, T_small_prime p, int k,
                                      T_residue modulus) {
  c %= modulus;
  if (c == 0) {
    return {k, 0};
  }
  int v = RemovePrimePower(c, p);
  if (p != 2) {
    return {v, ResKronecker(c, p)};
  }
  T_residue rem = CheckedPow<T_residue>(2, k - v);
  T_residue mod_u = std::min<T_residue>(8, rem);
  return {v, UniversalScalarConversion<T_character, T_residue>(c % mod_u)};
}

inline ResidueClasses BuildResidueClasses(T_small_prime p, int k) {
  ResidueClasses rc;
  rc.p = p;
  rc.k = k;
  rc.modulus = CheckedPow<T_residue>(p, k);
  std::unordered_map<ResidueClassId, int, ResidueClassIdHash> index;
  rc.class_of.resize(rc.modulus);
  for (T_residue c = 0; c < rc.modulus; c++) {
    auto key = ResidueClassKey(c, p, k, rc.modulus);
    auto iter = index.find(key);
    int idx;
    if (iter == index.end()) {
      idx = UniversalScalarConversion<int, size_t>(rc.size.size());
      index[key] = idx;
      rc.size.push_back(0);
      rc.rep.push_back(c);
    } else {
      idx = iter->second;
    }
    rc.class_of[c] = idx;
    rc.size[idx]++;
  }
  int nc = rc.n_class();
  rc.n_sum.assign(nc, std::vector<std::vector<int64_t>>(
                          nc, std::vector<int64_t>(nc, 0)));
  for (int C = 0; C < nc; C++) {
    T_residue c0 = rc.rep[C];
    for (T_residue c1 = 0; c1 < rc.modulus; c1++) {
      T_residue c2 = ESub(c0, c1, ResidueRing{rc.modulus});
      rc.n_sum[rc.class_of[c1]][rc.class_of[c2]][C]++;
    }
  }
  return rc;
}

/*
  The caches of the bad-prime densities. In a sweep over the root lattices
  S for a fixed genus, the same residue classes, block distributions and
  rank one densities come back again and again: T is fixed, and the
  targets take few p-adic classes.
 */
/*
  The keys of the caches: the values are looked up, never visited in an
  order, so the maps are hash tables.
 */
// A p-adic class (valuation, unit) as a key.
template <typename Tint> struct PadicClassKey {
  int val;
  Tint unit;
  bool operator==(PadicClassKey const &) const = default;
};

template <typename Tint> struct DensityCountingKey {
  Tint p;
  // the p-adic classes (valuation, unit) of Sigma and of the diagonal
  std::vector<PadicClassKey<Tint>> sigma;
  std::vector<PadicClassKey<Tint>> cdiag;
  bool operator==(DensityCountingKey const &) const = default;
};

struct ResidueClassesKey {
  T_small_prime p;
  int k;
  bool operator==(ResidueClassesKey const &) const = default;
};

template <typename Tint> struct BlockDistributionKey {
  T_small_prime p;
  int k;
  int e;
  int kind;
  Tint unit;
  bool operator==(BlockDistributionKey const &) const = default;
};

template <typename Tint> struct RankOneDensityKey {
  SiegelJordanBlocks<Tint> blocks;
  int val;
  Tint unit;
  bool operator==(RankOneDensityKey const &) const = default;
};

struct DensityKeyHash {
  template <typename X> static void add(size_t &seed, X const &x) {
    hash_utils::hash_combine(seed, std::hash<X>()(x));
  }
  template <typename Tint>
  static void add_classes(size_t &seed,
                          std::vector<PadicClassKey<Tint>> const &v) {
    add(seed, v.size());
    for (auto const &c : v) {
      add(seed, c.val);
      add(seed, c.unit);
    }
  }
  template <typename Tint>
  size_t operator()(DensityCountingKey<Tint> const &key) const {
    size_t seed = 0;
    add(seed, key.p);
    add_classes(seed, key.sigma);
    add_classes(seed, key.cdiag);
    return seed;
  }
  size_t operator()(ResidueClassesKey const &key) const {
    size_t seed = 0;
    add(seed, key.p);
    add(seed, key.k);
    return seed;
  }
  template <typename Tint>
  size_t operator()(BlockDistributionKey<Tint> const &key) const {
    size_t seed = 0;
    add(seed, key.p);
    add(seed, key.k);
    add(seed, key.e);
    add(seed, key.kind);
    add(seed, key.unit);
    return seed;
  }
  template <typename Tint>
  size_t operator()(RankOneDensityKey<Tint> const &key) const {
    size_t seed = 0;
    add(seed, key.blocks.p);
    for (auto const &b : key.blocks.blocks) {
      add(seed, b.e);
      add(seed, static_cast<int>(b.kind));
      add(seed, b.unit);
    }
    add(seed, key.val);
    add(seed, key.unit);
    return seed;
  }
};

using ResidueClassesCache =
    std::unordered_map<ResidueClassesKey, ResidueClasses, DensityKeyHash>;

template <typename T, typename Tint> struct BadPrimeDensityCache {
  SymmetricOrbitsCache orbits;
  std::unordered_map<DensityCountingKey<Tint>, std::optional<T>,
                     DensityKeyHash>
      counting;
  ResidueClassesCache classes;
  std::unordered_map<BlockDistributionKey<Tint>, std::vector<T>,
                     DensityKeyHash>
      block_dist;
  std::unordered_map<RankOneDensityKey<Tint>, T, DensityKeyHash> rank_one;
};

inline ResidueClasses const &
GetResidueClasses(ResidueClassesCache &classes, T_small_prime p, int k) {
  ResidueClassesKey key{p, k};
  auto iter = classes.find(key);
  if (iter != classes.end()) {
    return iter->second;
  }
  return classes.emplace(key, BuildResidueClasses(p, k)).first->second;
}

/*
  A distribution of values modulo p^k as a class function: count[A] is the
  number of vectors whose value is a GIVEN element of class A (the same for
  every element of A).
 */
template <typename T>
std::vector<T> ConvolveClassFunctions(ResidueClasses const &rc,
                                      std::vector<T> const &f,
                                      std::vector<T> const &g) {
  int nc = rc.n_class();
  std::vector<T> h(nc, T(0));
  for (int A = 0; A < nc; A++) {
    if (f[A] != 0) {
      for (int B = 0; B < nc; B++) {
        if (g[B] == 0) {
          continue;
        }
        T fg = f[A] * g[B];
        for (int C = 0; C < nc; C++) {
          int64_t cnt = rc.n_sum[A][B][C];
          if (cnt != 0) {
            h[C] += fg * UniversalScalarConversion<T, int64_t>(cnt);
          }
        }
      }
    }
  }
  return h;
}

// The class function of the values of one Jordan block modulo p^k.
template <typename T, typename Tint>
std::vector<T> BlockValueDistribution(ResidueClasses const &rc,
                                      SiegelJordanBlock<Tint> const &b) {
  T_residue M = rc.modulus;
  ResidueRing const R_M{M};
  std::vector<int64_t> hist(M, 0);
  // p^e modulo M = p^k
  T_residue pe = (b.e >= rc.k) ? 0 : CheckedPow<T_residue>(rc.p, b.e);
  if (b.kind == SiegelBlockKind::Unit) {
    T_residue pe_u = EMul(pe, ResModOf(b.unit, M), R_M);
    for (T_residue x = 0; x < M; x++) {
      hist[EMul(pe_u, EMul(x, x, R_M), R_M)]++;
    }
  } else {
    // 2^e x y, or 2^e (x^2 + x y + y^2)
    for (T_residue x = 0; x < M; x++) {
      for (T_residue y = 0; y < M; y++) {
        T_residue q = EMul(x, y, R_M);
        if (b.kind == SiegelBlockKind::Y) {
          q = EAdd(EAdd(q, EMul(x, x, R_M), R_M), EMul(y, y, R_M), R_M);
        }
        hist[EMul(pe, q, R_M)]++;
      }
    }
  }
  int nc = rc.n_class();
  std::vector<T> f(nc, T(0));
  std::vector<bool> seen(nc, false);
  for (T_residue c = 0; c < M; c++) {
    int A = rc.class_of[c];
    if (!seen[A]) {
      f[A] = UniversalScalarConversion<T, int64_t>(hist[c]);
      seen[A] = true;
    }
#ifdef SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES
    else if (f[A] != UniversalScalarConversion<T, int64_t>(hist[c])) {
      std::cerr << "LDBP: the distribution of a block is not a class "
                   "function\n";
      throw TerminalException{1};
    }
#endif
  }
  return f;
}

// N_k(a) for the blocks q, a given by its p-adic class.
template <typename T, typename Tint>
T CountRepresentationsModPk(ResidueClasses const &rc,
                            SiegelJordanBlocks<Tint> const &q, PadicClass<Tint> const &a,
                            BadPrimeDensityCache<T, Tint> &cache) {
  int nc = rc.n_class();
  std::vector<T> total(nc, T(0));
  // the distribution of the empty form: only the value 0
  total[rc.class_of[0]] = T(1);
  for (auto const &b : q.blocks) {
    BlockDistributionKey<Tint> key{rc.p, rc.k, b.e, static_cast<int>(b.kind),
                                   b.unit};
    auto iter = cache.block_dist.find(key);
    if (iter == cache.block_dist.end()) {
      iter = cache.block_dist.emplace(key, BlockValueDistribution<T, Tint>(rc, b))
                 .first;
    }
    total = ConvolveClassFunctions(rc, total, iter->second);
  }
  T_residue a_res;
  if (a.val >= rc.k) {
    a_res = 0;
  } else {
    a_res = EMul(CheckedPow<T_residue>(rc.p, a.val),
                 ResModOf(a.unit, rc.modulus), ResidueRing{rc.modulus});
    // a.unit is only known modulo UnitModulus(p), which is all the class
    // of a depends on
  }
  return total[rc.class_of[a_res]];
}

// The Z_p classes of LocalDensityOddPrime.h: the residue field F_p and the
// Legendre symbol of a unit.
template <typename Tint>
OddSquareClass OddSquareClassOf(PadicClass<Tint> const &c, Tint const &p) {
  return {c.val, jacobi_symbol(ResInt(c.unit, p), p)};
}

template <typename Tint>
std::vector<OddSquareClass>
OddSquareClassesOf(std::vector<PadicClass<Tint>> const &D, Tint const &p) {
  std::vector<OddSquareClass> res;
  for (auto const &c : D) {
    res.push_back(OddSquareClassOf<Tint>(c, p));
  }
  return res;
}

// alpha_p(a, T), p odd, T = T_0 + p T_1 + ... diagonal, with no counting
// modulo p^k (RankOneDensityOddSq of LocalDensityOddPrime.h).
template <typename T, typename Tint>
T RankOneDensityOdd(SiegelJordanBlocks<Tint> const &q, PadicClass<Tint> const &a) {
  Tint const &p = q.p;
  std::vector<OddSquareClass> D;
  for (auto const &b : q.blocks) {
#ifdef SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES
    if (b.kind != SiegelBlockKind::Unit) {
      std::cerr << "LDBP: a binary block at an odd prime\n";
      throw TerminalException{1};
    }
#endif
    D.push_back(OddSquareClassOf<Tint>({b.e, b.unit}, p));
  }
  return RankOneDensityOddSq<T>(D, OddSquareClassOf<Tint>(a, p),
                                MakeOddResidueField<T, Tint>(p));
}

template <typename T, typename Tint>
T RankOneDensityCounting(SiegelJordanBlocks<Tint> const &q, PadicClass<Tint> const &a,
                         BadPrimeDensityCache<T, Tint> &cache);

/*
  alpha_p(a, T) for the Jordan blocks q of T/2 and a target a (a p-adic
  class), raising k until two consecutive levels agree.
 */
template <typename T, typename Tint>
T RankOneDensity(SiegelJordanBlocks<Tint> const &q, PadicClass<Tint> const &a,
                 BadPrimeDensityCache<T, Tint> &cache) {
  RankOneDensityKey<Tint> cache_key{q, a.val, a.unit};
  auto cache_iter = cache.rank_one.find(cache_key);
  if (cache_iter != cache.rank_one.end()) {
    return cache_iter->second;
  }
  Tint const &p = q.p;
  if (p != 2) {
    T val = RankOneDensityOdd<T, Tint>(q, a);
#ifdef SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES_EXTENSIVE
    std::cerr << "LDBP: SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES_EXTENSIVE, the "
                 "rank one density against counting\n";
    if (val != RankOneDensityCounting<T, Tint>(q, a, cache)) {
      std::cerr << "LDBP: the rank one recursion disagrees with counting at "
                   "p=" << p << "\n";
      throw TerminalException{1};
    }
    std::cerr << "LDBP: SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES_EXTENSIVE, done\n";
#endif
    cache.rank_one[cache_key] = val;
    return val;
  }
  return RankOneDensityCounting<T, Tint>(q, a, cache);
}

/*
  alpha_p(a, T) by counting modulo p^k, k raised until two consecutive
  levels agree: the method at p = 2, and the check of the recursion at odd
  p. The tables have size p^k, so it is for small p only.
 */
template <typename T, typename Tint>
T RankOneDensityCounting(SiegelJordanBlocks<Tint> const &q, PadicClass<Tint> const &a,
                         BadPrimeDensityCache<T, Tint> &cache) {
  RankOneDensityKey<Tint> cache_key{q, a.val, a.unit};
  Tint const &p = q.p;
  int n = q.dim();
  int e_max = 0;
  for (auto const &b : q.blocks) {
    e_max = std::max(e_max, b.e);
  }
  int k = a.val + e_max + ((p == 2) ? 4 : 2);
  T p_T = UniversalScalarConversion<T, Tint>(p);
  T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
  auto density_at = [&](int kk) -> T {
    ResidueClasses const &rc = GetResidueClasses(cache.classes, p_s, kk);
    return CountRepresentationsModPk<T, Tint>(rc, q, a, cache) /
           MyPowSigned(p_T, kk * (n - 1));
  };
  T prev = density_at(k);
  while (true) {
    k++;
    T next = density_at(k);
    if (next == prev) {
      cache.rank_one[cache_key] = next;
      return next;
    }
    prev = next;
#ifdef SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES
    if (k > a.val + e_max + 40) {
      std::cerr << "LDBP: the rank one density did not stabilize\n";
      throw TerminalException{1};
    }
#endif
  }
}

/*
  alpha_p(Sigma, C) for Sigma = diag(s_1, ..., s_j) and C = diag(c_1, ...)
  given by their p-adic classes, p odd, by counting; k is raised until two
  consecutive levels agree. Nothing when the counting would exceed the
  budget, an estimate of the number of operations of a level (p^{kj} times
  the number of orbits times the classes of C); COUNTING_DENSITY_BUDGET is
  the default.
 */
inline constexpr double COUNTING_DENSITY_BUDGET = 4.0e8;

template <typename T, typename Tint>
std::optional<T> CountingDensity(std::vector<PadicClass<Tint>> const &Sigma,
                                 std::vector<PadicClass<Tint>> const &Cdiag,
                                 Tint const &p, BadPrimeDensityCache<T, Tint> &cache,
                                 double budget = COUNTING_DENSITY_BUDGET) {
  auto class_list = [](std::vector<PadicClass<Tint>> const &L)
      -> std::vector<PadicClassKey<Tint>> {
    std::vector<PadicClassKey<Tint>> v;
    for (auto const &c : L) {
      v.push_back({c.val, c.unit});
    }
    return v;
  };
  DensityCountingKey<Tint> result_key{p, class_list(Sigma), class_list(Cdiag)};
  auto result_iter = cache.counting.find(result_key);
  if (result_iter != cache.counting.end()) {
    return result_iter->second;
  }
  auto finish = [&](std::optional<T> const &res) -> std::optional<T> {
    cache.counting[result_key] = res;
    return res;
  };
  int j = UniversalScalarConversion<int, size_t>(Sigma.size());
  int n = UniversalScalarConversion<int, size_t>(Cdiag.size());
  int v_max = 0, e_max = 0;
  for (auto const &s : Sigma) {
    v_max = std::max(v_max, s.val);
  }
  for (auto const &c : Cdiag) {
    e_max = std::max(e_max, c.val);
  }
  T p_T = UniversalScalarConversion<T, Tint>(p);
  // the coefficients of C up to unit squares: one transition table each
  struct CoefClass {
    int val;
    int jacobi;
    auto operator<=>(CoefClass const &) const = default;
  };
  std::set<CoefClass> c_classes;
  for (auto const &c : Cdiag) {
    c_classes.insert({c.val, jacobi_symbol(c.unit, p)});
  }
  double n_c = UniversalScalarConversion<double, size_t>(c_classes.size());
  // the cost of the transition tables at level k, p^{jk} * orbits * classes
  double p_d = UniversalScalarConversion<double, Tint>(p);
  auto too_expensive = [&](int k) -> bool {
    double cost = n_c;
    for (int i = 0; i < j * k; i++) {
      cost *= p_d;
      if (cost > budget) {
        return true;
      }
    }
    return cost * cache.orbits.get(UniversalScalarConversion<T_small_prime, Tint>(p), k, j).n_orbit() > budget;
  };
  auto density_at = [&](int k) -> std::optional<T> {
    if (too_expensive(k)) {
      return {};
    }
    T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
    SymmetricOrbits &so = cache.orbits.get(p_s, k, j);
    int no = so.n_orbit();
    std::vector<T> state(no, T(0));
    std::vector<T_residue> zero(j * j, 0);
    state[so.index.at(SymmetricOrbitKey(zero, j, p_s, k, so.mod))] = T(1);
    for (auto const &c : Cdiag) {
      T_residue u =
          (jacobi_symbol(c.unit, p) == 1) ? 1 : ResModOf(c.unit, p_s);
      auto const &H = SymmetricOrbitTransitions(so, c.val, u);
      std::vector<T> next(no, T(0));
      for (int Cc = 0; Cc < no; Cc++) {
        for (int A = 0; A < no; A++) {
          if (H[Cc][A] != 0 && state[A] != 0) {
            next[Cc] += UniversalScalarConversion<T, int64_t>(H[Cc][A]) * state[A];
          }
        }
      }
      state = next;
    }
    std::vector<T_residue> target(j * j, 0);
    for (int i = 0; i < j; i++) {
      target[i * j + i] =
          (Sigma[i].val >= k)
              ? 0
              : EMul(CheckedPow<T_residue>(p_s, Sigma[i].val),
                     ResModOf(Sigma[i].unit, so.mod), ResidueRing{so.mod});
    }
    T N = state[so.index.at(SymmetricOrbitKey(target, j, p_s, k, so.mod))];
    return N / MyPowSigned(p_T, k * (n * j - j * (j + 1) / 2));
  };
  int k = v_max + e_max + 2;
  // the stabilization needs at least the levels k and k + 1: decline before
  // computing anything when the second is out of budget
  if (too_expensive(k + 1)) {
    return finish({});
  }
  std::optional<T> prev = density_at(k);
  if (!prev) {
    return finish({});
  }
  while (true) {
    k++;
    std::optional<T> next = density_at(k);
    if (!next) {
      return finish({});
    }
    if (*next == *prev) {
      return finish(next);
    }
    prev = next;
  }
}

// The blocks of a diagonal form given by p-adic classes.
template <typename Tint>
SiegelJordanBlocks<Tint> BlocksOfDiagonal(std::vector<PadicClass<Tint>> const &D,
                                           Tint const &p) {
  SiegelJordanBlocks<Tint> q;
  q.p = p;
  for (auto const &c : D) {
    q.blocks.push_back({c.val, SiegelBlockKind::Unit, c.unit});
  }
  return q;
}

//
// The reduction formula for several non-unit columns
//

/*
  alpha_p(Sigma, C) for diagonal Sigma and C given by p-adic classes, p odd,
  any number of non-unit entries: the unit entries of Sigma by the unit
  chain, the others by the reduction formula (DensityOddDiagonalSq of
  LocalDensityOddPrime.h, over F_p).
 */
template <typename T, typename Tint>
T DensityOddDiagonal(std::vector<PadicClass<Tint>> const &Sigma,
                     std::vector<PadicClass<Tint>> const &Cdiag, Tint const &p,
                     [[maybe_unused]] BadPrimeDensityCache<T, Tint> &cache) {
  T total = DensityOddDiagonalSq<T>(OddSquareClassesOf<Tint>(Sigma, p),
                                    OddSquareClassesOf<Tint>(Cdiag, p),
                                    MakeOddResidueField<T, Tint>(p));
#ifdef SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES_EXTENSIVE
  std::cerr << "LDBP: SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES_EXTENSIVE, "
               "the reduction formula against counting\n";
  std::optional<T> opt_count = CountingDensity<T, Tint>(Sigma, Cdiag, p, cache);
  if (opt_count && *opt_count != total) {
    std::cerr << "LDBP: the reduction formula gives " << total
              << " and counting " << *opt_count << " at p=" << p << "\n";
    throw TerminalException{1};
  }
  std::cerr << "LDBP: SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES_EXTENSIVE, done\n";
#endif
  return total;
}

//
// The unit chain at an odd prime
//

// The diagonal Jordan entries of the half-integral S / 2 at an odd prime,
// as p-adic classes in the order produced by the decomposition.
template <typename T, typename Tint>
std::vector<PadicClass<Tint>> OddDiagonalClasses(MyMatrix<T> const &S, Tint const &p) {
  std::vector<T> diag = JordanDiagonalOdd<T, Tint>(S / T(2), p);
  std::vector<PadicClass<Tint>> res;
  for (auto const &d : diag) {
    res.push_back(PadicFromRational<T, Tint>(d, p));
  }
  return res;
}

/*
  alpha_p(S, T), p odd, by the unit chain alone, the method of the Sage
  prototype; nothing when S has two or more non-unit diagonal entries at p.
  The general case is DensityOddDiagonal (reduction formula), checked
  against CountingDensity.
 */
template <typename T, typename Tint>
std::optional<T> UnitChainDensity(MyMatrix<T> const &S,
                                  std::vector<PadicClass<Tint>> const &DT, Tint const &p,
                                  BadPrimeDensityCache<T, Tint> &cache) {
#ifdef SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES
  if (p == 2) {
    std::cerr << "LDBP: the unit chain is for odd primes\n";
    throw TerminalException{1};
  }
#endif
  std::vector<PadicClass<Tint>> D = DT;
  std::vector<PadicClass<Tint>> DS = OddDiagonalClasses<T, Tint>(S, p);
  std::vector<PadicClass<Tint>> chain;
  std::vector<PadicClass<Tint>> nonunits;
  for (auto const &c : DS) {
    if (c.val == 0) {
      chain.push_back(c);
    } else {
      nonunits.push_back(c);
    }
  }
  if (nonunits.size() > 1) {
    return {};
  }
  chain.insert(chain.end(), nonunits.begin(), nonunits.end());
  T alpha(1);
  for (size_t i = 0; i < chain.size(); i++) {
    PadicClass<Tint> const &s = chain[i];
    alpha *= RankOneDensity<T, Tint>(BlocksOfDiagonal(D, p), s, cache);
    if (i + 1 == chain.size()) {
      break;
    }
    // split off a unit-norm vector: the unimodular part loses one entry and
    // its determinant is divided by s
    std::vector<PadicClass<Tint>> uni, rest;
    for (auto const &c : D) {
      if (c.val == 0) {
        uni.push_back(c);
      } else {
        rest.push_back(c);
      }
    }
    if (uni.size() < 2) {
      // One unimodular entry or none: the complement has no unimodular part
      // left. (When the class of s does not fit, the rank one density above
      // is already 0 and so is the product.)
      D = rest;
      continue;
    }
    Tint prod(1);
    for (auto const &c : uni) {
      prod = ResidueProduct(prod, c.unit, p);
    }
    std::vector<PadicClass<Tint>> keep(uni.begin(), uni.end() - 2);
    Tint prod_keep(1);
    for (auto const &c : keep) {
      prod_keep = ResidueProduct(prod_keep, c.unit, p);
    }
    Tint last = ResidueProduct(prod, mod_inv(ResidueProduct(s.unit, prod_keep, p), p), p);
    keep.push_back({0, last});
    D = keep;
    D.insert(D.end(), rest.begin(), rest.end());
  }
  return alpha;
}

//
// The representation mass M_S / mass(G)
//

/*
  What the densities need of the genus, computed once: its rank and
  determinant, and the diagonal Jordan classes of T / 2 at every odd prime
  dividing the determinant.
 */
template <typename Tint> struct GenusDensityData {
  int n;
  Tint detT;
  std::map<Tint, std::vector<PadicClass<Tint>>> odd_diagonal;
};

template <typename T, typename Tint>
GenusDensityData<Tint> ComputeGenusDensityData(MyMatrix<T> const &Tgram) {
  GenusDensityData<Tint> data;
  data.n = Tgram.rows();
  data.detT = DeterminantTint<T, Tint>(Tgram);
  for (Tint const &p : BadPrimes<Tint>(Tint(1), data.detT)) {
    if (p != 2) {
      data.odd_diagonal[p] = OddDiagonalClasses<T, Tint>(Tgram, p);
    }
  }
  return data;
}

template <typename T, typename Tint> struct LocalDensityCache {
  SiegelSeriesCache<T, Tint> siegel;
  BadPrimeDensityCache<T, Tint> bad;
};

// clang-format off
#endif  // SRC_GENERA_LOCALDENSITYBADPRIMES_H_
// clang-format on
