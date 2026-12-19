// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALDENSITYBADPRIMES_H_
#define SRC_GENERA_LOCALDENSITYBADPRIMES_H_

// clang-format off
#include "CheckedArithmetic.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "SymmetricOrbitCounting.h"
#include "hash_functions.h"
#include "ResidueArithmetic.h"
#include <algorithm>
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
  int n_class() const { return static_cast<int>(size.size()); }
};

// The class key of a residue c modulo p^k: (v, unit key), v = k for c = 0.
inline std::pair<int, T_character> ResidueClassKey(T_residue c,
                                                    T_small_prime p, int k,
                                                    T_residue modulus) {
  c %= modulus;
  if (c == 0) {
    return {k, 0};
  }
  int v = 0;
  while (c % p == 0) {
    c /= p;
    v++;
  }
  if (p != 2) {
    return {v, ResKronecker(c, p)};
  }
  T_residue rem = CheckedPow<T_residue>(2, k - v);
  T_residue mod_u = std::min<T_residue>(8, rem);
  return {v, static_cast<T_character>(c % mod_u)};
}

inline ResidueClasses BuildResidueClasses(T_small_prime p, int k) {
  ResidueClasses rc;
  rc.p = p;
  rc.k = k;
  rc.modulus = CheckedPow<T_residue>(p, k);
  std::unordered_map<std::pair<int, T_character>, int> index;
  rc.class_of.resize(rc.modulus);
  for (T_residue c = 0; c < rc.modulus; c++) {
    auto key = ResidueClassKey(c, p, k, rc.modulus);
    auto iter = index.find(key);
    int idx;
    if (iter == index.end()) {
      idx = static_cast<int>(rc.size.size());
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
      T_residue c2 = ResSub(c0, c1, rc.modulus);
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
template <typename Tint> struct DensityCountingKey {
  Tint p;
  // the p-adic classes (valuation, unit) of Sigma and of the diagonal
  std::vector<std::pair<int, Tint>> sigma;
  std::vector<std::pair<int, Tint>> cdiag;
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
  T_SiegelBlocksKey<Tint> blocks;
  int val;
  Tint unit;
  bool operator==(RankOneDensityKey const &) const = default;
};

struct DensityKeyHash {
  template <typename X> static void add(size_t &seed, X const &x) {
    hash_utils::hash_combine(seed, std::hash<X>()(x));
  }
  template <typename Tint>
  size_t operator()(DensityCountingKey<Tint> const &key) const {
    size_t seed = 0;
    add(seed, key.p);
    add(seed, key.sigma);
    add(seed, key.cdiag);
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
    add(seed, std::get<0>(key.blocks));
    for (auto const &[a, b, c] : std::get<1>(key.blocks)) {
      add(seed, a);
      add(seed, b);
      add(seed, c);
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
  std::vector<int64_t> hist(M, 0);
  T_residue pe = 1;
  for (int i = 0; i < b.e && pe < M; i++) {
    pe *= rc.p;
  }
  if (b.e >= rc.k) {
    pe = 0;
  }
  if (b.kind == SiegelBlockKind::Unit) {
    T_residue pe_u = ResMul(pe, ResModOf(b.unit, M), M);
    for (T_residue x = 0; x < M; x++) {
      hist[ResMul(pe_u, ResMul(x, x, M), M)]++;
    }
  } else {
    // 2^e x y, or 2^e (x^2 + x y + y^2)
    for (T_residue x = 0; x < M; x++) {
      for (T_residue y = 0; y < M; y++) {
        T_residue q = ResMul(x, y, M);
        if (b.kind == SiegelBlockKind::Y) {
          q = ResAdd(ResAdd(q, ResMul(x, x, M), M), ResMul(y, y, M), M);
        }
        hist[ResMul(pe, q, M)]++;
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
    a_res = ResMul(CheckedPow<T_residue>(rc.p, a.val),
                   ResModOf(a.unit, rc.modulus), rc.modulus);
    // a.unit is only known modulo UnitModulus(p), which is all the class
    // of a depends on
  }
  return total[rc.class_of[a_res]];
}

// #{x in F_p^r : Q(x) = c} for a non-degenerate quadratic form Q of rank r
// and determinant class d over F_p, p odd (Lidl-Niederreiter, Theorems
// 6.26 and 6.27).
template <typename T, typename Tint>
T QuadraticFormValueCount(int r, Tint const &d, Tint const &c_in,
                          Tint const &p) {
  T p_T = UniversalScalarConversion<T, Tint>(p);
  Tint c = ResInt(c_in, p);
  if (r == 0) {
    return (c == 0) ? T(1) : T(0);
  }
  T base = MyPowSigned(p_T, r - 1);
  if (r % 2 == 0) {
    int eta = jacobi_symbol(SignedPower(r / 2, d), p);
    T nu = (c == 0) ? p_T - T(1) : T(-1);
    return base + nu * MyPowSigned(p_T, r / 2 - 1) * T(eta);
  }
  if (c == 0) {
    return base;
  }
  int eta = jacobi_symbol(SignedPower((r - 1) / 2, Tint(c * d)), p);
  return base + MyPowSigned(p_T, (r - 1) / 2) * T(eta);
}

/*
  alpha_p(a, T), p odd, T = T_0 + p T_1 + p^2 T_2 + ... diagonal (the
  levels given by rank and unit product), a = p^v u, with no counting
  modulo p^k. A solution x has x_0 = 0 mod p or not. If not, Hensel lifts
  it from T_0[x_0] = a mod p (the gradient 2 T_0 x_0 is non-zero), which
  gives #{x_0 : T_0[x_0] = a} / p^{r-1}, r = rank T_0 (the non-zero x_0 when
  p | a). If x_0 = p y, then T[x] = p T'[(y, x_+)] with T' = p T_0 + T_1 +
  p T_2 + ..., and the measure gives p^{1-r} alpha(a / p, T'). So
      alpha(u, T) = #{T_0 = u} / p^{r-1},
      alpha(p a', T) = (#{T_0 = 0} - 1) / p^{r-1} + p^{1-r} alpha(a', T').
 */
template <typename T, typename Tint>
T RankOneDensityOddLevels(std::map<int, std::pair<int, Tint>> const &levels,
                          int v, Tint const &u, Tint const &p) {
  int r0 = 0;
  Tint d0(1);
  auto iter = levels.find(0);
  if (iter != levels.end()) {
    r0 = iter->second.first;
    d0 = iter->second.second;
  }
  T p_T = UniversalScalarConversion<T, Tint>(p);
  if (v == 0) {
    if (r0 == 0) {
      return T(0);
    }
    return QuadraticFormValueCount<T, Tint>(r0, d0, u, p) / MyPowSigned(p_T, r0 - 1);
  }
  T c0(0);
  if (r0 > 0) {
    c0 = (QuadraticFormValueCount<T, Tint>(r0, d0, Tint(0), p) - T(1)) /
         MyPowSigned(p_T, r0 - 1);
  }
  std::map<int, std::pair<int, Tint>> next;
  for (auto const &kv : levels) {
    int e = (kv.first == 0) ? 1 : kv.first - 1;
    auto &lv = next[e];
    if (lv.first == 0) {
      lv.second = 1;
    }
    lv.first += kv.second.first;
    lv.second = ResidueProduct(lv.second, kv.second.second, p);
  }
  return c0 + MyPowSigned(p_T, 1 - r0) *
                  RankOneDensityOddLevels<T, Tint>(next, v - 1, u, p);
}

template <typename T, typename Tint>
T RankOneDensityOdd(SiegelJordanBlocks<Tint> const &q, PadicClass<Tint> const &a) {
  Tint const &p = q.p;
  std::map<int, std::pair<int, Tint>> levels;
  for (auto const &b : q.blocks) {
#ifdef SANITY_CHECK_LOCAL_DENSITY_BAD_PRIMES
    if (b.kind != SiegelBlockKind::Unit) {
      std::cerr << "LDBP: a binary block at an odd prime\n";
      throw TerminalException{1};
    }
#endif
    auto &lv = levels[b.e];
    if (lv.first == 0) {
      lv.second = 1;
    }
    lv.first++;
    lv.second = ResidueProduct(lv.second, b.unit, p);
  }
  return RankOneDensityOddLevels<T, Tint>(levels, a.val, a.unit, p);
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
  RankOneDensityKey<Tint> cache_key{SiegelBlocksKey(q), a.val, a.unit};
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
  RankOneDensityKey<Tint> cache_key{SiegelBlocksKey(q), a.val, a.unit};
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
  budget (p^{kj} times the number of orbits).
 */
template <typename T, typename Tint>
std::optional<T> CountingDensity(std::vector<PadicClass<Tint>> const &Sigma,
                                 std::vector<PadicClass<Tint>> const &Cdiag,
                                 Tint const &p, BadPrimeDensityCache<T, Tint> &cache,
                                 double budget = 4.0e8) {
  auto class_list = [](std::vector<PadicClass<Tint>> const &L)
      -> std::vector<std::pair<int, Tint>> {
    std::vector<std::pair<int, Tint>> v;
    for (auto const &c : L) {
      v.emplace_back(c.val, c.unit);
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
  int j = static_cast<int>(Sigma.size());
  int n = static_cast<int>(Cdiag.size());
  int v_max = 0, e_max = 0;
  for (auto const &s : Sigma) {
    v_max = std::max(v_max, s.val);
  }
  for (auto const &c : Cdiag) {
    e_max = std::max(e_max, c.val);
  }
  T p_T = UniversalScalarConversion<T, Tint>(p);
  // the coefficients of C up to unit squares: one transition table each
  std::set<std::pair<int, int>> c_classes;
  for (auto const &c : Cdiag) {
    c_classes.insert({c.val, jacobi_symbol(c.unit, p)});
  }
  double n_c = static_cast<double>(c_classes.size());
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
              : ResMul(CheckedPow<T_residue>(p_s, Sigma[i].val),
                       ResModOf(Sigma[i].unit, so.mod), so.mod);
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
  The number of totally isotropic subspaces of dimension w of a
  non-degenerate quadratic space of dimension r over F_p, p odd, whose
  determinant has Legendre symbol det_leg:
    r = 2m+1:  prod_{i<w} (p^{2(m-i)} - 1) / (p^{i+1} - 1),
    r = 2m:    prod_{i<w} (p^{m-i} - eps)(p^{m-i-1} + eps) / (p^{i+1} - 1),
               eps = Legendre((-1)^m det), +1 for the split space.
 */
template <typename T, typename Tint>
T IsotropicSubspaceCount(int r, int det_leg, int w, Tint const &p) {
  if (w == 0) {
    return T(1);
  }
  if (2 * w > r) {
    return T(0);
  }
  T p_T = UniversalScalarConversion<T, Tint>(p);
  T res(1);
  if (r % 2 == 1) {
    int m = (r - 1) / 2;
    for (int i = 0; i < w; i++) {
      res *= MyPowSigned(p_T, 2 * (m - i)) - T(1);
      res /= MyPowSigned(p_T, i + 1) - T(1);
    }
    return res;
  }
  int m = r / 2;
  int eps = det_leg * (((m % 2) == 0 || ResInt(p, Tint(4)) == 1) ? 1 : -1);
  for (int i = 0; i < w; i++) {
    res *= (MyPowSigned(p_T, m - i) - T(eps)) * (MyPowSigned(p_T, m - i - 1) + T(eps));
    res /= MyPowSigned(p_T, i + 1) - T(1);
  }
  return res;
}

template <typename T, typename Tint>
T DensityOddDiagonal(std::vector<PadicClass<Tint>> const &Sigma,
                     std::vector<PadicClass<Tint>> const &Cdiag, Tint const &p,
                     BadPrimeDensityCache<T, Tint> &cache);

/*
  alpha_p(Sigma, C) for Sigma = diag(s_1, ..., s_j) with every s_i divisible
  by p, C = C_0 + p C_1 diagonal, C_0 unimodular of rank r, p odd.

  A representation X maps Z_p^j into L; its image modulo p L_0 + L_+ is a
  totally isotropic subspace W of the quadratic space L_0 / p L_0 over F_p,
  since Sigma = 0 mod p. The representations whose image lies over a FIXED
  isotropic W of dimension w are the representations into
  L^W = {x : x_0 mod p in W}; lifting W to a hyperbolic basis (e, f) of
  L_0 = H^w + L_0'', L^W has Gram matrix p (H^w + p C_0'' + C_1), so they are
  the representations of Sigma / p by G'_w = H^w + p C_0'' + C_1 (rank n),
  det C_0'' = (-1)^w det C_0. With M_w the count over L^W and N_w the count
  of the representations whose image is exactly a given W of dimension w
  (both depend only on w, by Witt), M_w = sum_{w' <= w} [w w']_p N_{w'}, which
  Mobius inversion on the lattice of subspaces turns around, and the total is
  sum_w I_w(r) N_w. In densities, with d = n j - j(j+1)/2,
      M_{w'} -> p^{(n - r + w') j - d} alpha(Sigma / p, G'_{w'}).
  The valuations of Sigma drop by one at each step, so the recursion
  (through DensityOddDiagonal, which splits the units of Sigma / p off by the
  unit chain) terminates.
 */
template <typename T, typename Tint>
T DensityOddNonUnits(std::vector<PadicClass<Tint>> const &Sigma,
                     std::vector<PadicClass<Tint>> const &Cdiag, Tint const &p,
                     BadPrimeDensityCache<T, Tint> &cache) {
  int j = static_cast<int>(Sigma.size());
  int n = static_cast<int>(Cdiag.size());
  int d = n * j - j * (j + 1) / 2;
  std::vector<PadicClass<Tint>> C0, C1;
  Tint det0(1);
  for (auto const &c : Cdiag) {
    if (c.val == 0) {
      C0.push_back(c);
      det0 = ResidueProduct(det0, c.unit, p);
    } else {
      C1.push_back({c.val - 1, c.unit});
    }
  }
  int r = static_cast<int>(C0.size());
  int det_leg = jacobi_symbol(det0, p);
  std::vector<PadicClass<Tint>> SigmaRed;
  for (auto const &s : Sigma) {
    SigmaRed.push_back({s.val - 1, s.unit});
  }
  T p_T = UniversalScalarConversion<T, Tint>(p);
  int w_max = std::min(j, r / 2);
  std::vector<T> I(w_max + 1);
  for (int w = 0; w <= w_max; w++) {
    I[w] = IsotropicSubspaceCount<T, Tint>(r, det_leg, w, p);
  }
  T total(0);
  for (int wp = 0; wp <= w_max; wp++) {
    if (I[wp] == 0) {
      continue;
    }
    T coef(0);
    for (int w = wp; w <= w_max; w++) {
      int t = w - wp;
      T mu = MyPowSigned(p_T, t * (t - 1) / 2);
      if (t % 2 == 1) {
        mu = -mu;
      }
      coef += I[w] * mu * GaussianBinomial(w, wp, p_T);
    }
    if (coef == 0) {
      continue;
    }
    // G'_{wp} = H^{wp} + p C_0'' + C_1
    std::vector<PadicClass<Tint>> G;
    for (int i = 0; i < wp; i++) {
      G.push_back({0, 1});
      G.push_back({0, Tint(p - 1)});
    }
    int r2 = r - 2 * wp;
    if (r2 > 0) {
      // det C_0'' = (-1)^{wp} det C_0
      Tint target = ResInt(SignedPower(wp, det0), p);
      for (int i = 0; i < r2 - 1; i++) {
        G.push_back({1, 1});
      }
      G.push_back({1, target});
    }
    G.insert(G.end(), C1.begin(), C1.end());
    T beta = MyPowSigned(p_T, (n - r + wp) * j - d) *
             DensityOddDiagonal<T, Tint>(SigmaRed, G, p, cache);
    total += coef * beta;
  }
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

/*
  alpha_p(Sigma, C) for diagonal Sigma and C given by p-adic classes, p odd,
  any number of non-unit entries: the unit entries of Sigma by the unit
  chain, the others by the reduction formula.
 */
template <typename T, typename Tint>
T DensityOddDiagonal(std::vector<PadicClass<Tint>> const &Sigma,
                     std::vector<PadicClass<Tint>> const &Cdiag, Tint const &p,
                     BadPrimeDensityCache<T, Tint> &cache) {
  std::vector<PadicClass<Tint>> units, nonunits;
  for (auto const &s : Sigma) {
    if (s.val == 0) {
      units.push_back(s);
    } else {
      nonunits.push_back(s);
    }
  }
  std::vector<PadicClass<Tint>> D = Cdiag;
  T alpha(1);
  for (auto const &s : units) {
    alpha *= RankOneDensity<T, Tint>(BlocksOfDiagonal(D, p), s, cache);
    if (alpha == 0) {
      return alpha;
    }
    std::vector<PadicClass<Tint>> uni, rest;
    for (auto const &c : D) {
      if (c.val == 0) {
        uni.push_back(c);
      } else {
        rest.push_back(c);
      }
    }
    if (uni.size() < 2) {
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
    keep.push_back(
        {0, ResidueProduct(prod, mod_inv(ResidueProduct(s.unit, prod_keep, p), p), p)});
    D = keep;
    D.insert(D.end(), rest.begin(), rest.end());
  }
  if (nonunits.empty()) {
    return alpha;
  }
  if (nonunits.size() == 1) {
    return alpha * RankOneDensity<T, Tint>(BlocksOfDiagonal(D, p), nonunits[0], cache);
  }
  return alpha * DensityOddNonUnits<T, Tint>(nonunits, D, p, cache);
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
  M_S / mass(G) for the genus G of the even lattice Tgram, of even rank n
  and odd determinant, and a positive definite even S of rank m with
  n - m >= 3, from the local densities alone:

      2 * (generic part) * prod_{p | 2 det S det T} alpha_p(S, T),

  alpha_p from the Siegel series where T is unimodular at p (p = 2 always,
  T_2 being even unimodular), and at the odd primes dividing det T from the
  unit chain and the reduction formula (DensityOddDiagonal). The optional
  return is kept for the cases a later extension may refuse.
 */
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
