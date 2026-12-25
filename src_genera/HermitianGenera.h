// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENERA_H_
#define SRC_GENERA_HERMITIANGENERA_H_

// clang-format off
#include "HermitianGenusSeed.h"
#include <array>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_HERMITIAN_GENERA
#endif

/*
  All the genera of Hermitian lattices over E / K_0 of a given rank m,
  determinant and signatures, as Hecke.jl's hermitian_genera does.

  The local genera at a prime p of K_0 (P a prime of E above it, the scales
  and the determinant in P-valuations): Jordan blocks (s, r) with scales in
  [min_scale, max_scale], of total rank m and sum of s r the valuation of
  the determinant, and
  * p split: the determinant class 1 (every unit is a norm);
  * p inert: the class (-1)^{s r}, the norm being onto the units;
  * p ramified, not dyadic: r even for an odd s, the class of a block of odd
    scale being that of the hyperbolic planes, h^{r/2} with h = 1 if -1 is a
    norm and -1 otherwise; both classes for an even s;
  * p ramified and dyadic, e = v_P(D) the different: r even for an odd s; a
    block of odd rank has an even scale s and the norm valuation s/2 and
    both classes; a block of even rank has the norm valuations k with
    s <= 2k < s + e and both classes, and when s + e is even also k = (s +
    e)/2 with the class h^{r/2}.
  Equivalent local symbols (HermLocalSymbolEquivalent) are kept once.

  A global genus is a choice of one local genus at each of the relevant
  primes (those over 2, the ramified ones and those of the determinant and
  of the scale bounds), subject to the product formula: the number of
  non-split primes where the determinant is not a norm and of the real
  places of K_0 with an odd number of negative entries is even. In the
  output, as in GENUS_HermitianEnumerate's input, the primes over 2 and the
  ramified ones are always written, the others only when the local genus is
  not unimodular.

  References:
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (hermitian_genera)
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Section 3.3: Definition
    3.3.1, Jordan decompositions and Jordan type; Theorem 3.3.6, the blocks
    at the good primes; Definition 3.3.14 and Theorem 3.3.18 (after
    Jacobowitz), the ramified dyadic primes; Corollary 3.3.20, the modular
    blocks; Theorem 3.2.3 and Remark 3.4.2(3), the spaces and the product
    formula)
  - R. Jacobowitz, Hermitian forms over local fields, Amer. J. Math. 84 (1962),
    441-465. (the local Hermitian lattices)
 */

// The bounds at a prime p of K_0: the P-valuation of the determinant (any
// when not given) and of the scales.
struct HermGeneraBounds {
  std::optional<int> det_val;
  int min_scale;
  int max_scale;
};

/*
  The next index of a cartesian product, idx[i] < sizes[i] (the first
  coordinate the fastest): false after the last one.
 */
inline bool HermNextProductIndex(std::vector<size_t> &idx,
                                 std::vector<size_t> const &sizes) {
  for (size_t pos = 0; pos < idx.size(); pos++) {
    idx[pos]++;
    if (idx[pos] < sizes[pos]) {
      return true;
    }
    idx[pos] = 0;
  }
  return false;
}

/*
  The rank sequences: (s, r) blocks, scales in [smin, smax], total rank m,
  sum s r = dv.
 */
inline void HermGeneraScaleRanks(int m, int smin, int smax, int dv,
                                 std::vector<std::vector<std::array<int, 2>>> &out) {
  std::vector<std::array<int, 2>> cur;
  // rem_rank, rem_det, the next scale
  std::function<void(int, int, int)> rec = [&](int rr, int rd, int s) {
    if (rr == 0) {
      if (rd == 0) {
        out.push_back(cur);
      }
      return;
    }
    if (s > smax) {
      return;
    }
    for (int r = rr; r >= 0; r--) {
      int dd = s * r;
      // the remaining blocks have scales above s: their contribution is at
      // least (s + 1) (rr - r) and at most smax (rr - r)
      int rest = rd - dd;
      if (rr - r > 0) {
        // the scales above s are in [s + 1, smax]
        if (s + 1 > smax || rest < (s + 1) * (rr - r) || rest > smax * (rr - r)) {
          continue;
        }
      } else if (rest != 0) {
        continue;
      }
      if (r > 0) {
        cur.push_back({s, r});
      }
      rec(rr - r, rest, s + 1);
      if (r > 0) {
        cur.pop_back();
      }
    }
  };
  rec(m, dv, smin);
}

/*
  The primes above ell kept from call to call of HermitianGenera, with
  their powers and uniformizers, and at a ramified prime P = l_prime[i_P]
  the local data of its genera: the norm class h of -1 and v_P of the
  different.
 */
template <typename Tint> struct HermGeneraEllCache {
  std::vector<PrimeIdeal<Tint>> l_prime;
  std::map<size_t, std::pair<int, int>> ramified_data;
};

template <typename Tint>
using HermGeneraPrimeCache = std::map<Tint, HermGeneraEllCache<Tint>>;

/*
  The local genera at the prime p of K_0 represented by l_prime[i_P]
  (HermK0PrimesAbove).
 */
template <typename T, typename Tint>
std::vector<LocalSymbol>
HermLocalGenera(NumberFieldOrder<T, Tint> const &ord,
                HermGeneraEllCache<Tint> &ell_cache, size_t i_P,
                int m, HermGeneraBounds const &bd) {
  std::vector<PrimeIdeal<Tint>> const &l_prime = ell_cache.l_prime;
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  bool ramified = P.type == PrimeIdealType::Ramified;
  bool dyadic = ramified && P.ell == 2;
  std::vector<std::vector<std::array<int, 2>>> l_sr;
  if (bd.det_val) {
    HermGeneraScaleRanks(m, bd.min_scale, bd.max_scale, *bd.det_val, l_sr);
  } else {
    for (int dv = m * bd.min_scale; dv <= m * bd.max_scale; dv++) {
      HermGeneraScaleRanks(m, bd.min_scale, bd.max_scale, dv, l_sr);
    }
  }
  std::vector<LocalSymbol> res;
  if (!ramified) {
    for (auto const &g : l_sr) {
      LocalSymbol sym;
      for (auto const &b : g) {
        sym.blocks.push_back({b[0], b[1], ForcedBlockDet(P.type, b[0], b[1])});
      }
      res.push_back(sym);
    }
    return res;
  }
  // h = 1 if -1 is a norm at P, -1 otherwise; e = v_P(D_{E/K_0}) at a
  // dyadic P
  auto iter_r = ell_cache.ramified_data.find(i_P);
  if (iter_r == ell_cache.ramified_data.end()) {
    MyVector<T> minus_one = ZeroVector<T>(ord.deg);
    minus_one(0) = T(-1);
    int h_new = HermLocalNormClass(ord, l_prime, i_P, minus_one);
    int e_new = dyadic ? HermDifferentVal(ord, l_prime, i_P) : 0;
    iter_r = ell_cache.ramified_data.emplace(i_P, std::pair<int, int>{h_new, e_new}).first;
  }
  int h = iter_r->second.first;
  int e = iter_r->second.second;
  auto add_unique = [&](LocalSymbol const &sym) -> void {
    for (auto const &o : res) {
      if (HermLocalSymbolEquivalent(o, sym, true, dyadic, e)) {
        return;
      }
    }
    res.push_back(sym);
  };
  for (auto const &g : l_sr) {
    bool ok = true;
    for (auto const &b : g) {
      if ((b[0] * b[1]) % 2 != 0) {
        ok = false;
      }
    }
    if (!ok) {
      continue;
    }
    // per block the possible (class, norm valuation)
    std::vector<std::vector<std::array<int, 2>>> l_choice;
    for (auto const &b : g) {
      std::vector<std::array<int, 2>> ch;
      int s = b[0], r = b[1];
      if (!dyadic) {
        if (s % 2 == 0) {
          ch = {{1, 0}, {-1, 0}};
        } else {
          // the hyperbolic planes: h^{r / 2}
          ch = {{(r / 2) % 2 == 0 ? 1 : h, 0}};
        }
      } else if (r % 2 == 1) {
        ch = {{1, s / 2}, {-1, s / 2}};
      } else {
        // k from ceil(s / 2) while 2 k < s + e
        int k = (s >= 0) ? (s + 1) / 2 : -((-s) / 2);
        while (2 * k < s + e) {
          ch.push_back({1, k});
          ch.push_back({-1, k});
          k++;
        }
        if ((s + e) % 2 == 0) {
          int hd = ((r / 2) % 2 == 0 || h == 1) ? 1 : -1;
          ch.push_back({hd, k});
        }
      }
      l_choice.push_back(ch);
    }
    // the cartesian product of the choices
    std::vector<size_t> idx(g.size(), 0);
    std::vector<size_t> sizes;
    for (auto const &ch : l_choice) {
      sizes.push_back(ch.size());
    }
    do {
      LocalSymbol sym;
      for (size_t i = 0; i < g.size(); i++) {
        auto const &c = l_choice[i][idx[i]];
        sym.blocks.push_back({g[i][0], g[i][1], c[0]});
        if (dyadic) {
          sym.norms.push_back(c[1]);
        }
      }
      add_unique(sym);
    } while (HermNextProductIndex(idx, sizes));
  }
  return res;
}

// A relevant prime of K_0 for the listing.
template <typename Tint> struct HermGeneraPrime {
  Tint ell;
  std::vector<PrimeIdeal<Tint>> l_prime;
  HermK0Prime<Tint> p;
  // always written (over 2 or ramified)
  bool always;
  std::vector<LocalSymbol> l_local;
};

/*
  The genera. primes: the relevant primes of K_0 with their bounds (a prime
  not given has the bounds (0, 0, 0): unimodular); n_odd_signature: the
  number of real places with an odd number of negative entries;
  prime_cache: the prime ideals above each ell and their local data, kept
  from call to call (HermGeneraEllCache).
 */
template <typename T, typename Tint>
std::vector<std::string>
HermitianGenera(NumberFieldOrder<T, Tint> const &ord, int m,
                std::vector<std::pair<Tint, std::map<size_t, HermGeneraBounds>>> const &l_bound,
                int n_odd_signature,
                HermGeneraPrimeCache<Tint> &prime_cache,
                [[maybe_unused]] std::ostream &os) {
  std::vector<HermGeneraPrime<Tint>> l_p;
  for (auto const &[ell, bmap] : l_bound) {
    auto iter_p = prime_cache.find(ell);
    if (iter_p == prime_cache.end()) {
      HermGeneraEllCache<Tint> ec{PrimeIdealsAbove(ord, ell), {}};
      iter_p = prime_cache.emplace(ell, std::move(ec)).first;
    }
    std::vector<PrimeIdeal<Tint>> const &l_prime = iter_p->second.l_prime;
    for (auto const &p : HermK0PrimesAbove(ord, l_prime)) {
      HermGeneraBounds bd{0, 0, 0};
      auto iter = bmap.find(p.i_P);
      if (iter != bmap.end()) {
        bd = iter->second;
      }
      HermGeneraPrime<Tint> gp;
      gp.ell = ell;
      gp.l_prime = l_prime;
      gp.p = p;
      gp.always = (ell == 2) || p.type == PrimeIdealType::Ramified;
      gp.l_local = HermLocalGenera(ord, iter_p->second, p.i_P, m, bd);
#ifdef DEBUG_HERMITIAN_GENERA
      os << "HERMGENERA: at " << p.name << ", " << gp.l_local.size()
         << " local genera\n";
#endif
      if (gp.l_local.empty()) {
        return {};
      }
      l_p.push_back(gp);
    }
  }
  LocalSymbol unimod;
  unimod.blocks.push_back({0, m, 1});
  std::vector<std::string> res;
  std::vector<size_t> idx(l_p.size(), 0);
  std::vector<size_t> sizes;
  for (auto const &gp : l_p) {
    sizes.push_back(gp.l_local.size());
  }
  do {
    int n_non_norm = n_odd_signature;
    for (size_t i = 0; i < l_p.size(); i++) {
      LocalSymbol const &sym = l_p[i].l_local[idx[i]];
      if (l_p[i].p.type != PrimeIdealType::Split && sym.det() == -1) {
        n_non_norm++;
      }
    }
    if (n_non_norm % 2 == 0) {
      OrderGenusSymbol<Tint> G;
      G.m = m;
      for (size_t i = 0; i < l_p.size(); i++) {
        LocalSymbol const &sym = l_p[i].l_local[idx[i]];
        if (l_p[i].always || !(sym == unimod)) {
          G.entries.push_back({l_p[i].ell, l_p[i].p.name, sym});
        }
      }
      res.push_back(OrderGenusSymbolString(G));
    }
  } while (HermNextProductIndex(idx, sizes));
  return res;
}

// The same, the prime ideals computed for this call only.
template <typename T, typename Tint>
std::vector<std::string>
HermitianGenera(NumberFieldOrder<T, Tint> const &ord, int m,
                std::vector<std::pair<Tint, std::map<size_t, HermGeneraBounds>>> const &l_bound,
                int n_odd_signature, std::ostream &os) {
  HermGeneraPrimeCache<Tint> prime_cache;
  return HermitianGenera(ord, m, l_bound, n_odd_signature, prime_cache, os);
}

/*
  The comparison of genus symbols written differently (another program's
  output): a symbol as its local symbols by prime of K_0, and the
  equivalence of two genera, prime by prime (HermLocalSymbolEquivalent), a
  prime absent from a symbol being unimodular.
 */
template <typename T, typename Tint>
std::map<HermK0Ref<Tint>, LocalSymbol>
HermGenusLocalMap(HermPrimeCache<T, Tint> &cache, std::string const &str,
                  int &m) {
  HermSymbolInput<T, Tint> input = ParseHermSymbol<T, Tint>(str);
  m = input.m;
  std::map<HermK0Ref<Tint>, LocalSymbol> res;
  for (size_t i = 0; i < input.l_ell.size(); i++) {
    res[HermResolvePrime(cache, input.l_ell[i], input.l_elt[i])] =
        input.l_sym[i];
  }
  HermCheckDyadicNorms(cache, res, str);
  return res;
}

template <typename T, typename Tint>
bool HermGenusEquivalent(HermPrimeCache<T, Tint> &cache, int m,
                         std::map<HermK0Ref<Tint>, LocalSymbol> const &a,
                         std::map<HermK0Ref<Tint>, LocalSymbol> const &b) {
  LocalSymbol unimod;
  unimod.blocks.push_back({0, m, 1});
  std::set<HermK0Ref<Tint>> keys;
  for (auto const &kv : a) {
    keys.insert(kv.first);
  }
  for (auto const &kv : b) {
    keys.insert(kv.first);
  }
  for (auto const &ref : keys) {
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ref.ell);
    bool ramified = l_prime[ref.i_P].type == PrimeIdealType::Ramified;
    bool dyadic = ramified && ref.ell == 2;
    int e = dyadic ? HermDifferentVal(*cache.ord, l_prime, ref.i_P) : 0;
    auto ia = a.find(ref);
    auto ib = b.find(ref);
    LocalSymbol const &sa = (ia == a.end()) ? unimod : ia->second;
    LocalSymbol const &sb = (ib == b.end()) ? unimod : ib->second;
    if (!HermLocalSymbolEquivalent(sa, sb, ramified, dyadic, e)) {
      return false;
    }
  }
  return true;
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENERA_H_
// clang-format on
