// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SYMMETRICORBITCOUNTING_H_
#define SRC_GENERA_SYMMETRICORBITCOUNTING_H_

// clang-format off
#include "CheckedArithmetic.h"
#include "SiegelSeries.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "hash_functions.h"
#include "ArithmeticFunctions.h"
#include <algorithm>
#include <cstdint>
#include <functional>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_SYMMETRIC_ORBIT_COUNTING
#endif

//
// Counting for several non-unit columns: orbit class functions on Sym_j
//

/*
  N_k(Sigma) = #{X in M_{n x j}(Z/p^k) : X^t C X = Sigma}, C = diag(c_1, ...,
  c_n), for p odd. X -> X g (g in GL_j(Z/p^k)) is a bijection between the
  solutions for Sigma and for g^t Sigma g, so the distribution of X^t C X is
  a class function on the GL_j-orbits of Sym_j(Z/p^k). An orbit is given by
  its Jordan invariants: for every level v < k the number of diagonal
  entries p^v u of a diagonalization and the Legendre symbol of the product
  of their units; the entries of level >= k are 0. Adding a row x of
  coefficient c adds c x x^t, so
      new[C] = sum_A H_c[C][A] old[A],
      H_c[C][A] = #{x in (Z/p^k)^j : Sigma_C - c x x^t in orbit A},
  with Sigma_C a fixed element of the orbit C. H_c is counted once per
  (p, k, j, class of c) by running over x, which costs p^{kj} times the
  number of orbits; beyond a budget the counting declines.

  References:
  - Y. Kitaoka, Arithmetic of Quadratic Forms, Cambridge Tracts in Math. 106,
    Cambridge University Press, 1993. (Section 5.3: Jordan decompositions;
    Section 5.6: the local densities)
 */

// The Jordan invariants of a symmetric j x j matrix modulo p^k, p odd, as a
// key: for v = 0, ..., k-1 the pair (count, Legendre symbol of the product),
// then the number of entries of level >= k.
inline std::vector<int> SymmetricOrbitKey(std::vector<T_residue> a, int j,
                                          T_small_prime p, int k,
                                          T_residue mod) {
  PrimeField const F_p{p};
  ResidueRing const R_mod{mod};
  auto val = [&](T_residue x) -> int {
    x %= mod;
    if (x == 0) {
      return k;
    }
    return IntegerValuation(x, p);
  };
  std::vector<int> count(k + 1, 0);
  std::vector<T_residue> prod(k, 1);
  std::vector<bool> active(j, true);
  int n_active = j;
  while (n_active > 0) {
    // the entry of minimal valuation, a diagonal one if possible
    int best_i = -1, best_j = -1, best_v = k + 1;
    bool best_diag = false;
    for (int r = 0; r < j; r++) {
      if (!active[r]) {
        continue;
      }
      for (int c = r; c < j; c++) {
        if (!active[c]) {
          continue;
        }
        int v = val(a[r * j + c]);
        bool diag = (r == c);
        if (v < best_v || (v == best_v && diag && !best_diag)) {
          best_v = v;
          best_i = r;
          best_j = c;
          best_diag = diag;
        }
      }
    }
    if (best_v >= k) {
      count[k] += n_active;
      break;
    }
    int i0 = best_i;
    if (!best_diag) {
      // make the diagonal entry (i0, i0) of minimal valuation: add row and
      // column best_j to row and column i0
      int j0 = best_j;
      for (int c = 0; c < j; c++) {
        a[i0 * j + c] = EAdd(a[i0 * j + c], a[j0 * j + c], R_mod);
      }
      for (int r = 0; r < j; r++) {
        a[r * j + i0] = EAdd(a[r * j + i0], a[r * j + j0], R_mod);
      }
    }
    T_residue piv = a[i0 * j + i0] % mod;
    int v = val(piv);
    T_residue pv = CheckedPow<T_residue>(p, v);
    T_residue u = piv / pv;
    T_residue u_inv = EInv(u, R_mod);
    // the Schur complement: a_rs <- a_rs - (a_ri / a_ii) a_is
    for (int r = 0; r < j; r++) {
      if (!active[r] || r == i0) {
        continue;
      }
      T_residue ari = a[r * j + i0] % mod;
      T_residue f = EMul(ari / pv, u_inv, R_mod);
      for (int c = 0; c < j; c++) {
        if (!active[c] || c == i0) {
          continue;
        }
        a[r * j + c] = ESub(a[r * j + c], EMul(f, a[i0 * j + c], R_mod), R_mod);
      }
    }
    count[v]++;
    prod[v] = EMul(prod[v], u % p, F_p);
    active[i0] = false;
    n_active--;
  }
  std::vector<int> key;
  for (int v = 0; v < k; v++) {
    key.push_back(count[v]);
    key.push_back(count[v] > 0 ? ResKronecker(prod[v], p) : 0);
  }
  key.push_back(count[k]);
  return key;
}

// The class (e, u) of a coefficient c = p^e u modulo p^k.
struct SymmetricCoefficientClass {
  int e;
  T_residue u;
  bool operator==(SymmetricCoefficientClass const &) const = default;
};

struct SymmetricCoefficientClassHash {
  size_t operator()(SymmetricCoefficientClass const &c) const {
    size_t h = std::hash<T_residue>()(c.u);
    return h ^ (std::hash<int>()(c.e) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
  }
};

struct SymmetricOrbits {
  T_small_prime p;
  int k;
  int j;
  T_residue mod;
  std::unordered_map<std::vector<int>, int> index;
  std::vector<std::vector<T_residue>> rep;
  // H[class of c][C][A], keyed by the class of c: the numbers of vectors
  std::unordered_map<SymmetricCoefficientClass,
                     std::vector<std::vector<int64_t>>,
                     SymmetricCoefficientClassHash>
      H;
  int n_orbit() const { return UniversalScalarConversion<int, size_t>(rep.size()); }
};

// All the orbits, with a diagonal representative of each.
inline SymmetricOrbits BuildSymmetricOrbits(T_small_prime p, int k, int j) {
  SymmetricOrbits so;
  so.p = p;
  so.k = k;
  so.j = j;
  so.mod = CheckedPow<T_residue>(p, k);
  T_residue nonres = ResLeastNonResidue(p);
  // the levels of the j diagonal entries, non-decreasing, level k for 0
  std::vector<int> levels(j, 0);
  std::function<void(int, int)> rec = [&](int pos, int min_level) -> void {
    if (pos == j) {
      // the levels present, and a choice of Legendre symbol for each
      std::vector<int> present;
      for (int v = 0; v < k; v++) {
        if (std::count(levels.begin(), levels.end(), v) > 0) {
          present.push_back(v);
        }
      }
      int n_present = UniversalScalarConversion<int, size_t>(present.size());
      if (n_present >= 64) {
        std::cerr << "SYMORB: the 2^" << n_present
                  << " choices of Legendre symbols of the levels are not done\n";
        throw TerminalException{1};
      }
      for (uint64_t mask = 0; mask < (uint64_t(1) << n_present); mask++) {
        std::vector<T_residue> M(j * j, 0);
        for (int ip = 0; ip < n_present; ip++) {
          int v = present[ip];
          bool minus = ((mask >> ip) & 1) != 0;
          int last = -1;
          for (int e = 0; e < j; e++) {
            if (levels[e] == v) {
              M[e * j + e] = CheckedPow<T_residue>(p, v);
              last = e;
            }
          }
          if (minus) {
            M[last * j + last] = EMul(CheckedPow<T_residue>(p, v), nonres, ResidueRing{so.mod});
          }
        }
        std::vector<int> key = SymmetricOrbitKey(M, j, p, k, so.mod);
        if (so.index.count(key) == 0) {
          so.index[key] = so.n_orbit();
          so.rep.push_back(M);
        }
      }
      return;
    }
    for (int v = min_level; v <= k; v++) {
      levels[pos] = v;
      rec(pos + 1, v);
    }
  };
  rec(0, 0);
  return so;
}

// H_c for the class (e, u) of a coefficient c = p^e u.
inline std::vector<std::vector<int64_t>> const &
SymmetricOrbitTransitions(SymmetricOrbits &so, int e, T_residue u) {
  SymmetricCoefficientClass key{e, u};
  auto iter = so.H.find(key);
  if (iter != so.H.end()) {
    return iter->second;
  }
  int j = so.j;
  T_residue mod = so.mod;
  ResidueRing const R_mod{mod};
  T_residue c = (e >= so.k) ? 0 : EMul(CheckedPow<T_residue>(so.p, e), u, R_mod);
  int no = so.n_orbit();
  std::vector<std::vector<int64_t>> H(no, std::vector<int64_t>(no, 0));
  std::vector<T_residue> x(j, 0);
  uint64_t n_vec = CheckedPow<uint64_t>(mod, j);
  for (int C = 0; C < no; C++) {
    std::vector<T_residue> const &SC = so.rep[C];
    for (uint64_t idx = 0; idx < n_vec; idx++) {
      uint64_t w = idx;
      for (int i = 0; i < j; i++) {
        x[i] = w % mod;
        w /= mod;
      }
      std::vector<T_residue> M = SC;
      if (c != 0) {
        for (int r = 0; r < j; r++) {
          T_residue cx = EMul(c, x[r], R_mod);
          for (int s = 0; s < j; s++) {
            M[r * j + s] = ESub(M[r * j + s], EMul(cx, x[s], R_mod), R_mod);
          }
        }
      }
      auto it = so.index.find(SymmetricOrbitKey(M, j, so.p, so.k, mod));
#ifdef SANITY_CHECK_SYMMETRIC_ORBIT_COUNTING
      if (it == so.index.end()) {
        std::cerr << "LDBP: a symmetric matrix outside the listed orbits\n";
        throw TerminalException{1};
      }
#endif
      H[C][it->second]++;
    }
  }
  return so.H.emplace(key, std::move(H)).first->second;
}

// The orbit tables, one per (p, k, j), filled lazily and shared by all the
// counts of a computation.
struct SymmetricOrbitsKey {
  T_small_prime p;
  int k;
  int j;
  bool operator==(SymmetricOrbitsKey const &) const = default;
};

struct SymmetricOrbitsKeyHash {
  size_t operator()(SymmetricOrbitsKey const &key) const {
    size_t seed = std::hash<T_small_prime>()(key.p);
    hash_utils::hash_combine(seed, std::hash<int>()(key.k));
    hash_utils::hash_combine(seed, std::hash<int>()(key.j));
    return seed;
  }
};

// The values are looked up, never visited in an order: hash tables. The
// references returned stay valid when the table grows.
struct SymmetricOrbitsCache {
  std::unordered_map<SymmetricOrbitsKey, SymmetricOrbits,
                     SymmetricOrbitsKeyHash>
      map;
  SymmetricOrbits &get(T_small_prime p, int k, int j) {
    SymmetricOrbitsKey key{p, k, j};
    auto iter = map.find(key);
    if (iter != map.end()) {
      return iter->second;
    }
    return map.emplace(key, BuildSymmetricOrbits(p, k, j)).first->second;
  }
};

// clang-format off
#endif  // SRC_GENERA_SYMMETRICORBITCOUNTING_H_
// clang-format on
