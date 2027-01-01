// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICGENUSSEED_H_
#define SRC_GENERA_QUADRATICGENUSSEED_H_

// clang-format off
#include "QuadraticGenera.h"
#include "HermitianGenusSeed.h"
#include <cstdint>
#include <optional>
#include <algorithm>
#include <functional>
#include <set>
#include <unordered_map>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_GENUS_SEED
#endif

#ifdef DEBUG
# define DEBUG_QUADRATIC_GENUS_SEED
#endif

/*
  A lattice in a genus of quadratic lattices over a number field K
  (QuadraticGenera.h), as representative(G) of Hecke.jl.

  1. The space. The genus gives d (its determinant modulo the squares), the
     Hasse invariants h_P at the primes of S (1 at the others) and the
     numbers n_v of negative entries at the real places. The space is
     diag(a_1, ..., a_{m-2}, x, x delta), delta = d a_1 ... a_{m-2} (d
     divided by a_1 ... a_{m-2} up to a square), the a_i in O_K with
     a_i < 0 at v exactly for i <= k_v = min(n_v, m - 2). The binary part
     <x, x delta> has the determinant delta, its Hasse invariant is (x,
     -delta), and the Hasse invariant of the sum is h1 (D1, delta) (x,
     -delta), h1 that of the a_i and D1 their product. So x must have (x,
     -delta)_P = t_P = h_P h1_P (D1, delta)_P at every prime P (O'Meara
     71:19 gives such an x when the t_P are 1 for almost all P, their
     product with the real ones is 1, and t_P = 1 where -delta is a square),
     and the signs of the binary part at the real places. The a_i are the
     smallest elements of O_K with their signs (short vectors of the trace
     form), the last one being changed until the binary part exists
     locally: t_P = 1 wherever -delta is a local square. Then x is searched
     among the short vectors, its conditions being checked at the primes of
     S, above 2, of d, of the a_i and of x. Rank 1 is the space <d>, rank 2
     the binary part alone.
  2. The lattice: OrderSeedFromSpace (HermitianGenusSeed.h), a maximal
     lattice of O_K^m for the norm O_K, then the descent prime by prime to
     the local symbols of the genus, with at the primes outside S that it
     treats the unimodular symbol of determinant class that of d.

  References:
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (63:23, 72:1, the spaces; 71:19, the Hilbert symbols
    with prescribed values; 91:2, the maximal lattices)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (QuadForm/Quad/Genus.jl: representative,
    _quadratic_form_with_invariants)
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Algorithms 3.5.4-3.5.7)
 */

// The places of S and, on demand, those of the odd primes outside S.
template <typename T, typename Tint> struct QuadSeedPlaces {
  std::reference_wrapper<QuadGeneraGlobalData<T, Tint>> gd;
  std::unordered_map<QuadGeneraPrimeKey<Tint>, QuadGeneraPlace<T, Tint>> extra;
  QuadGeneraPlace<T, Tint> &at(Tint const &ell, size_t k) {
    for (auto &pl : gd.get().places) {
      if (pl.ell == ell && pl.i_P == k) {
        return pl;
      }
    }
    auto iter = extra.find({ell, k});
    if (iter == extra.end()) {
      std::vector<PrimeIdeal<Tint>> const &l_prime = gd.get().above(ell);
      iter = extra
                 .emplace(QuadGeneraPrimeKey<Tint>{ell, k},
                          QuadGeneraOddPlace<T, Tint>(ell, k, l_prime[k].name,
                                                      0, 0, l_prime[k].f))
                 .first;
    }
    return iter->second;
  }
  uint64_t bits(Tint const &ell, size_t k, MyVector<Tint> const &y) {
    return QuadGeneraPlaceBits(gd.get(), at(ell, k),
                               UniversalVectorConversion<T, Tint>(y));
  }
  int hilbert(Tint const &ell, size_t k, MyVector<Tint> const &y1,
              MyVector<Tint> const &y2) {
    return QuadGeneraPlaceHilbert(at(ell, k), bits(ell, k, y1),
                                  bits(ell, k, y2));
  }
  // the primes above the rational primes of the norm of y, or nothing when
  // one is beyond 2^QUAD_GENERA_MAX_PRIME_BITS (QuadGeneraNormPrimes)
  std::optional<std::set<QuadGeneraPrimeKey<Tint>>>
  primes_of(MyVector<Tint> const &y) {
    Tint limit = QuadGeneraPrimeLimit<Tint>();
    std::set<QuadGeneraPrimeKey<Tint>> res;
    for (Tint const &ell : QuadGeneraNormPrimes(gd.get().ord.get(), y)) {
      if (ell > limit) {
        return {};
      }
      std::vector<PrimeIdeal<Tint>> const &l_prime = gd.get().above(ell);
      for (size_t k = 0; k < l_prime.size(); k++) {
        res.insert({ell, k});
      }
    }
    return res;
  }
};

/*
  The elements y of O_K by increasing Tr(y^2) (by the search form of the
  order for a field with a complex place), each with -y, until f(y)
  returns true.
 */
template <typename T, typename Tint, typename F>
void QuadSeedSearch(NumberFieldOrder<T, Tint> const &ord, F f,
                    std::ostream &os) {
  MyMatrix<T> Q = UniversalMatrixConversion<T, Tint>(ord.search_form());
  T prev(0);
  T bound = UniversalScalarConversion<T, int>(4 * ord.deg);
  bool stop = false;
#ifdef SANITY_CHECK_QUADRATIC_GENUS_SEED
  size_t n_round = 0;
#endif
  while (!stop) {
    // the shell prev < Tr(y^2) <= bound, sorted by the norm (the
    // enumeration does not list it in order), then by the coordinates
    struct ShellElement {
      T norm;
      MyVector<Tint> y;
    };
    std::vector<ShellElement> shell;
    auto f_ins = [&](MyVector<Tint> const &y, T const &norm) -> bool {
      if (norm > prev) {
        shell.push_back({norm, y});
      }
      return true;
    };
    computeLevel_GramMat_f<T, Tint>(Q, bound, f_ins, os);
    std::sort(shell.begin(), shell.end(),
              [](ShellElement const &a, ShellElement const &b) {
                if (a.norm != b.norm) {
                  return a.norm < b.norm;
                }
                return std::lexicographical_compare(
                    a.y.data(), a.y.data() + a.y.size(),
                    b.y.data(), b.y.data() + b.y.size());
              });
    for (auto const &[norm, y] : shell) {
      if (f(y) || f(MyVector<Tint>(-y))) {
        stop = true;
        break;
      }
    }
    prev = bound;
    bound *= 2;
#ifdef SANITY_CHECK_QUADRATIC_GENUS_SEED
    n_round++;
    if (!stop && n_round > QUAD_GENERA_MAX_SEARCH_ROUNDS) {
      std::cerr << "QSEED: no element found after " << n_round
                << " rounds of the search\n";
      throw TerminalException{1};
    }
#endif
  }
}

/*
  The diagonal entries (on e) of a space of the genus G: rank m, the real
  places with negatives[v] negative entries.
 */
template <typename T, typename Tint>
std::vector<MyVector<Tint>>
QuadSeedSpace(QuadGeneraGlobalData<T, Tint> &gd, QuadGenus<Tint> const &G,
              std::vector<int> const &negatives, std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = gd.ord.get();
  int m = G.sym.m;
  size_t n_real = gd.signs.n_real();
  QuadSeedPlaces<T, Tint> pls{std::ref(gd), {}};
  MyVector<Tint> d = QuadGeneraProduct(gd, G.d_comb);
  if (m == 1) {
    return {d};
  }
  // the Hasse invariants at S
  std::unordered_map<QuadGeneraPrimeKey<Tint>, int> hasse_S;
  for (auto const &pl : gd.places) {
    for (auto const &e : G.sym.entries) {
      if (e.ell == pl.ell && e.name == pl.name) {
        hasse_S[{pl.ell, pl.i_P}] = QuadGeneraClassOfSymbol(pl, e.sym).hasse;
      }
    }
  }
  auto sign_ok = [&](MyVector<Tint> const &y,
                     std::vector<int> const &want) -> bool {
    std::vector<bool> neg =
        gd.signs.negative(ord.to_theta(UniversalVectorConversion<T, Tint>(y)));
    for (size_t v = 0; v < n_real; v++) {
      if (want[v] != 2 && neg[v] != (want[v] == 1)) {
        return false;
      }
    }
    return true;
  };
  // the primes of d (those of the y_i of its combination)
  std::set<QuadGeneraPrimeKey<Tint>> base_primes;
  for (auto const &pl : gd.places) {
    base_primes.insert({pl.ell, pl.i_P});
  }
  for (size_t i = 0; i < gd.l_y.size(); i++) {
    if (G.d_comb.get(i)) {
      std::optional<std::set<QuadGeneraPrimeKey<Tint>>> opt = pls.primes_of(gd.l_y[i]);
#ifdef SANITY_CHECK_QUADRATIC_GENUS_SEED
      if (!opt) {
        std::cerr << "QSEED: an element of d has a prime above 2^31\n";
        throw TerminalException{1};
      }
#endif
      base_primes.insert(opt->begin(), opt->end());
    }
  }
  std::vector<int> k_v(n_real);
  for (size_t v = 0; v < n_real; v++) {
    k_v[v] = std::min(negatives[v], m - 2);
  }
  // the signs wanted for a_i (1 negative, 0 positive)
  auto pattern = [&](int i) -> std::vector<int> {
    std::vector<int> want(n_real);
    for (size_t v = 0; v < n_real; v++) {
      want[v] = (i < k_v[v]) ? 1 : 0;
    }
    return want;
  };
  auto first_with = [&](std::vector<int> const &want) -> MyVector<Tint> {
    MyVector<Tint> res;
    QuadSeedSearch(ord, [&](MyVector<Tint> const &y) -> bool {
      if (sign_ok(y, want)) {
        res = y;
        return true;
      }
      return false;
    }, os);
    return res;
  };
  std::vector<MyVector<Tint>> l_a;
  for (int i = 0; i + 1 < m - 2; i++) {
    l_a.push_back(first_with(pattern(i)));
  }
  // the binary part: the signs of x (2 free) and the targets t_P
  std::vector<int> want_x(n_real);
  for (size_t v = 0; v < n_real; v++) {
    int np = negatives[v] - k_v[v];
    want_x[v] = (np == 0) ? 0 : (np == 2 ? 1 : 2);
  }
  std::optional<std::vector<MyVector<Tint>>> result;
  auto try_last = [&](std::optional<MyVector<Tint>> const &a_last) -> bool {
    std::vector<MyVector<Tint>> l_full = l_a;
    if (a_last) {
      l_full.push_back(*a_last);
    }
    std::set<QuadGeneraPrimeKey<Tint>> l_P = base_primes;
    MyVector<Tint> D1 = EOne(ord);
    for (auto const &a : l_full) {
      std::optional<std::set<QuadGeneraPrimeKey<Tint>>> opt = pls.primes_of(a);
      if (!opt) {
        return false;
      }
      l_P.insert(opt->begin(), opt->end());
      D1 = EMul(D1, a, ord);
    }
    MyVector<Tint> delta = EMul(d, D1, ord);
    MyVector<Tint> mdelta = -delta;
    std::unordered_map<QuadGeneraPrimeKey<Tint>, int> t_P;
    for (auto const &[ell, k] : l_P) {
      auto iter_h = hasse_S.find({ell, k});
      int t = (iter_h == hasse_S.end()) ? 1 : iter_h->second;
      for (size_t i = 0; i < l_full.size(); i++) {
        for (size_t j = i + 1; j < l_full.size(); j++) {
          t *= pls.hilbert(ell, k, l_full[i], l_full[j]);
        }
      }
      t *= pls.hilbert(ell, k, D1, delta);
      if (t == -1 && pls.bits(ell, k, mdelta) == 0) {
        // -delta is a local square: no binary part
        return false;
      }
      t_P[{ell, k}] = t;
    }
    std::optional<MyVector<Tint>> opt_x;
    QuadSeedSearch(ord, [&](MyVector<Tint> const &x) -> bool {
      if (!sign_ok(x, want_x)) {
        return false;
      }
      std::optional<std::set<QuadGeneraPrimeKey<Tint>>> opt = pls.primes_of(x);
      if (!opt) {
        return false;
      }
      std::set<QuadGeneraPrimeKey<Tint>> l_Q = l_P;
      l_Q.insert(opt->begin(), opt->end());
      for (auto const &[ell, k] : l_Q) {
        auto iter = t_P.find({ell, k});
        int t = (iter == t_P.end()) ? 1 : iter->second;
        if (pls.hilbert(ell, k, x, mdelta) != t) {
          return false;
        }
      }
      opt_x = x;
      return true;
    }, os);
    l_full.push_back(*opt_x);
    l_full.push_back(EMul(*opt_x, delta, ord));
    result = l_full;
    return true;
  };
  if (m == 2) {
    try_last({});
  } else {
    std::vector<int> want = pattern(m - 3);
    QuadSeedSearch(ord, [&](MyVector<Tint> const &y) -> bool {
      return sign_ok(y, want) && try_last(y);
    }, os);
  }
#ifdef SANITY_CHECK_QUADRATIC_GENUS_SEED
  if (!result) {
    std::cerr << "QSEED: no space of the genus found\n";
    throw TerminalException{1};
  }
#endif
  return *result;
}

/*
  A lattice of the genus G (QuadraticGenera.h), with gd the data of K and S
  of the genera.
 */
template <typename T, typename Tint>
HermSeed<T, Tint> QuadSeedOfGenus(QuadGeneraGlobalData<T, Tint> &gd,
                                  QuadGenus<Tint> const &G,
                                  std::vector<int> const &negatives,
                                  std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = gd.ord.get();
  int m = G.sym.m;
  int deg = ord.deg;
  std::vector<MyVector<Tint>> l_diag = QuadSeedSpace(gd, G, negatives, os);
  std::vector<MyMatrix<T>> h(deg, ZeroMatrix<T>(m, m));
  for (int i = 0; i < m; i++) {
    MyVector<T> a_th = ord.basis_theta.transpose() *
                       UniversalVectorConversion<T, Tint>(l_diag[i]);
    for (int k = 0; k < deg; k++) {
      h[k](i, i) = a_th(k);
    }
  }
#ifdef DEBUG_QUADRATIC_GENUS_SEED
  os << "QSEED: the space diag(";
  for (int i = 0; i < m; i++) {
    os << (i > 0 ? ", " : "") << StringVector(l_diag[i]);
  }
  os << ") on e\n";
#endif
  // the target symbols: those of G, and at the other primes above 2 det
  // of the trace form or above the primes of G the unimodular one of the
  // determinant class of d
  HermPrimeCache<T, Tint> cache(ord);
  std::unordered_map<HermK0Ref<Tint>, LocalSymbol> target;
  for (auto const &e : G.sym.entries) {
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(e.ell);
    std::vector<HermK0Prime<Tint>> l_k0 = HermK0PrimesAbove(ord, l_prime);
    for (size_t k = 0; k < l_k0.size(); k++) {
      if (l_k0[k].name == e.name) {
        target[{e.ell, k}] = e.sym;
      }
    }
  }
  RealifiedRing<T, Tint> ring = NumberFieldOrderRealifiedRing<T, Tint>(ord, m, h);
  MyVector<T> d_T = UniversalVectorConversion<T, Tint>(QuadGeneraProduct(gd, G.d_comb));
  // the descent treats every prime above the rational primes of the keys
  std::set<Tint> l_ell;
  for (Tint const &ell : OddPrimeDivisors(T_abs(DeterminantMat(ring.B)))) {
    l_ell.insert(ell);
  }
  for (auto const &e : G.sym.entries) {
    if (e.ell != 2) {
      l_ell.insert(e.ell);
    }
  }
  for (Tint const &ell : l_ell) {
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell);
    for (size_t k = 0; k < l_prime.size(); k++) {
      if (target.count({ell, k}) == 0) {
        LocalSymbol sym;
        sym.blocks.push_back({0, m, HermLocalNormClass(ord, l_prime, k, d_T)});
        target[{ell, k}] = sym;
      }
    }
  }
  std::optional<HermSeed<T, Tint>> opt_seed =
      OrderSeedFromSpace<T, Tint>(ord, cache, m, h, target, os);
#ifdef SANITY_CHECK_QUADRATIC_GENUS_SEED
  // G is a genus of QuadraticGenera.h, which has lattices
  if (!opt_seed) {
    std::cerr << "QSEED: the descent finds no lattice of the genus\n";
    throw TerminalException{1};
  }
#endif
  return *opt_seed;
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICGENUSSEED_H_
// clang-format on
