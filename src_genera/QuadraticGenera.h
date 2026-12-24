// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICGENERA_H_
#define SRC_GENERA_QUADRATICGENERA_H_

// clang-format off
#include "QuadraticLocalGenera.h"
#include "HermitianGenusSymbol.h"
#include "PolynomialRealRoots.h"
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_GENERA
#endif

#ifdef DEBUG
# define DEBUG_QUADRATIC_GENERA
#endif

/*
  The genera of quadratic lattices over a totally real field K of rank m,
  of a given determinant ideal and with given signatures (the number n_i of
  negative entries at each real place), as Hecke.jl's quadratic_genera.

  Let S be the primes over 2 and those dividing the determinant, and Sigma
  the places of S and the real places. A genus is a local genus at each P
  of S (QuadraticLocalGenera.h), the lattice being unimodular elsewhere.
  Such a choice is the genus of a lattice iff (O'Meara 63:23, 72:1, 81:14)
  there is a d in K^* with
  * the class of the determinant of the local genus at each P of S;
  * the sign (-1)^{n_i} at the i-th real place;
  * an even valuation at the primes outside S (where the lattice is
    unimodular);
  and the Hasse invariants satisfy the product formula, the Hasse invariant
  at the i-th real place being (-1)^{n_i (n_i - 1) / 2} and 1 at the
  primes outside S.

  The second condition asks whether a vector t of the F_2-space V = sum over
  Sigma of K_v^* / K_v^*2 is in the image W of the group G_S of the y in
  K^* / K^*2 of even valuation outside S. By the Poitou-Tate duality for
  mu_2, W is a maximal isotropic subspace of V for the sum of the local
  Hilbert pairings (Sigma contains the primes over 2 and the real places),
  so dim W = dim V / 2, dim V being the sum of the dimensions [K_P : Q_2] +
  2 at the dyadic primes, 2 at the odd ones and 1 at the real places. W is
  found without the class group or the units: the elements y of O_K by
  increasing Tr(y^2) (short vectors of the trace form), each with its
  vector of the parities of v_Q(y) at the primes Q outside S dividing its
  norm and its image in V, are reduced over F_2 with the parities first;
  the reduced vectors of zero parities span a subspace of W, which is W once
  its dimension is dim V / 2.

  The local square classes: at a dyadic P the bits of DyadicSquareClasses
  (QuadraticDyadicSymbol.h); at an odd P the parity of v_P and the class of
  the unit part y / pi^v (HermLocalNormClass, the convention of the signs of
  the blocks); at a real place the sign, from a rational approximation of
  the roots of the polynomial of theta in increasing order, refined until a
  bound on the derivative certifies the sign.

  Hecke.jl lists the determinants d instead (with the class group and the
  units: _possible_determinants) and returns a genus once per d, and none in
  rank one (_check_global_quadratic_genus asks for a P of Hasse invariant
  -1 there).

  References:
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (63:23 and 72:1, the global spaces with given local
    completions; 71:19, the Hilbert reciprocity; 81:14, the lattices with
    given completions; 92:2 and 93:28, the local lattices)
  - J. Neukirch, A. Schmidt and K. Wingberg, Cohomology of Number Fields,
    2nd ed., Grundlehren 323, Springer, 2008. (Theorem 8.6.7, the
    Poitou-Tate exact sequence)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (QuadForm/Quad/Genus.jl: quadratic_genera,
    _check_global_quadratic_genus, _possible_determinants)
 */

// A vector of F_2 of any length, as words.
struct F2Vector {
  std::vector<uint64_t> w;
  bool get(size_t i) const {
    return (i / 64 < w.size()) && ((w[i / 64] >> (i % 64)) & 1);
  }
  void flip(size_t i) {
    if (i / 64 >= w.size()) {
      w.resize(i / 64 + 1, 0);
    }
    w[i / 64] ^= uint64_t(1) << (i % 64);
  }
  void add(F2Vector const &x) {
    if (x.w.size() > w.size()) {
      w.resize(x.w.size(), 0);
    }
    for (size_t k = 0; k < x.w.size(); k++) {
      w[k] ^= x.w[k];
    }
  }
  // the highest set bit, or nothing for zero
  std::optional<size_t> highest() const {
    for (size_t k = w.size(); k-- > 0;) {
      if (w[k] != 0) {
        return 64 * k + 63 - static_cast<size_t>(__builtin_clzll(w[k]));
      }
    }
    return {};
  }
};

/*
  A basis in echelon form of a subspace of F_2^N, each row with its own
  highest bit (its pivot), the rows by decreasing pivot. With the
  coordinates below dim_low and the others above, the rows of pivot below
  dim_low span the vectors of the subspace that vanish above it.
 */
struct F2Echelon {
  std::vector<F2Vector> rows;
  std::vector<size_t> pivots;
  void reduce(F2Vector &x) const {
    for (size_t k = 0; k < rows.size(); k++) {
      if (x.get(pivots[k])) {
        x.add(rows[k]);
      }
    }
  }
  // inserts x, returns whether the dimension grew
  bool insert(F2Vector x) {
    reduce(x);
    std::optional<size_t> h = x.highest();
    if (!h) {
      return false;
    }
    size_t pos = 0;
    while (pos < pivots.size() && pivots[pos] > *h) {
      pos++;
    }
    rows.insert(rows.begin() + static_cast<std::ptrdiff_t>(pos), std::move(x));
    pivots.insert(pivots.begin() + static_cast<std::ptrdiff_t>(pos), *h);
    return true;
  }
  size_t dim_below(size_t dim_low) const {
    size_t n = 0;
    for (size_t p : pivots) {
      if (p < dim_low) {
        n++;
      }
    }
    return n;
  }
};

/*
  The signs of the elements of K = Q(theta) at the real places, the roots
  theta_1 < ... < theta_n of the polynomial of theta: the approximations r_i
  within eps of theta_i, and the sign of g(theta_i) is that of g(r_i) when
  |g(r_i)| exceeds eps times a bound of |g'| on [r_i - eps, r_i + eps];
  otherwise eps is reduced.
 */
template <typename T> struct RealPlaceSigns {
  std::vector<T> poly;
  T eps;
  std::vector<T> roots;
  explicit RealPlaceSigns(NumberField<T> const &K) {
    using Tint = typename NumberField<T>::Tint;
    poly = UniversalStdVectorScalarConversion<T, Tint>(K.Phi);
    eps = T(1);
    for (int i = 0; i < 64; i++) {
      eps /= 2;
    }
    roots = real_roots_approximation(poly, eps);
  }
  size_t n_real() const { return roots.size(); }
  // the signs (true for negative) of the nonzero g
  std::vector<bool> negative(ElemE<T> const &g) {
    while (true) {
      std::vector<bool> res;
      for (T const &r : roots) {
        T val(0), dbound(0);
        T ar = T_abs(r) + eps;
        int len = static_cast<int>(g.size());
        for (int k = len - 1; k >= 0; k--) {
          val = val * r + g[k];
        }
        T pw(1);
        for (int k = 1; k < len; k++) {
          dbound += T(k) * T_abs(g[k]) * pw;
          pw *= ar;
        }
        if (!(T_abs(val) > dbound * eps)) {
          break;
        }
        res.push_back(val < 0);
      }
      if (res.size() == roots.size()) {
        return res;
      }
      for (int i = 0; i < 64; i++) {
        eps /= 2;
      }
      roots = real_roots_approximation(poly, eps);
    }
  }
};

// A place of S: the coordinates [offset, offset + dim) of V.
template <typename T, typename Tint> struct QuadGeneraPlace {
  Tint ell;
  size_t i_P;
  std::string name;
  int dv;
  size_t offset;
  size_t dim;
  // at a dyadic prime
  std::optional<QuadDyadicLocalData<T>> dyadic;
  // at an odd prime: whether (pi, pi) = (-1, pi) = -1, q = 3 mod 4
  bool hilbert_pi_pi;
};

// The Hilbert symbol at an odd prime of the classes (v, c) packed as v + 2c.
inline int QuadGeneraOddHilbert(bool hilbert_pi_pi, uint64_t x, uint64_t y) {
  uint64_t vx = x & 1, cx = (x >> 1) & 1, vy = y & 1, cy = (y >> 1) & 1;
  uint64_t par = (vx & vy & (hilbert_pi_pi ? 1 : 0)) ^ (cx & vy) ^ (cy & vx);
  return par ? -1 : 1;
}

// The class of a local genus: its determinant (the bits of its place) and
// its Hasse invariant.
struct QuadGeneraLocalClass {
  uint64_t det;
  int hasse;
};

template <typename T, typename Tint>
QuadGeneraLocalClass
QuadGeneraClassOfLocal(QuadGeneraPlace<T, Tint> &pl,
                       QuadLocalGenus<T> const &g) {
  if (pl.dyadic) {
    QuadDyadicData const &q = *g.sym.qdyadic;
    uint64_t det = 0;
    int hasse = 1;
    for (size_t i = 0; i < q.det_cls.size(); i++) {
      hasse *= q.hasse[i];
      for (size_t j = 0; j < i; j++) {
        hasse *= DyadicHilbert(q.sq, q.det_cls[j], q.det_cls[i]);
      }
      det ^= q.det_cls[i];
    }
#ifdef SANITY_CHECK_QUADRATIC_GENERA
    PrimeIdealLocal<T> &P = pl.dyadic->P;
    std::vector<ElemE<T>> D = DiagonalizeK(g.gram, P.K);
    ElemE<T> dd = EOne(P.K);
    for (auto const &x : D) {
      dd = EMul(dd, x, P.K);
    }
    if (HasseInvariantDyadic(D, P, P.F) != hasse ||
        DyadicSquareClassOf(dd, pl.dyadic->C, P) != det) {
      std::cerr << "QGEN: the Hasse invariant or the determinant of a dyadic "
                   "local genus differs from that of its Gram matrix\n";
      throw TerminalException{1};
    }
#endif
    return {det, hasse};
  }
  std::vector<uint64_t> entries;
  for (auto const &b : g.sym.blocks) {
    uint64_t v = static_cast<uint64_t>(b.scale % 2);
    for (int i = 0; i < b.rank; i++) {
      uint64_t c = (i == 0 && b.det == -1) ? 1 : 0;
      entries.push_back(v | (c << 1));
    }
  }
  uint64_t det = 0;
  int hasse = 1;
  for (size_t i = 0; i < entries.size(); i++) {
    for (size_t j = 0; j < i; j++) {
      hasse *= QuadGeneraOddHilbert(pl.hilbert_pi_pi, entries[j], entries[i]);
    }
    det ^= entries[i];
  }
  return {det, hasse};
}

/*
  The data of S and V: the places of S, the signs at the real places, and
  W, the image of G_S in V (the rows of the echelon form of pivot below
  dim_V).
 */
template <typename T, typename Tint> struct QuadGeneraGlobalData {
  NumberFieldOrder<T, Tint> const *ord;
  std::map<Tint, std::vector<PrimeIdeal<Tint>>> primes_above;
  std::vector<QuadGeneraPlace<T, Tint>> places;
  RealPlaceSigns<T> signs;
  size_t real_offset;
  size_t dim_V;
  F2Echelon W;
  std::vector<PrimeIdeal<Tint>> const &above(Tint const &ell) {
    auto iter = primes_above.find(ell);
    if (iter == primes_above.end()) {
      iter = primes_above.emplace(ell, PrimeIdealsAbove(*ord, ell)).first;
    }
    return iter->second;
  }
};

// The image in V of the nonzero y of O_K (coordinates on e).
template <typename T, typename Tint>
F2Vector QuadGeneraImage(QuadGeneraGlobalData<T, Tint> &gd,
                         MyVector<Tint> const &y) {
  NumberFieldOrder<T, Tint> const &ord = *gd.ord;
  MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
  F2Vector res;
  for (auto &pl : gd.places) {
    uint64_t bits;
    if (pl.dyadic) {
      QuadDyadicLocalData<T> &D = *pl.dyadic;
      MyVector<T> a = D.e_to_local.transpose() * y_T;
      ElemE<T> x(ord.deg, T(0));
      for (int k = 0; k < ord.deg; k++) {
        x[k] = a(k);
      }
      bits = DyadicSquareClassOf(x, D.C, D.P);
    } else {
      std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(pl.ell);
      int v = PrimeIdealVal(ord, l_prime[pl.i_P], y_T);
      int cls = HermLocalNormClass(ord, l_prime, pl.i_P, y_T);
      bits = static_cast<uint64_t>(v % 2 != 0) |
             (static_cast<uint64_t>(cls == -1) << 1);
    }
    for (size_t b = 0; b < pl.dim; b++) {
      if ((bits >> b) & 1) {
        res.flip(pl.offset + b);
      }
    }
  }
  std::vector<bool> neg = gd.signs.negative(ord.to_theta(y_T));
  for (size_t i = 0; i < neg.size(); i++) {
    if (neg[i]) {
      res.flip(gd.real_offset + i);
    }
  }
  return res;
}

// The sum of the local Hilbert pairings of two vectors of V.
template <typename T, typename Tint>
int QuadGeneraPairing(QuadGeneraGlobalData<T, Tint> const &gd,
                      F2Vector const &x, F2Vector const &y) {
  auto slot = [](F2Vector const &z, size_t off, size_t dim) -> uint64_t {
    uint64_t r = 0;
    for (size_t b = 0; b < dim; b++) {
      if (z.get(off + b)) {
        r |= uint64_t(1) << b;
      }
    }
    return r;
  };
  int res = 1;
  for (auto const &pl : gd.places) {
    uint64_t a = slot(x, pl.offset, pl.dim), b = slot(y, pl.offset, pl.dim);
    if (pl.dyadic) {
      res *= DyadicHilbert(pl.dyadic->C.data, a, b);
    } else {
      res *= QuadGeneraOddHilbert(pl.hilbert_pi_pi, a, b);
    }
  }
  for (size_t i = 0; i < gd.signs.n_real(); i++) {
    if (x.get(gd.real_offset + i) && y.get(gd.real_offset + i)) {
      res = -res;
    }
  }
  return res;
}

/*
  W, from the short vectors y of the trace form by increasing bound: the
  vector of y is its image in V, then at dim_V + j the parity of v_Q(y) for
  the j-th prime Q outside S met. A y whose norm has a prime factor above
  2^31 is skipped (its primes would need a residue field of that size; the
  other relations are enough).
 */
template <typename T, typename Tint>
void QuadGeneraComputeW(QuadGeneraGlobalData<T, Tint> &gd,
                        [[maybe_unused]] std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = *gd.ord;
  size_t target = gd.dim_V / 2;
  std::map<std::pair<Tint, size_t>, size_t> col_of;
  std::map<std::pair<Tint, size_t>, bool> in_S;
  for (auto const &pl : gd.places) {
    in_S[{pl.ell, pl.i_P}] = true;
  }
  Tint limit(1);
  for (int i = 0; i < 31; i++) {
    limit *= 2;
  }
  [[maybe_unused]] size_t n_elt = 0;
  auto process = [&](MyVector<Tint> const &y) -> void {
    n_elt++;
    F2Vector x = QuadGeneraImage(gd, y);
    Tint N = T_abs(DeterminantMat(ord.mult_matrix(y)));
    if (N > 1) {
      for (auto const &[ell, mult] : FactorsIntMap(N)) {
        if (ell > limit) {
          return;
        }
        std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
        for (size_t k = 0; k < l_prime.size(); k++) {
          if (in_S.count({ell, k}) > 0) {
            continue;
          }
          int v = PrimeIdealVal(ord, l_prime[k], UniversalVectorConversion<T, Tint>(y));
          if (v % 2 != 0) {
            auto iter = col_of.find({ell, k});
            if (iter == col_of.end()) {
              iter = col_of.emplace(std::make_pair(ell, k), col_of.size()).first;
            }
            x.flip(gd.dim_V + iter->second);
          }
        }
      }
    }
    gd.W.insert(std::move(x));
  };
  MyVector<Tint> minus_one = ZeroVector<Tint>(ord.deg);
  minus_one(0) = -1;
  process(minus_one);
  MyMatrix<T> Q = UniversalMatrixConversion<T, Tint>(ord.trace_norm_form());
  T prev(0);
  T bound = T(4 * ord.deg);
  size_t n_round = 0;
  while (gd.W.dim_below(gd.dim_V) < target) {
    auto f_ins = [&](MyVector<Tint> const &y, T const &norm) -> bool {
      if (norm > prev) {
        process(y);
      }
      return gd.W.dim_below(gd.dim_V) < target;
    };
    computeLevel_GramMat_f<T, Tint>(Q, bound, f_ins, os);
    prev = bound;
    bound *= 2;
    n_round++;
#ifdef SANITY_CHECK_QUADRATIC_GENERA
    if (n_round > 40) {
      std::cerr << "QGEN: W not found after " << n_round
                << " rounds of the search\n";
      throw TerminalException{1};
    }
#endif
  }
#ifdef DEBUG_QUADRATIC_GENERA
  os << "QGEN: dim V=" << gd.dim_V << ", W found from " << n_elt
     << " elements, " << col_of.size() << " primes outside S, " << n_round
     << " rounds\n";
#endif
#ifdef SANITY_CHECK_QUADRATIC_GENERA
  // W is isotropic
  for (size_t i = 0; i < gd.W.rows.size(); i++) {
    if (gd.W.pivots[i] >= gd.dim_V) {
      continue;
    }
    for (size_t j = 0; j <= i; j++) {
      if (gd.W.pivots[j] >= gd.dim_V) {
        continue;
      }
      if (QuadGeneraPairing(gd, gd.W.rows[i], gd.W.rows[j]) != 1) {
        std::cerr << "QGEN: the image of G_S is not isotropic\n";
        throw TerminalException{1};
      }
    }
  }
#endif
}

/*
  The genera: l_dv the valuations of the determinant at the primes P of S
  other than the dyadic ones (ell, the index of P above ell, the
  valuation), negatives the n_i by real place. The symbols list the local
  genera at the primes over 2 and at the primes of the determinant, named
  as by GenusSymbolOfOrderLattice (HermK0PrimesAbove).
 */
template <typename T, typename Tint>
std::vector<OrderGenusSymbol<Tint>>
QuadraticGenera(NumberFieldOrder<T, Tint> const &ord, int m,
                std::vector<std::tuple<Tint, size_t, int>> const &l_dv,
                std::vector<int> const &negatives, std::ostream &os) {
  QuadGeneraGlobalData<T, Tint> gd{&ord, {}, {}, RealPlaceSigns<T>(ord.field), 0, 0, {}};
#ifdef SANITY_CHECK_QUADRATIC_GENERA
  if (static_cast<int>(gd.signs.n_real()) != ord.deg ||
      negatives.size() != gd.signs.n_real()) {
    std::cerr << "QGEN: the field is not totally real or the signatures do "
                 "not match its real places\n";
    throw TerminalException{1};
  }
#endif
  // the lattice O_K, h = 1, for the local data at the dyadic primes
  int d = ord.deg;
  std::vector<MyMatrix<T>> h(d, ZeroMatrix<T>(1, 1));
  h[0](0, 0) = T(1);
  RealifiedRing<T, Tint> ring = NumberFieldOrderRealifiedRing<T, Tint>(ord, 1, h);
  OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, IdentityMat<T>(d));
  std::map<std::pair<Tint, size_t>, int> dv_of;
  for (auto const &[ell, k, v] : l_dv) {
    dv_of[{ell, k}] = v;
  }
  {
    std::vector<PrimeIdeal<Tint>> const &l2 = gd.above(Tint(2));
    std::vector<HermK0Prime<Tint>> l_k0 = HermK0PrimesAbove(ord, l2);
    for (size_t k = 0; k < l2.size(); k++) {
      auto iter = dv_of.find({Tint(2), k});
      int dv = (iter == dv_of.end()) ? 0 : iter->second;
      QuadGeneraPlace<T, Tint> pl{Tint(2), k, l_k0[k].name, dv, gd.dim_V, 0, {}, false};
      pl.dyadic = QuadDyadicLocalDataOfOrderLattice(L, l2, k);
      pl.dim = static_cast<size_t>(pl.dyadic->C.data.dim());
      gd.dim_V += pl.dim;
      gd.places.push_back(std::move(pl));
    }
  }
  for (auto const &[key, dv] : dv_of) {
    auto const &[ell, k] = key;
    if (ell == 2 || dv == 0) {
      continue;
    }
    std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
    uint64_t q = l_prime[k].q();
    std::string pname = HermK0PrimesAbove(ord, l_prime)[k].name;
    QuadGeneraPlace<T, Tint> pl{ell, k, pname, dv, gd.dim_V, 2, {}, q % 4 == 3};
    gd.dim_V += 2;
    gd.places.push_back(std::move(pl));
  }
  gd.real_offset = gd.dim_V;
  gd.dim_V += gd.signs.n_real();
  QuadGeneraComputeW(gd, os);
  // the local genera and their classes
  std::vector<std::vector<QuadLocalGenus<T>>> l_local;
  std::vector<std::vector<QuadGeneraLocalClass>> l_class;
  for (auto &pl : gd.places) {
    std::vector<QuadLocalGenus<T>> l_gen =
        pl.dyadic ? QuadLocalGeneraDyadic(pl.dyadic->P, pl.dyadic->C, m, pl.dv, 0, pl.dv)
                  : QuadLocalGeneraOdd<T>(m, pl.dv, 0, pl.dv);
#ifdef DEBUG_QUADRATIC_GENERA
    os << "QGEN: at " << pl.name << ", " << l_gen.size() << " local genera\n";
#endif
    if (l_gen.empty()) {
      return {};
    }
    std::vector<QuadGeneraLocalClass> l_c;
    for (auto const &g : l_gen) {
      l_c.push_back(QuadGeneraClassOfLocal(pl, g));
    }
    l_local.push_back(std::move(l_gen));
    l_class.push_back(std::move(l_c));
  }
  // the real places
  F2Vector t_real;
  int hasse_real = 1;
  for (size_t i = 0; i < negatives.size(); i++) {
    int n = negatives[i];
    if (n % 2 != 0) {
      t_real.flip(gd.real_offset + i);
    }
    if (n % 4 == 2 || n % 4 == 3) {
      hasse_real = -hasse_real;
    }
  }
  std::vector<OrderGenusSymbol<Tint>> res;
  std::vector<size_t> idx(gd.places.size(), 0);
  while (true) {
    F2Vector t = t_real;
    int hasse = hasse_real;
    for (size_t i = 0; i < gd.places.size(); i++) {
      QuadGeneraLocalClass const &c = l_class[i][idx[i]];
      hasse *= c.hasse;
      for (size_t b = 0; b < gd.places[i].dim; b++) {
        if ((c.det >> b) & 1) {
          t.flip(gd.places[i].offset + b);
        }
      }
    }
    if (hasse == 1) {
      gd.W.reduce(t);
      if (!t.highest()) {
        OrderGenusSymbol<Tint> G;
        G.m = m;
        for (size_t i = 0; i < gd.places.size(); i++) {
          G.entries.push_back({gd.places[i].ell, gd.places[i].name,
                               l_local[i][idx[i]].sym});
        }
        res.push_back(std::move(G));
      }
    }
    size_t pos = 0;
    while (pos < idx.size()) {
      idx[pos]++;
      if (idx[pos] < l_local[pos].size()) {
        break;
      }
      idx[pos] = 0;
      pos++;
    }
    if (pos == idx.size()) {
      break;
    }
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICGENERA_H_
// clang-format on
