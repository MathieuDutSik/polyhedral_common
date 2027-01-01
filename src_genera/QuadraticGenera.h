// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICGENERA_H_
#define SRC_GENERA_QUADRATICGENERA_H_

// clang-format off
#include "QuadraticLocalGenera.h"
#include "HermitianGenusSymbol.h"
#include "PolynomialRealRoots.h"
#include "SiegelSpecialValues.h"
#include "COMB_Combinatorics.h"
#include "ClassicLLL.h"
#include "RustHash.h"
#include <compare>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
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
  The genera of quadratic lattices over a number field K of rank m (totally
  real or with complex places, which contribute nothing to V: K_v^* / K_v^*2
  is trivial at a complex place),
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

  The local genera at S do not always determine the genus: d is fixed by
  them only modulo the kernel of G_S -> V, the z of even valuations that
  are squares at S and positive at the real places. The K(sqrt z) are the
  quadratic extensions unramified everywhere and split at S and at the real
  places, so the kernel is dual to Cl / <S> modulo 2, of dimension r the
  2-rank of Cl / <S>; z changes the determinant class of the lattices at
  the primes outside S, where they are unimodular. So each choice of local
  genera at S gives 2^r genera, and the symbol of a genus also lists the
  unimodular symbols (0, m, +-1) at r test primes outside S where the
  kernel is seen (QuadGeneraTestPrimes). The kernel is found by the same
  search (QuadGeneraComputeW), with no class group: the products z of image
  zero that a quadratic character at some prime proves not to be squares
  give a lower bound, and the parity relations of the y, with a column for
  every prime outside S of norm at most the Minkowski bound (they generate
  Cl), an upper bound; they meet at r.

  Hecke.jl lists the determinants d instead (with the class group and the
  units: _possible_determinants) and returns a genus once per d, and none in
  rank one (_check_global_quadratic_genus asks for a P of Hasse invariant
  -1 there). Its == of genera compares the local genera at S only, so it
  does not tell apart the 2^r genera of one choice.

  References:
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (63:23 and 72:1, the global spaces with given local
    completions; 71:19, the Hilbert reciprocity; 81:14, the lattices with
    given completions; 92:2 and 93:28, the local lattices)
  - J. Neukirch, A. Schmidt and K. Wingberg, Cohomology of Number Fields,
    2nd ed., Grundlehren 323, Springer, 2008. (Theorem 8.6.7, the
    Poitou-Tate exact sequence)
  - J. Neukirch, Algebraic Number Theory, Grundlehren 322, Springer, 1999.
    (Chapter I, Section 6, the Minkowski bound; Chapter VI, the Hilbert
    class field, of group Cl)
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
  // the coordinates [offset, offset + dim) from the bits of x, dim <= 64
  void add_bits(size_t offset, uint64_t x, size_t dim) {
    for (size_t b = 0; b < dim; b++) {
      if ((x >> b) & 1) {
        flip(offset + b);
      }
    }
  }
  // the coordinates [offset, offset + dim) as bits, dim <= 64
  uint64_t bits(size_t offset, size_t dim) const {
    uint64_t r = 0;
    for (size_t b = 0; b < dim; b++) {
      if (get(offset + b)) {
        r |= uint64_t(1) << b;
      }
    }
    return r;
  }
  // the highest set bit, or nothing for zero
  std::optional<size_t> highest() const {
    for (size_t k = w.size(); k-- > 0;) {
      if (w[k] != 0) {
        return 64 * k + 63 - UniversalScalarConversion<size_t, int>(__builtin_clzll(w[k]));
      }
    }
    return {};
  }
};

// The sum of the l_v[i] over the i of the combination c.
inline F2Vector F2CombinationSum(F2Vector const &c,
                                 std::vector<F2Vector> const &l_v) {
  F2Vector res;
  for (size_t i = 0; i < l_v.size(); i++) {
    if (c.get(i)) {
      res.add(l_v[i]);
    }
  }
  return res;
}

/*
  A basis in echelon form of a subspace of F_2^N, each row with its own
  highest bit (its pivot), the rows by decreasing pivot. With the
  coordinates below dim_low and the others above, the rows of pivot below
  dim_low span the vectors of the subspace that vanish above it. Each row
  carries a combination (combs): when the vectors inserted are the images
  of elements y_i, given with the combination {i}, the combination of a row
  is a set of the y_i whose product has that row as image.
 */
struct F2Echelon {
  std::vector<F2Vector> rows;
  std::vector<F2Vector> combs;
  std::vector<size_t> pivots;
  // reduces x, and adds to c the combinations of the rows used
  void reduce(F2Vector &x, F2Vector &c) const {
    for (size_t k = 0; k < rows.size(); k++) {
      if (x.get(pivots[k])) {
        x.add(rows[k]);
        c.add(combs[k]);
      }
    }
  }
  /*
    Inserts x of combination c, returns whether the dimension grew. When it
    does not, c is the combination of a product of image zero.
   */
  bool insert(F2Vector x, F2Vector &c) {
    reduce(x, c);
    std::optional<size_t> h = x.highest();
    if (!h) {
      return false;
    }
    size_t pos = 0;
    while (pos < pivots.size() && pivots[pos] > *h) {
      pos++;
    }
    std::ptrdiff_t off = UniversalScalarConversion<std::ptrdiff_t, size_t>(pos);
    rows.insert(rows.begin() + off, std::move(x));
    combs.insert(combs.begin() + off, c);
    pivots.insert(pivots.begin() + off, *h);
    return true;
  }
  bool insert(F2Vector x) {
    F2Vector c;
    return insert(std::move(x), c);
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
  otherwise eps is reduced. eps starts at 2^-64 and is multiplied by
  2^-64 at each refinement (the approximations are exact rationals: the
  size of eps only sets the work of a refinement).
 */
template <typename T> struct RealPlaceSigns {
  std::vector<T> poly;
  T eps_step;
  T eps;
  std::vector<T> roots;
  explicit RealPlaceSigns(NumberField<T> const &K) {
    using Tint = typename NumberField<T>::Tint;
    poly = UniversalStdVectorScalarConversion<T, Tint>(K.Phi);
    eps_step = T(1) / MyPow<T>(T(2), 64);
    eps = eps_step;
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
        int len = UniversalScalarConversion<int, size_t>(g.size());
        for (int k = len - 1; k >= 0; k--) {
          val = val * r + g[k];
        }
        T pw(1);
        for (int k = 1; k < len; k++) {
          dbound += UniversalScalarConversion<T, int>(k) * T_abs(g[k]) * pw;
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
      eps *= eps_step;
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

/*
  The place of the odd prime of index k above ell, of residue degree f: the
  coordinates [offset, offset + 2) of V, and (pi, pi) = (-1, pi) = -1 iff
  the residue field has q = ell^f = 3 mod 4 elements.
 */
template <typename T, typename Tint>
QuadGeneraPlace<T, Tint> QuadGeneraOddPlace(Tint const &ell, size_t k,
                                            std::string const &name, int dv,
                                            size_t offset, int f) {
  bool q_is_3_mod_4 = ResInt(ell, Tint(4)) == 3 && f % 2 == 1;
  return {ell, k, name, dv, offset, 2, {}, q_is_3_mod_4};
}

/*
  The rational primes of the norm of the nonzero y of O_K (coordinates on
  e), increasing, and the bound 2^QUAD_GENERA_MAX_PRIME_BITS beyond which
  an element is not used by the searches: its primes would need a residue
  field of that size, and the elements without such a prime are enough.
 */
inline constexpr int QUAD_GENERA_MAX_PRIME_BITS = 31;

template <typename Tint> Tint QuadGeneraPrimeLimit() {
  return MyPow<Tint>(Tint(2), QUAD_GENERA_MAX_PRIME_BITS);
}

template <typename T, typename Tint>
std::vector<Tint> QuadGeneraNormPrimes(NumberFieldOrder<T, Tint> const &ord,
                                       MyVector<Tint> const &y) {
  Tint norm = T_abs(DeterminantMat(ord.mult_matrix(y)));
  return PrimeDivisors(norm);
}

/*
  The number of rounds of the searches by short vectors (the bound on
  Tr(y^2) starts at 4 [K : Q] and is doubled at each round): a safety net,
  the elements sought having a positive density.
 */
inline constexpr size_t QUAD_GENERA_MAX_SEARCH_ROUNDS = 40;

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
QuadGeneraClassOfSymbol(QuadGeneraPlace<T, Tint> const &pl,
                        LocalSymbol const &sym) {
  if (pl.dyadic) {
    QuadDyadicData const &q = *sym.qdyadic;
    uint64_t det = 0;
    int hasse = 1;
    for (size_t i = 0; i < q.det_cls.size(); i++) {
      hasse *= q.hasse[i];
      for (size_t j = 0; j < i; j++) {
        hasse *= DyadicHilbert(q.sq, q.det_cls[j], q.det_cls[i]);
      }
      det ^= q.det_cls[i];
    }
    return {det, hasse};
  }
  std::vector<uint64_t> entries;
  for (auto const &b : sym.blocks) {
    uint64_t v = (b.scale % 2 != 0) ? 1 : 0;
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

template <typename T, typename Tint>
QuadGeneraLocalClass
QuadGeneraClassOfLocal(QuadGeneraPlace<T, Tint> &pl,
                       QuadLocalGenus<T> const &g) {
  QuadGeneraLocalClass c = QuadGeneraClassOfSymbol(pl, g.sym);
#ifdef SANITY_CHECK_QUADRATIC_GENERA
  if (pl.dyadic) {
    PrimeIdealLocal<T> &P = pl.dyadic->P;
    std::vector<ElemE<T>> D = DiagonalizeK(g.gram, P.K);
    ElemE<T> dd = EOne(P.K);
    for (auto const &x : D) {
      dd = EMul(dd, x, P.K);
    }
    if (HasseInvariantDyadic(D, P, P.F) != c.hasse ||
        DyadicSquareClassOf(dd, pl.dyadic->C, P) != c.det) {
      std::cerr << "QGEN: the Hasse invariant or the determinant of a dyadic "
                   "local genus differs from that of its Gram matrix\n";
      throw TerminalException{1};
    }
  }
#endif
  return c;
}

// A prime of O_K: the k-th prime above the rational prime ell
// (PrimeIdealsAbove), ordered by ell, then k.
template <typename Tint> struct QuadGeneraPrimeKey {
  Tint ell;
  size_t k;
  std::weak_ordering operator<=>(QuadGeneraPrimeKey const &) const = default;
};

template <typename Tint, RustHasher H>
void rust_hash(QuadGeneraPrimeKey<Tint> const &x, H &h) {
  rust_hash(x.ell, h);
  rust_hash(x.k, h);
}

/*
  The data of S and V: the places of S, the signs at the real places, W
  the image of G_S in V (the rows of the echelon form of pivot below
  dim_V), and the kernel of G_S -> V:
  * l_y the elements met, a product being a combination (F2Vector) of
    them;
  * ker a basis of the kernel, as combinations;
  * chi_primes the odd primes outside S at which the quadratic characters
    of the unit parts certify the kernel elements (chi_y: those of the y);
  * test_primes the canonical primes of the symbol (QuadGeneraTestPrimes).
 */
template <typename T, typename Tint> struct QuadGeneraGlobalData {
  std::reference_wrapper<NumberFieldOrder<T, Tint> const> ord;
  std::unordered_map<Tint, std::vector<PrimeIdeal<Tint>>> primes_above;
  std::vector<QuadGeneraPlace<T, Tint>> places;
  RealPlaceSigns<T> signs;
  size_t real_offset;
  size_t dim_V;
  F2Echelon W;
  std::vector<MyVector<Tint>> l_y;
  std::vector<F2Vector> ker;
  std::vector<QuadGeneraPrimeKey<Tint>> chi_primes;
  std::vector<F2Vector> chi_y;
  std::vector<QuadGeneraPrimeKey<Tint>> test_primes;
  std::vector<PrimeIdeal<Tint>> const &above(Tint const &ell) {
    auto iter = primes_above.find(ell);
    if (iter == primes_above.end()) {
      iter = primes_above.emplace(ell, PrimeIdealsAbove(ord.get(), ell)).first;
    }
    return iter->second;
  }
  bool in_S(Tint const &ell, size_t k) const {
    for (auto const &pl : places) {
      if (pl.ell == ell && pl.i_P == k) {
        return true;
      }
    }
    return false;
  }
};

// The square class of the nonzero y of O_K (coordinates on e) at the
// prime of the place pl (of S, or an odd prime outside S).
template <typename T, typename Tint>
uint64_t QuadGeneraPlaceBits(QuadGeneraGlobalData<T, Tint> &gd,
                             QuadGeneraPlace<T, Tint> &pl,
                             MyVector<T> const &y_T) {
  NumberFieldOrder<T, Tint> const &ord = gd.ord.get();
  if (pl.dyadic) {
    QuadDyadicLocalData<T> &D = *pl.dyadic;
    MyVector<T> a = D.e_to_local.transpose() * y_T;
    ElemE<T> x(ord.deg, T(0));
    for (int k = 0; k < ord.deg; k++) {
      x[k] = a(k);
    }
    return DyadicSquareClassOf(x, D.C, D.P);
  }
  std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(pl.ell);
  int v = PrimeIdealVal(ord, l_prime[pl.i_P], y_T).value();
  int cls = HermLocalNormClass(ord, l_prime, pl.i_P, y_T);
  return ((v % 2 != 0) ? uint64_t(1) : uint64_t(0)) |
         ((cls == -1) ? uint64_t(2) : uint64_t(0));
}

// The Hilbert symbol at the prime of pl of two square classes.
template <typename T, typename Tint>
int QuadGeneraPlaceHilbert(QuadGeneraPlace<T, Tint> const &pl, uint64_t a,
                           uint64_t b) {
  return pl.dyadic ? DyadicHilbert(pl.dyadic->C.data, a, b)
                   : QuadGeneraOddHilbert(pl.hilbert_pi_pi, a, b);
}

// The image in V of the nonzero y of O_K (coordinates on e).
template <typename T, typename Tint>
F2Vector QuadGeneraImage(QuadGeneraGlobalData<T, Tint> &gd,
                         MyVector<Tint> const &y) {
  NumberFieldOrder<T, Tint> const &ord = gd.ord.get();
  MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
  F2Vector res;
  for (auto &pl : gd.places) {
    res.add_bits(pl.offset, QuadGeneraPlaceBits(gd, pl, y_T), pl.dim);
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
  int res = 1;
  for (auto const &pl : gd.places) {
    res *= QuadGeneraPlaceHilbert(pl, x.bits(pl.offset, pl.dim),
                                  y.bits(pl.offset, pl.dim));
  }
  for (size_t i = 0; i < gd.signs.n_real(); i++) {
    if (x.get(gd.real_offset + i) && y.get(gd.real_offset + i)) {
      res = -res;
    }
  }
  return res;
}

// Whether the unit part of y (on e) is a non-square at the odd prime
// (ell, k): the quadratic character, multiplicative in y.
template <typename T, typename Tint>
bool QuadGeneraChi(QuadGeneraGlobalData<T, Tint> &gd, Tint const &ell,
                   size_t k, MyVector<Tint> const &y) {
  return HermLocalNormClass(gd.ord.get(), gd.above(ell), k,
                            UniversalVectorConversion<T, Tint>(y)) == -1;
}

// The odd primes outside S by increasing rational prime, from the prime
// after (ell, k) (from the first one for ell = 0).
template <typename T, typename Tint>
QuadGeneraPrimeKey<Tint> QuadGeneraNextPrime(QuadGeneraGlobalData<T, Tint> &gd,
                                            Tint ell, size_t k) {
  if (ell == 0) {
    ell = 3;
    k = 0;
  } else {
    k++;
  }
  while (true) {
    if (IsPrime(ell)) {
      std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
      for (; k < l_prime.size(); k++) {
        if (!gd.in_S(ell, k)) {
          return {ell, k};
        }
      }
    }
    ell += 2;
    k = 0;
  }
}

/*
  The search for W and the kernel, from the short vectors y of the trace
  form by increasing bound: the vector of y is its image in V, then at dim_V
  + j the parity of v_Q(y) for the j-th prime Q outside S. A y whose norm
  has a prime factor beyond 2^QUAD_GENERA_MAX_PRIME_BITS is skipped
  (QuadGeneraNormPrimes); the columns of its smaller primes are kept.

  A y whose vector is in the span of the others gives a product z of image
  zero and of even valuations: z is in the kernel or a square. It is kept
  when its characters at the chi_primes and at max_chi_try probe primes
  are independent of those of the kernel elements already kept, which
  proves that z times any product of them is not a square; the probes then
  become chi primes. Once the kernel found reaches the bound below, it is
  complete and the products z are not tried any more.
  The kernel is the dual of Cl / <S> modulo 2 (Kummer theory: the K(sqrt
  z) are the quadratic extensions unramified everywhere and split at S and
  at the real places), so its dimension is at most the number of the
  columns of parities minus the rank of the parities of the y, once the
  columns contain the primes outside S of norm at most the Minkowski bound,
  which generate the class group. The search stops when W has dimension
  dim_V / 2 and the kernel found reaches that bound.
 */
template <typename T, typename Tint>
void QuadGeneraComputeW(QuadGeneraGlobalData<T, Tint> &gd, std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = gd.ord.get();
  size_t target = gd.dim_V / 2;
  std::unordered_map<QuadGeneraPrimeKey<Tint>, size_t> col_of;
  // the columns of the primes of norm at most the Minkowski bound B =
  // (4 / pi)^r2 n! / n^n sqrt|disc|, r2 the number of complex places, with
  // 4 / pi < 13 / 10: N(Q)^2 n^(2n) 10^(2 r2) <= (n!)^2 |disc| 13^(2 r2)
  {
    int n = ord.deg;
    int r2 = (n - ord.n_real) / 2;
    Tint disc = T_abs(DeterminantMat(ord.trace_norm_form()));
    Tint nf = Factorial<Tint>(n);
    Tint nn = MyPow<Tint>(UniversalScalarConversion<Tint, int>(n), n) *
              MyPow<Tint>(Tint(10), r2);
    Tint rhs = nf * nf * disc * MyPow<Tint>(Tint(169), r2);
    for (Tint ell(3); ell * ell * nn * nn <= rhs; ell += 2) {
      if (!IsPrime(ell)) {
        continue;
      }
      std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
      for (size_t k = 0; k < l_prime.size(); k++) {
        Tint q = MyPow<Tint>(ell, l_prime[k].f);
        if (q * q * nn * nn <= rhs && !gd.in_S(ell, k)) {
          col_of.emplace(QuadGeneraPrimeKey<Tint>{ell, k}, col_of.size());
        }
      }
    }
  }
  Tint limit = QuadGeneraPrimeLimit<Tint>();
  auto chi_of = [&](F2Vector const &c) -> F2Vector {
    return F2CombinationSum(c, gd.chi_y);
  };
  // The probe primes: the max_chi_try primes after the chi primes, at which
  // a product z of image zero is also tested before it is given up as a
  // square times the kernel elements kept. Their characters are computed
  // only on the y met in the products tested, once each (probe_chi: the
  // bits of the probes of the y_i), and the probes become chi primes when
  // they prove a new kernel element. Most of the products tested are
  // squares times kernel elements, and a chi prime costs a character for
  // every y met, before and after: kept for each product given up, the chi
  // primes grew to thousands over Q(cbrt 42).
  size_t constexpr max_chi_try = 16;
  static_assert(max_chi_try <= 64, "the probe bits are one uint64_t");
  std::vector<QuadGeneraPrimeKey<Tint>> probes;
  std::unordered_map<size_t, uint64_t> probe_chi;
  auto probe_bits = [&](F2Vector const &c) -> uint64_t {
    if (probes.empty()) {
      QuadGeneraPrimeKey<Tint> Q =
          gd.chi_primes.empty() ? QuadGeneraPrimeKey<Tint>{Tint(0), 0}
                                : gd.chi_primes.back();
      for (size_t a = 0; a < max_chi_try; a++) {
        Q = QuadGeneraNextPrime(gd, Q.ell, Q.k);
        probes.push_back(Q);
      }
    }
    uint64_t r = 0;
    for (size_t i = 0; i < gd.l_y.size(); i++) {
      if (!c.get(i)) {
        continue;
      }
      auto iter = probe_chi.find(i);
      if (iter == probe_chi.end()) {
        uint64_t b = 0;
        for (size_t a = 0; a < max_chi_try; a++) {
          if (QuadGeneraChi(gd, probes[a].ell, probes[a].k, gd.l_y[i])) {
            b |= uint64_t(1) << a;
          }
        }
        iter = probe_chi.emplace(i, b).first;
      }
      r ^= iter->second;
    }
    return r;
  };
  auto try_kernel = [&](F2Vector const &c) -> void {
    size_t n_chi = gd.chi_primes.size();
    auto full_chi = [&](F2Vector const &z) -> F2Vector {
      F2Vector v = chi_of(z);
      v.add_bits(n_chi, probe_bits(z), max_chi_try);
      return v;
    };
    F2Echelon E;
    for (auto const &z : gd.ker) {
      E.insert(full_chi(z));
    }
    if (!E.insert(full_chi(c))) {
      return;
    }
    gd.ker.push_back(c);
    for (size_t a = 0; a < max_chi_try; a++) {
      gd.chi_primes.push_back(probes[a]);
      for (size_t i = 0; i < gd.l_y.size(); i++) {
        auto iter = probe_chi.find(i);
        bool chi = iter != probe_chi.end()
                       ? ((iter->second >> a) & 1) != 0
                       : QuadGeneraChi(gd, probes[a].ell, probes[a].k, gd.l_y[i]);
        if (chi) {
          gd.chi_y[i].flip(n_chi + a);
        }
      }
    }
    probes.clear();
    probe_chi.clear();
  };
  // the bound on the dimension of the kernel
  auto upper = [&]() -> size_t {
    size_t n_par = gd.W.rows.size() - gd.W.dim_below(gd.dim_V);
    return col_of.size() - n_par;
  };
#ifdef DEBUG_QUADRATIC_GENERA
  size_t n_elt = 0;
#endif
  auto process = [&](MyVector<Tint> const &y) -> void {
#ifdef DEBUG_QUADRATIC_GENERA
    n_elt++;
#endif
    F2Vector x = QuadGeneraImage(gd, y);
    MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
    for (Tint const &ell : QuadGeneraNormPrimes(ord, y)) {
      if (ell > limit) {
        return;
      }
      std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
      for (size_t k = 0; k < l_prime.size(); k++) {
        if (gd.in_S(ell, k)) {
          continue;
        }
        // y is nonzero (a prime of its norm)
        int v = PrimeIdealVal(ord, l_prime[k], y_T).value();
        if (v % 2 != 0) {
          auto iter = col_of.find({ell, k});
          if (iter == col_of.end()) {
            iter = col_of.emplace(QuadGeneraPrimeKey<Tint>{ell, k}, col_of.size()).first;
          }
          x.flip(gd.dim_V + iter->second);
        }
      }
    }
    size_t i = gd.l_y.size();
    gd.l_y.push_back(y);
    F2Vector cy;
    for (size_t j = 0; j < gd.chi_primes.size(); j++) {
      auto const &[ell, k] = gd.chi_primes[j];
      if (QuadGeneraChi(gd, ell, k, y)) {
        cy.flip(j);
      }
    }
    gd.chi_y.push_back(cy);
    F2Vector c;
    c.flip(i);
    // a product of image zero is certified only while the kernel found is
    // below its bound: at the bound the kernel is complete, and the
    // product is a square times kernel elements
    if (!gd.W.insert(std::move(x), c) && gd.ker.size() < upper()) {
      try_kernel(c);
    }
  };
  auto done = [&]() -> bool {
#ifdef SANITY_CHECK_QUADRATIC_GENERA
    if (gd.ker.size() > upper()) {
      std::cerr << "QGEN: more kernel elements than the bound from the "
                   "relations\n";
      throw TerminalException{1};
    }
#endif
    return gd.W.dim_below(gd.dim_V) == target && gd.ker.size() == upper();
  };
  MyVector<Tint> minus_one = ZeroVector<Tint>(ord.deg);
  minus_one(0) = -1;
  process(minus_one);
  MyMatrix<T> Q = UniversalMatrixConversion<T, Tint>(ord.search_form());
  // The short elements of the primes P of S: an element of odd valuation
  // at P has a norm of at least N(P), so for a P of large norm the
  // enumeration below reaches one late, while the short vectors of the
  // ideal P have the norm N(P) times a small cofactor. They are the
  // LLL-reduced basis of P for the search form and the sums and the
  // differences of two of its vectors, processed first: the enumeration
  // stays complete, they only come earlier.
  for (auto const &pl : gd.places) {
    if (done()) {
      break;
    }
    MyMatrix<Tint> const &B = gd.above(pl.ell)[pl.i_P].ideal;
    MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(B);
    LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(B_T * Q * B_T.transpose(), os);
    MyMatrix<Tint> R = red.Pmat * B;
    int d = R.rows();
    for (int i = 0; i < d; i++) {
      process(GetMatrixRow(R, i));
      for (int j = 0; j < i; j++) {
        process(GetMatrixRow(R, i) + GetMatrixRow(R, j));
        process(GetMatrixRow(R, i) - GetMatrixRow(R, j));
      }
    }
  }
  T prev(0);
  T bound = UniversalScalarConversion<T, int>(4 * ord.deg);
  [[maybe_unused]] size_t n_round = 0;
  while (!done()) {
    auto f_ins = [&](MyVector<Tint> const &y, T const &norm) -> bool {
      if (norm > prev) {
        process(y);
      }
      return !done();
    };
    computeLevel_GramMat_f<T, Tint>(Q, bound, f_ins, os);
    prev = bound;
    bound *= 2;
    n_round++;
#ifdef SANITY_CHECK_QUADRATIC_GENERA
    if (n_round > QUAD_GENERA_MAX_SEARCH_ROUNDS) {
      std::cerr << "QGEN: W and the kernel not found after " << n_round
                << " rounds of the search\n";
      throw TerminalException{1};
    }
#endif
  }
#ifdef DEBUG_QUADRATIC_GENERA
  os << "QGEN: dim V=" << gd.dim_V << ", W and a kernel of dimension "
     << gd.ker.size() << " found from " << n_elt << " elements, "
     << col_of.size() << " primes outside S, " << n_round << " rounds\n";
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
  The test primes: the odd primes Q outside S by increasing rational prime
  (and index above it), each kept when the characters at Q of the kernel
  elements are independent of those at the primes kept before, until there
  are dim ker of them. The choice depends on the kernel only (not on its
  basis), so it is canonical for K and S. A genus is then given by its local
  genera at S and the determinant classes at the test primes (where the
  lattices are unimodular), which fix d modulo the squares.
 */
template <typename T, typename Tint>
void QuadGeneraTestPrimes(QuadGeneraGlobalData<T, Tint> &gd) {
  size_t r = gd.ker.size();
  F2Echelon E;
  QuadGeneraPrimeKey<Tint> Q{Tint(0), 0};
  while (gd.test_primes.size() < r) {
    Q = QuadGeneraNextPrime(gd, Q.ell, Q.k);
    // the characters at Q of the y_i met in the kernel elements, each
    // computed once
    std::vector<std::optional<bool>> chi_y(gd.l_y.size());
    F2Vector v;
    for (size_t j = 0; j < r; j++) {
      bool chi = false;
      for (size_t i = 0; i < gd.l_y.size(); i++) {
        if (!gd.ker[j].get(i)) {
          continue;
        }
        if (!chi_y[i]) {
          chi_y[i] = QuadGeneraChi(gd, Q.ell, Q.k, gd.l_y[i]);
        }
        if (*chi_y[i]) {
          chi = !chi;
        }
      }
      if (chi) {
        v.flip(j);
      }
    }
    if (E.insert(v)) {
      gd.test_primes.push_back(Q);
    }
  }
}

/*
  The places of K and S: S the primes over 2 and those of dv_of with a
  positive valuation ((ell, index of P above ell) -> v_P(det)), and the
  signs at the real places; W, the kernel and the test primes are left
  empty (QuadGeneraSetup computes them).
 */
template <typename T, typename Tint>
QuadGeneraGlobalData<T, Tint>
QuadGeneraPlacesSetup(NumberFieldOrder<T, Tint> const &ord,
                      std::map<QuadGeneraPrimeKey<Tint>, int> const &dv_of) {
  QuadGeneraGlobalData<T, Tint> gd{std::cref(ord), {}, {}, RealPlaceSigns<T>(ord.field), 0, 0, {}, {}, {}, {}, {}, {}};
#ifdef SANITY_CHECK_QUADRATIC_GENERA
  if (UniversalScalarConversion<int, size_t>(gd.signs.n_real()) != ord.n_real) {
    std::cerr << "QGEN: the real places of the signs and of the order differ\n";
    throw TerminalException{1};
  }
#endif
  // the lattice O_K, h = 1, for the local data at the dyadic primes
  OrderLattice<T, Tint> L = OrderLatticeOfUnitForm(ord);
  {
    std::vector<PrimeIdeal<Tint>> const &l2 = gd.above(Tint(2));
    std::vector<HermK0Prime<Tint>> l_k0 = HermK0PrimesAbove(ord, l2);
    for (size_t k = 0; k < l2.size(); k++) {
      auto iter = dv_of.find({Tint(2), k});
      int dv = (iter == dv_of.end()) ? 0 : iter->second;
      QuadGeneraPlace<T, Tint> pl{Tint(2), k, l_k0[k].name, dv, gd.dim_V, 0, {}, false};
      pl.dyadic = QuadDyadicLocalDataOfOrderLattice(L, l2, k);
      pl.dim = UniversalScalarConversion<size_t, int>(pl.dyadic->C.data.dim());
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
    std::string pname = HermK0PrimesAbove(ord, l_prime)[k].name;
    gd.places.push_back(QuadGeneraOddPlace<T, Tint>(ell, k, pname, dv, gd.dim_V,
                                                    l_prime[k].f));
    gd.dim_V += 2;
  }
  gd.real_offset = gd.dim_V;
  gd.dim_V += gd.signs.n_real();
  return gd;
}

/*
  The data of K and S: the places (QuadGeneraPlacesSetup), W, the kernel
  and the test primes.
 */
template <typename T, typename Tint>
QuadGeneraGlobalData<T, Tint>
QuadGeneraSetup(NumberFieldOrder<T, Tint> const &ord,
                std::map<QuadGeneraPrimeKey<Tint>, int> const &dv_of,
                std::ostream &os) {
  QuadGeneraGlobalData<T, Tint> gd = QuadGeneraPlacesSetup(ord, dv_of);
  QuadGeneraComputeW(gd, os);
  QuadGeneraTestPrimes(gd);
  return gd;
}

// The product of the y_i of the combination c (coordinates on e).
template <typename T, typename Tint>
MyVector<Tint> QuadGeneraProduct(QuadGeneraGlobalData<T, Tint> const &gd,
                                 F2Vector const &c) {
  NumberFieldOrder<T, Tint> const &ord = gd.ord.get();
  MyVector<Tint> res = EOne(ord);
  for (size_t i = 0; i < gd.l_y.size(); i++) {
    if (c.get(i)) {
      res = EMul(res, gd.l_y[i], ord);
    }
  }
  return res;
}

// A genus: its symbol and the combination of the y_i whose product d is
// the determinant of its space modulo the squares.
template <typename Tint> struct QuadGenus {
  OrderGenusSymbol<Tint> sym;
  F2Vector d_comb;
};

/*
  The genera: dv_of the valuations of the determinant at the primes P
  ((ell, the index of P above ell) -> v_P), negatives the n_i by real
  place. The symbols list the local genera at the primes over 2 and at the
  primes of the determinant, named as by GenusSymbolOfOrderLattice
  (HermK0PrimesAbove), and the unimodular symbols (0, m, +-1) at the test
  primes, by increasing rational prime and index. With the kernel of
  dimension r, each choice of local genera at S that passes gives 2^r
  genera, d running over d_0 times the kernel.
 */
template <typename T, typename Tint>
std::vector<QuadGenus<Tint>>
QuadraticGenera(QuadGeneraGlobalData<T, Tint> &gd, int m,
                std::vector<int> const &negatives,
                [[maybe_unused]] std::ostream &os) {
#ifdef SANITY_CHECK_QUADRATIC_GENERA
  if (negatives.size() != gd.signs.n_real()) {
    std::cerr << "QGEN: the signatures do not match the real places\n";
    throw TerminalException{1};
  }
#endif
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
  // the characters at the test primes of the y_i
  size_t r = gd.ker.size();
  if (r >= 64) {
    std::cerr << "QGEN: a kernel of dimension " << r
              << " (2^r genera per choice of local genera) is not done\n";
    throw TerminalException{1};
  }
  std::vector<F2Vector> chi_test(gd.l_y.size());
  for (size_t i = 0; i < gd.l_y.size(); i++) {
    for (size_t j = 0; j < r; j++) {
      auto const &[ell, k] = gd.test_primes[j];
      if (QuadGeneraChi(gd, ell, k, gd.l_y[i])) {
        chi_test[i].flip(j);
      }
    }
  }
  std::vector<std::string> test_names;
  for (auto const &[ell, k] : gd.test_primes) {
    test_names.push_back(HermK0PrimesAbove(gd.ord.get(), gd.above(ell))[k].name);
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
  std::vector<QuadGenus<Tint>> res;
  std::vector<int> sizes;
  for (auto const &l : l_local) {
    sizes.push_back(UniversalScalarConversion<int, size_t>(l.size()));
  }
  BlockIterationMultiple BlIter(sizes);
  for (std::vector<int> const &idx : BlIter) {
    F2Vector t = t_real;
    int hasse = hasse_real;
    for (size_t i = 0; i < gd.places.size(); i++) {
      QuadGeneraLocalClass const &c = l_class[i][idx[i]];
      hasse *= c.hasse;
      t.add_bits(gd.places[i].offset, c.det, gd.places[i].dim);
    }
    F2Vector d0;
    if (hasse == 1) {
      gd.W.reduce(t, d0);
    }
    if (hasse == 1 && !t.highest()) {
      for (uint64_t mask = 0; mask < (uint64_t(1) << r); mask++) {
        F2Vector dc = d0;
        for (size_t j = 0; j < r; j++) {
          if ((mask >> j) & 1) {
            dc.add(gd.ker[j]);
          }
        }
        F2Vector chi = F2CombinationSum(dc, chi_test);
        std::map<QuadGeneraPrimeKey<Tint>, GenusSymbolEntry<Tint>> entries;
        for (size_t i = 0; i < gd.places.size(); i++) {
          QuadGeneraPlace<T, Tint> const &pl = gd.places[i];
          entries.emplace(QuadGeneraPrimeKey<Tint>{pl.ell, pl.i_P},
                          GenusSymbolEntry<Tint>{pl.ell, pl.name, l_local[i][idx[i]].sym});
        }
        for (size_t j = 0; j < r; j++) {
          LocalSymbol sym;
          sym.blocks.push_back({0, m, chi.get(j) ? -1 : 1});
          auto const &[ell, k] = gd.test_primes[j];
          entries.emplace(QuadGeneraPrimeKey<Tint>{ell, k},
                          GenusSymbolEntry<Tint>{ell, test_names[j], sym});
        }
        QuadGenus<Tint> G;
        G.sym.m = m;
        for (auto const &kv : entries) {
          G.sym.entries.push_back(kv.second);
        }
        G.d_comb = dc;
        res.push_back(std::move(G));
      }
    }
  }
  return res;
}

/*
  The genus symbol of a quadratic lattice L over K in the form of the
  genera above: its local symbols at the primes over 2 and at those of its
  determinant, and at the test primes of K and that S (which gd_cache
  keeps, by S: only the test primes of a cached entry are read, its
  valuations of the determinant being those of the first lattice with that
  S). Over Z too the dyadic symbol is that of the general code (not the
  Conway-Sloane one), the kernel being zero.
 */
/*
  The primes of S of the quadratic lattice L, those over 2 and those of its
  determinant: the entries of the symbol of L there, and the key of S in
  gd_cache, whose global data are built when missing.
 */
template <typename Tint> struct QuadLatticePrimesS {
  std::map<QuadGeneraPrimeKey<Tint>, GenusSymbolEntry<Tint>> entries;
  std::vector<QuadGeneraPrimeKey<Tint>> key_S;
  int m;
};

template <typename T, typename Tint>
QuadLatticePrimesS<Tint> QuadLatticePrimesSOf(
    OrderLattice<T, Tint> const &L,
    std::unordered_map<std::vector<QuadGeneraPrimeKey<Tint>>, QuadGeneraGlobalData<T, Tint>> &gd_cache,
    std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  OrderGenusSymbol<Tint> base = GenusSymbolOfOrderLattice(L, false);
  QuadLatticePrimesS<Tint> res{{}, {}, base.m};
  std::map<QuadGeneraPrimeKey<Tint>, int> dv_of;
  for (auto const &e : base.entries) {
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, e.ell);
    std::vector<HermK0Prime<Tint>> l_k0 = HermK0PrimesAbove(ord, l_prime);
    size_t k = 0;
    while (k < l_k0.size() && l_k0[k].name != e.name) {
      k++;
    }
#ifdef SANITY_CHECK_QUADRATIC_GENERA
    if (k == l_k0.size()) {
      std::cerr << "QGEN: the prime " << e.name << " of the symbol is not "
                << "found above " << e.ell << "\n";
      throw TerminalException{1};
    }
#endif
    int dv = e.sym.det_valuation();
    if (e.ell == 2 || dv > 0) {
      res.entries.emplace(QuadGeneraPrimeKey<Tint>{e.ell, k}, e);
      dv_of[{e.ell, k}] = dv;
      if (dv > 0) {
        res.key_S.push_back({e.ell, k});
      }
    }
  }
  if (gd_cache.find(res.key_S) == gd_cache.end()) {
    gd_cache.emplace(res.key_S, QuadGeneraSetup<T, Tint>(ord, dv_of, os));
  }
  return res;
}

template <typename T, typename Tint>
OrderGenusSymbol<Tint> QuadGenusSymbolOfOrderLattice(
    OrderLattice<T, Tint> const &L,
    std::unordered_map<std::vector<QuadGeneraPrimeKey<Tint>>, QuadGeneraGlobalData<T, Tint>> &gd_cache,
    std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  QuadLatticePrimesS<Tint> ps = QuadLatticePrimesSOf(L, gd_cache, os);
  std::map<QuadGeneraPrimeKey<Tint>, GenusSymbolEntry<Tint>> entries = ps.entries;
  QuadGeneraGlobalData<T, Tint> &gd = gd_cache.find(ps.key_S)->second;
  for (auto const &[ell, k] : gd.test_primes) {
    std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
    std::string name = HermK0PrimesAbove(ord, l_prime)[k].name;
    entries.emplace(QuadGeneraPrimeKey<Tint>{ell, k},
                    GenusSymbolEntry<Tint>{ell, name, LocalSymbolOfOrderLattice(L, l_prime, k)});
  }
  OrderGenusSymbol<Tint> res;
  res.m = ps.m;
  for (auto const &kv : entries) {
    res.entries.push_back(kv.second);
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICGENERA_H_
// clang-format on
