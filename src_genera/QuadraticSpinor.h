// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICSPINOR_H_
#define SRC_GENERA_QUADRATICSPINOR_H_

// clang-format off
#include "QuadraticGenera.h"
#include "ResidueQuotient.h"
#include "Valuation.h"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <optional>
#include <unordered_map>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_SPINOR
#endif

#ifdef DEBUG
# define DEBUG_QUADRATIC_SPINOR
#endif

/*
  The spinor genera of a genus of quadratic lattices L of rank m >= 3 over a
  number field K (a complex place imposes no condition, theta being all
  of C^* / C^*2 = 1 there), as spinor_genera_in_genus of Hecke.jl (ported from
  the Magma package of Kirschmer), without the ray class group.

  The proper spinor genera of the genus are the classes of the ideles J of K
  modulo K^* J_L, J_L the ideles i with i_v in theta(O^+(L_v)) at every
  place v (O'Meara 102:7), theta the spinor norm; at a real place theta
  is R^* when V_v is indefinite and R_{>0} otherwise. J / K^* J_L is an
  F_2-space, and by class field theory its dual is the space Y of the y of
  K^* / K^*2 with (y, theta(O^+(L_v)))_v = 1 at every place v, the
  characters chi_y(i) = prod_v (y, i_v)_v. At a prime P outside S (the
  primes over 2 and those of det L) L_P is unimodular of rank >= 3, theta =
  O_P^* K_P^*2, so v_P(y) is even: y is in the group G_S of QuadraticGenera.h,
  and Y is the kernel of G_S -> V (squares at S and positive at the real
  places) plus the preimage of the y of W (the image of G_S in V) with
  (y_v, theta_v)_v = 1 at the places of S and y_v > 0 at the real places
  where V is indefinite. So the number of proper spinor genera is 2^dim Y,
  with no class group: W and the kernel are those of QuadGeneraComputeW.

  The local spinor norms, as F_2-subspaces of K_P^* / K_P^*2 (the bits of
  the places of QuadraticGenera.h):
  - P odd (Kneser 1956, Satz 3): with the Jordan blocks pi^{s_i} L_i, theta
    contains the units when some L_i has rank >= 2, and is then O_P^*
    K_P^*2 when the s_i have the same parity and K_P^* otherwise; when all
    have rank one, theta is spanned by the products n_i n_j of the norm
    generators n_i = pi^{s_i} u_i.
  - P dyadic (Beli 2003): from a good BONG b_1, ..., b_m of L_P, read off a
    maximal norm splitting into components of rank 1 and 2 (Beli 2003,
    Section 7; Hecke: maximal_norm_splitting, good_bong). When L_P has the
    property A (its Jordan components of rank <= 2 and 0 < u_j - u_i < 2
    (s_j - s_i) for i < j, u the norm valuations), theta is the sum of the
    G(b_{i+1} / b_i) and of (1 + P^alpha) K_P^*2, alpha the least (v(b_{i+2})
    - v(b_i)) / 2 over the even differences (Beli 2003, Theorem 1); otherwise
    it is K_P^* or O_P^* K_P^*2, decided by Beli 2002, Section 7, Theorem 3.
    The function G of Beli (2003, Definition 4) and the norm groups N(a)
    of the quadratic extensions depend on the classes and the valuations
    only, and are computed on the bits (DyadicSquareClasses).
  Hecke.jl's has_propertyA does not reject a Jordan component of rank
  above 2, which Beli's definition does: here it does.

  The improper spinor genera: an improper global isometry, the reflection
  tau_v in a vector v of L, and at each P of S the reflection in a norm
  generator w_P of L_P (in O(L_P)), give the idele h of components Q(v)
  Q(w_P) at S and Q(v) at the other primes, 1 at the real places; the
  improper spinor genera are J / K^* J_L <h>, of dual the y of Y with
  chi_y(h) = 1.

  The neighbours: a P-neighbour, P outside S (odd), is in the spinor genus
  shifted by the idele pi_P, on which chi_y is the quadratic character of
  y at P. So the P-neighbour graph of the isometry classes of the genus
  has 2^(dim Y - rank{h, pi_P}) connected components (by strong
  approximation for the spin group, P being isotropic for L_P unimodular
  of rank >= 3).

  The maximal norm splitting differs from that of Hecke.jl in the
  correction of a binary component i (beli_correction!): after x <- x + e
  (e the first vector of the component j), the vectors of j are made
  orthogonal to the new x and to y by adding combinations of the former x
  and y, and the second vector of a binary j is corrected (Hecke corrects
  the first one twice, by the new x).

  References:
  - M. Kneser, Klassenzahlen indefiniter quadratischer Formen in drei oder
    mehr Veränderlichen, Arch. Math. 7 (1956), 323-332. (Satz 3, the
    spinor norms at the odd primes)
  - C. N. Beli, Integral spinor norm groups over dyadic local fields, J.
    Number Theory 102 (2003), 125-182. (Definitions 1 and 4, Theorem 1)
  - C. N. Beli, Representations of integral quadratic forms over dyadic
    local fields, Electron. Res. Announc. AMS 12 (2006), 100-112, and his
    thesis (Ohio State, 2001). (BONGs, maximal norm splittings, the case
    without the property A)
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (Sections 55 and 101-102: the spinor norm, the spinor
    genera)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (QuadForm/Quad/GenusRep.jl: spinor_norm,
    good_bong, G_function, spinor_genera_in_genus)
 */

// A subspace of F_2^n, n <= 64, by an echelon basis: the rows have
// distinct highest bits and come by decreasing highest bit.
struct F2Span64 {
  std::vector<uint64_t> rows;
  static int top(uint64_t x) { return 63 - std::countl_zero(x); }
  uint64_t reduce(uint64_t x) const {
    for (uint64_t r : rows) {
      if ((x >> top(r)) & 1) {
        x ^= r;
      }
    }
    return x;
  }
  bool contains(uint64_t x) const { return reduce(x) == 0; }
  void add(uint64_t x) {
    x = reduce(x);
    if (x == 0) {
      return;
    }
    auto iter = rows.begin();
    while (iter != rows.end() && top(*iter) > top(x)) {
      iter++;
    }
    rows.insert(iter, x);
  }
  void add(F2Span64 const &U) {
    for (uint64_t r : U.rows) {
      add(r);
    }
  }
  size_t dim() const { return rows.size(); }
};

/*
  The intersection of U and W (Zassenhaus): each row u of U is reduced
  modulo W to r, and the r are reduced together, the sum s of the u
  following; an s whose r vanishes is in W.
 */
inline F2Span64 F2SpanIntersection(F2Span64 const &U, F2Span64 const &W) {
  struct Reduced {
    uint64_t r;
    uint64_t s;
  };
  std::vector<Reduced> piv;
  F2Span64 res;
  for (uint64_t u : U.rows) {
    Reduced x{W.reduce(u), u};
    for (auto const &p : piv) {
      if ((x.r >> F2Span64::top(p.r)) & 1) {
        x.r ^= p.r;
        x.s ^= p.s;
      }
    }
    if (x.r == 0) {
      res.add(x.s);
      continue;
    }
    auto iter = piv.begin();
    while (iter != piv.end() && F2Span64::top(iter->r) > F2Span64::top(x.r)) {
      iter++;
    }
    piv.insert(iter, x);
  }
  return res;
}

// The square classes at a dyadic prime, on the bits of DyadicSquareClasses:
// all of them, the units, and the class of a nonzero element.
inline F2Span64 DyadicSpinorAll(DyadicSquareClassData const &D) {
  F2Span64 res;
  for (int b = 0; b < D.dim(); b++) {
    res.add(uint64_t(1) << b);
  }
  return res;
}

inline F2Span64 DyadicSpinorUnits(DyadicSquareClassData const &D) {
  F2Span64 res;
  for (int b = 1; b < D.dim(); b++) {
    res.add(uint64_t(1) << b);
  }
  return res;
}

inline F2Span64 DyadicSpinorSpan(uint64_t x) {
  F2Span64 res;
  res.add(x);
  return res;
}

// The order of the relative quadratic defect d(x) / x of a class:
// 0 at an odd valuation, +infinity for the squares.
inline Valuation DyadicRelativeDefect(DyadicSquareClassData const &D, uint64_t x) {
  if (x & 1) {
    return 0;
  }
  return DyadicUnitDefect(D, x);
}

/*
  (1 + P^k) K_P^*2 / K_P^*2 (Beli 2003, Definition 1): the classes of
  relative quadratic defect of order >= k, the span of the bits of the odd
  levels w >= k and of 1 + 4 delta (defect 4, of order 2 e) when 2 e >= k;
  everything when k <= 0.
 */
inline F2Span64 DyadicOnePlusPower(DyadicSquareClassData const &D, int k) {
  if (k <= 0) {
    return DyadicSpinorAll(D);
  }
  F2Span64 res;
  for (int kk = 0; kk < D.e; kk++) {
    if (2 * kk + 1 >= k) {
      for (int j = 0; j < D.f; j++) {
        res.add(uint64_t(1) << DyadicLevelBit(D.f, kk, j));
      }
    }
  }
  if (2 * D.e >= k) {
    res.add(uint64_t(1) << DyadicTraceBit(D.e, D.f));
  }
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
  for (uint64_t r : res.rows) {
    if (DyadicRelativeDefect(D, r) < k) {
      std::cerr << "QSPIN: a class of (1 + P^" << k << ") has a smaller "
                   "relative defect\n";
      throw TerminalException{1};
    }
  }
#endif
  return res;
}

// N(a): the norms of K_P(sqrt a) modulo the squares, the x with (a, x) = 1.
inline F2Span64 DyadicNormGroup(DyadicSquareClassData const &D, uint64_t a) {
  F2Span64 res;
  std::optional<int> pivot;
  for (int b = 0; b < D.dim(); b++) {
    uint64_t x = uint64_t(1) << b;
    if (DyadicHilbert(D, a, x) == 1) {
      res.add(x);
    } else if (!pivot) {
      pivot = b;
    } else {
      res.add(x ^ (uint64_t(1) << *pivot));
    }
  }
  return res;
}

/*
  The function G of Beli (2003, Definition 4) at a nonzero a, from v(a) and
  the classes of a and -a (the cases of G_function of Hecke.jl, the
  comparisons with the halves and quarters multiplied out).
 */
template <typename T>
F2Span64 BeliG(ElemE<T> const &a, PrimeIdealLocal<T> &P,
               DyadicSquareClasses<T> const &C) {
  DyadicSquareClassData const &D = C.data;
  NumberField<T> const &K = P.K;
  int e = D.e;
  int R = LocalVal(a, P).value();
  uint64_t ca = DyadicSquareClassOf(a, C, P);
  uint64_t cm1 = DyadicSquareClassOf(ENeg(EOne(K), K), C, P);
  uint64_t cma = ca ^ cm1;
  bool minus_a_square = (cma == 0);
  // finite unless -a is a square (cma = 0)
  Valuation d = minus_a_square ? Valuation::infinite() : DyadicRelativeDefect(D, cma);
  // a in the set A of Beli (2003, Lemma 3.5): D(-a) in O_P, or -a a
  // square and v(a) >= -2 e
  bool in_A = minus_a_square ? (R >= -2 * e) : (R + d >= 0);
  if (!in_A) {
    return DyadicNormGroup(D, cma);
  }
  if (R == -2 * e && ca == cm1) {
    return DyadicSpinorUnits(D);
  }
  if (R > 4 * e) {
    return DyadicSpinorSpan(ca);
  }
  if (R > 2 * e) {
    if (!minus_a_square && 2 * d.value() <= 4 * e - R) {
      F2Span64 U = DyadicOnePlusPower(D, R + d.value() - 2 * e);
      U.add(ca);
      return F2SpanIntersection(DyadicNormGroup(D, cma), U);
    }
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
    if (R % 2 != 0) {
      std::cerr << "QSPIN: case B of the function G at an odd valuation\n";
      throw TerminalException{1};
    }
#endif
    F2Span64 U = DyadicOnePlusPower(D, R / 2);
    U.add(ca);
    return U;
  }
  if (!minus_a_square && 2 * d.value() <= 2 * e - R) {
    return DyadicNormGroup(D, cma);
  }
  if (!minus_a_square && 4 * d.value() <= 6 * e - R) {
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
    if (R % 2 != 0) {
      std::cerr << "QSPIN: case D of the function G at an odd valuation\n";
      throw TerminalException{1};
    }
#endif
    return F2SpanIntersection(DyadicNormGroup(D, cma),
                              DyadicOnePlusPower(D, R / 2 + d.value() - e));
  }
  // the floor of e / 2 - R / 4, 2 e - R >= 0 here
  return DyadicOnePlusPower(D, e - (2 * e - R) / 4);
}

/*
  A splitting of a lattice at a dyadic prime into orthogonal components of
  rank 1 and 2: the Gram matrix A of a basis, the rows of JJ the vectors of
  the components on that basis, the component k being the rows start[k],
  ..., start[k] + size[k] - 1, and G[k] its Gram matrix.
 */
template <typename T> struct DyadicSplitting {
  FieldGram<T> A;
  std::vector<std::vector<ElemE<T>>> JJ;
  std::vector<size_t> start;
  std::vector<size_t> size;
  std::vector<FieldGram<T>> G;
};

template <typename T>
ElemE<T> DyadicSplittingForm(DyadicSplitting<T> const &S,
                             std::vector<ElemE<T>> const &x,
                             std::vector<ElemE<T>> const &y,
                             NumberField<T> const &K) {
  ElemE<T> res = EZero(K);
  for (size_t i = 0; i < S.A.n; i++) {
    if (EIsZero(x[i], K)) {
      continue;
    }
    for (size_t j = 0; j < S.A.n; j++) {
      if (!EIsZero(y[j], K)) {
        res = EAdd(res, EMul(EMul(x[i], S.A(i, j), K), y[j], K), K);
      }
    }
  }
  return res;
}

template <typename T>
void DyadicSplittingUpdate(DyadicSplitting<T> &S, size_t k,
                           NumberField<T> const &K) {
  FieldGram<T> H(S.size[k], K);
  for (size_t a = 0; a < S.size[k]; a++) {
    for (size_t b = 0; b < S.size[k]; b++) {
      H(a, b) = DyadicSplittingForm(S, S.JJ[S.start[k] + a],
                                    S.JJ[S.start[k] + b], K);
    }
  }
  S.G[k] = H;
}

template <typename T>
std::vector<ElemE<T>> DyadicRowCombination(std::vector<ElemE<T>> x,
                                           ElemE<T> const &c,
                                           std::vector<ElemE<T>> const &y,
                                           NumberField<T> const &K) {
  for (size_t u = 0; u < x.size(); u++) {
    x[u] = EAdd(x[u], EMul(c, y[u], K), K);
  }
  return x;
}

// The order of the scale of each component, the least order of its entries.
template <typename T>
std::vector<int> DyadicSplittingScales(DyadicSplitting<T> const &S,
                                       PrimeIdealLocal<T> &P) {
  std::vector<int> res;
  for (auto const &H : S.G) {
    Valuation v = Valuation::infinite();
    for (auto const &x : H.entries) {
      v = std::min(v, LocalVal(x, P));
    }
    // a nondegenerate component
    res.push_back(v.value());
  }
  return res;
}

/*
  The orders of the norms of the components (the norm of a component is
  spanned by its diagonal and twice its scale) and, upscaled, of n(L^{s_i})
  (O'Meara, Section 82 I): the diagonal entries of the components j < i
  multiplied by pi^{2 (s_i - s_j)} (Hecke: _scales_and_norms,
  _norm_upscaled).
 */
struct DyadicSplittingNorms {
  std::vector<int> sL;
  std::vector<int> norm;
  std::vector<int> upscaled;
};

template <typename T>
DyadicSplittingNorms DyadicSplittingNormsOf(DyadicSplitting<T> const &S,
                                               PrimeIdealLocal<T> &P) {
  int e = P.e;
  DyadicSplittingNorms res{DyadicSplittingScales(S, P), {}, {}};
  size_t t = S.G.size();
  for (size_t i = 0; i < t; i++) {
    Valuation vd = Valuation::infinite();
    for (size_t a = 0; a < S.G[i].n; a++) {
      vd = std::min(vd, LocalVal(S.G[i](a, a), P));
    }
    Valuation twice_scale = e + res.sL[i];
    res.norm.push_back(std::min(vd, twice_scale).value());
    Valuation vu = Valuation::infinite();
    for (size_t j = 0; j < t; j++) {
      int shift = (j < i) ? 2 * (res.sL[i] - res.sL[j]) : 0;
      for (size_t a = 0; a < S.G[j].n; a++) {
        vu = std::min(vu, LocalVal(S.G[j](a, a), P) + shift);
      }
    }
    res.upscaled.push_back(std::min(vu, twice_scale).value());
  }
  return res;
}

/*
  The correction of Beli of the binary component i by the component j:
  x <- x + e_j (x, y the vectors of i, e_j the first vector of j, a norm
  generator of j when j is binary), then the vectors of j made orthogonal
  to i by combinations of the former x and y, of coefficients (-B(e, x'),
  0) G_i^{-1}, integral.
 */
template <typename T>
void BeliCorrection(DyadicSplitting<T> &S, size_t i, size_t j,
                    PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  size_t si = S.start[i], sj = S.start[j];
  if (S.size[j] == 2 &&
      LocalVal(S.G[j](0, 0), P) > LocalVal(S.G[j](1, 1), P)) {
    std::swap(S.JJ[sj], S.JJ[sj + 1]);
    DyadicSplittingUpdate(S, j, K);
  }
  FieldGram<T> const Gi = S.G[i];
  ElemE<T> det = ESub(EMul(Gi(0, 0), Gi(1, 1), K), EMul(Gi(0, 1), Gi(1, 0), K), K);
  ElemE<T> det_inv = EInv(det, K);
  // the first row of G_i^{-1}
  ElemE<T> gi00 = EMul(Gi(1, 1), det_inv, K);
  ElemE<T> gi01 = ENeg(EMul(Gi(0, 1), det_inv, K), K);
  std::vector<ElemE<T>> x_old = S.JJ[si], y_old = S.JJ[si + 1];
  auto orthogonalize = [&](size_t row, ElemE<T> const &b) -> void {
    ElemE<T> lambda = ENeg(EMul(b, gi00, K), K);
    ElemE<T> mu = ENeg(EMul(b, gi01, K), K);
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
    if (LocalVal(lambda, P) < 0 || LocalVal(mu, P) < 0) {
      std::cerr << "QSPIN: a correction of Beli with non-integral "
                   "coefficients\n";
      throw TerminalException{1};
    }
#endif
    S.JJ[row] = DyadicRowCombination(S.JJ[row], lambda, x_old, K);
    S.JJ[row] = DyadicRowCombination(S.JJ[row], mu, y_old, K);
  };
  ElemE<T> b0 = S.G[j](0, 0);
  std::optional<ElemE<T>> b1;
  if (S.size[j] == 2) {
    b1 = S.G[j](0, 1);
  }
  S.JJ[si] = DyadicRowCombination(S.JJ[si], EOne(K), S.JJ[sj], K);
  orthogonalize(sj, b0);
  if (b1) {
    orthogonalize(sj + 1, *b1);
  }
  DyadicSplittingUpdate(S, i, K);
  DyadicSplittingUpdate(S, j, K);
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
  for (size_t a = 0; a < S.size[i]; a++) {
    for (size_t b = 0; b < S.size[j]; b++) {
      if (!EIsZero(DyadicSplittingForm(S, S.JJ[si + a], S.JJ[sj + b], K), K)) {
        std::cerr << "QSPIN: the components are not orthogonal after a "
                     "correction of Beli\n";
        throw TerminalException{1};
      }
    }
  }
#endif
}

// The reversal of the order of the components, and their rescaling by
// pi^{-s_k} (to the dual lattice and back).
template <typename T>
void DyadicSplittingDualize(DyadicSplitting<T> &S, PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  std::vector<int> sL = DyadicSplittingScales(S, P);
  for (size_t k = 0; k < S.G.size(); k++) {
    ElemE<T> c = PiPower(-sL[k], P);
    for (size_t a = 0; a < S.size[k]; a++) {
      for (auto &x : S.JJ[S.start[k] + a]) {
        x = EMul(x, c, K);
      }
    }
    DyadicSplittingUpdate(S, k, K);
  }
}

template <typename T> void DyadicSplittingReverse(DyadicSplitting<T> &S) {
  std::reverse(S.start.begin(), S.start.end());
  std::reverse(S.size.begin(), S.size.end());
  std::reverse(S.G.begin(), S.G.end());
}

/*
  A maximal norm splitting of the lattice of Gram matrix H at the dyadic
  prime P (Beli; Hecke: maximal_norm_splitting): from a Jordan splitting
  into components of rank 1 and 2 (LocalJordanSplit), a binary component
  i whose norm is not that of L^{s_i} is corrected by the component j of
  least v(a_j) (j > i) or 2 (s_i - s_j) + v(a_j) (j < i), on the dual
  lattice in the second case. Returns the Gram matrices of the components.
 */
template <typename T>
std::vector<FieldGram<T>> DyadicMaximalNormSplitting(FieldGram<T> const &H,
                                                     PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  std::vector<LocalJordanComponent<T>> comps =
      LocalJordanSplit(H, P, JordanForm::Quadratic);
  DyadicSplitting<T> S;
  size_t n = 0;
  for (auto const &C : comps) {
    for (auto const &Gp : C.pieces) {
      S.start.push_back(n);
      S.size.push_back(Gp.n);
      S.G.push_back(Gp);
      n += Gp.n;
    }
  }
  S.A = FieldGram<T>(n, K);
  for (size_t k = 0; k < S.G.size(); k++) {
    for (size_t a = 0; a < S.size[k]; a++) {
      for (size_t b = 0; b < S.size[k]; b++) {
        S.A(S.start[k] + a, S.start[k] + b) = S.G[k](a, b);
      }
    }
  }
  for (size_t r = 0; r < n; r++) {
    std::vector<ElemE<T>> row(n, EZero(K));
    row[r] = EOne(K);
    S.JJ.push_back(row);
  }
  size_t t = S.G.size();
  if (std::all_of(S.size.begin(), S.size.end(), [](size_t z) { return z == 1; })) {
    return S.G;
  }
  [[maybe_unused]] size_t n_fail_prev = t + 1;
  while (true) {
    DyadicSplittingNorms nm = DyadicSplittingNormsOf(S, P);
    std::vector<size_t> fail;
    for (size_t i = 0; i < t; i++) {
      if (nm.upscaled[i] < nm.norm[i]) {
        fail.push_back(i);
      }
    }
    if (fail.empty()) {
      break;
    }
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
    if (fail.size() >= n_fail_prev) {
      std::cerr << "QSPIN: the corrections of Beli do not reduce the "
                   "failures of the norm condition\n";
      throw TerminalException{1};
    }
    n_fail_prev = fail.size();
#endif
    size_t i = fail[0];
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
    if (S.size[i] != 2) {
      std::cerr << "QSPIN: a unary component violates the norm condition\n";
      throw TerminalException{1};
    }
#endif
    // the j of least value, those after i first (as Hecke.jl)
    std::optional<size_t> best_j;
    Valuation best = Valuation::infinite();
    auto consider = [&](size_t j, int val) -> void {
      if (!best_j || val < best) {
        best = val;
        best_j = j;
      }
    };
    for (size_t k = i + 1; k < t; k++) {
      consider(k, nm.norm[k]);
    }
    for (size_t k = 0; k < i; k++) {
      consider(k, 2 * (nm.sL[i] - nm.sL[k]) + nm.norm[k]);
    }
    size_t j = *best_j;
    if (j > i) {
      BeliCorrection(S, i, j, P);
    } else {
      DyadicSplittingDualize(S, P);
      DyadicSplittingReverse(S);
      BeliCorrection(S, t - 1 - i, t - 1 - j, P);
      DyadicSplittingReverse(S);
      DyadicSplittingDualize(S, P);
    }
  }
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
  {
    // the components are orthogonal and give a lattice isometric to H
    FieldGram<T> B(n, K);
    for (size_t k = 0; k < t; k++) {
      for (size_t a = 0; a < S.size[k]; a++) {
        for (size_t b = 0; b < S.size[k]; b++) {
          B(S.start[k] + a, S.start[k] + b) = S.G[k](a, b);
        }
      }
    }
    for (size_t k1 = 0; k1 < t; k1++) {
      for (size_t k2 = k1 + 1; k2 < t; k2++) {
        for (size_t a = 0; a < S.size[k1]; a++) {
          for (size_t b = 0; b < S.size[k2]; b++) {
            if (!EIsZero(DyadicSplittingForm(S, S.JJ[S.start[k1] + a],
                                             S.JJ[S.start[k2] + b], K), K)) {
              std::cerr << "QSPIN: the maximal norm splitting is not "
                           "orthogonal\n";
              throw TerminalException{1};
            }
          }
        }
      }
    }
    QuadKirschmerSymbol<T> s1 = KirschmerSymbolDyadic(H, P, P.F);
    QuadKirschmerSymbol<T> s2 = KirschmerSymbolDyadic(B, P, P.F);
    if (!IsLocallyIsometricDyadic(s1, s2, P, P.F)) {
      std::cerr << "QSPIN: the maximal norm splitting is not a splitting "
                   "of the lattice\n";
      throw TerminalException{1};
    }
  }
#endif
  return S.G;
}

/*
  A good BONG (basis of norm generators, Beli) of the lattice of Gram
  matrix H at the dyadic prime P, from a maximal norm splitting: a unary
  component <a> gives a, a binary modular one of norm generator n (an
  entry of its diagonal, or the norm of the sum of its vectors) and
  determinant d gives n, d / n (Beli, Lemma 3.3; Hecke: good_bong,
  _make_bong_dim_2).
 */
template <typename T>
std::vector<ElemE<T>> DyadicGoodBong(FieldGram<T> const &H,
                                     PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  std::vector<ElemE<T>> bong;
  for (auto const &Gk : DyadicMaximalNormSplitting(H, P)) {
    if (Gk.n == 1) {
      bong.push_back(Gk(0, 0));
      continue;
    }
    // a diagonal entry may be 0, the component is nondegenerate
    Valuation v00 = LocalVal(Gk(0, 0), P), v11 = LocalVal(Gk(1, 1), P);
    Valuation vn = std::min({v00, v11, LocalVal(Gk(0, 1), P) + P.e});
    ElemE<T> nrm;
    if (v00 == vn) {
      nrm = Gk(0, 0);
    } else if (v11 == vn) {
      nrm = Gk(1, 1);
    } else {
      nrm = EAdd(EAdd(Gk(0, 0), Gk(1, 1), K), EScale(T(2), Gk(0, 1), K), K);
    }
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
    if (LocalVal(nrm, P) != vn) {
      std::cerr << "QSPIN: no norm generator found in a binary component\n";
      throw TerminalException{1};
    }
#endif
    ElemE<T> det = ESub(EMul(Gk(0, 0), Gk(1, 1), K), EMul(Gk(0, 1), Gk(1, 0), K), K);
    bong.push_back(nrm);
    bong.push_back(EMul(det, EInv(nrm, K), K));
  }
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
  for (size_t i = 0; i + 2 < bong.size(); i++) {
    if (LocalVal(bong[i], P) > LocalVal(bong[i + 2], P)) {
      std::cerr << "QSPIN: the BONG is not good\n";
      throw TerminalException{1};
    }
  }
#endif
  return bong;
}

/*
  Property A of Beli: the Jordan components of rank <= 2 and 0 < u_j - u_i <
  2 (s_j - s_i) for i < j, u the orders of the (upscaled) norms of the
  symbol of Kirschmer.
 */
template <typename T>
bool DyadicHasPropertyA(QuadKirschmerSymbol<T> const &S) {
  size_t t = S.dims.size();
  for (size_t i = 0; i < t; i++) {
    if (S.dims[i] > 2) {
      return false;
    }
    for (size_t j = i + 1; j < t; j++) {
      int du = S.uL[j] - S.uL[i], ds = S.sL[j] - S.sL[i];
      if (!(0 < du && du < 2 * ds)) {
        return false;
      }
    }
  }
  return true;
}

// theta(O^+(L_P)) at the dyadic prime P, L_P of Gram matrix H.
template <typename T>
F2Span64 DyadicSpinorNorm(FieldGram<T> const &H, PrimeIdealLocal<T> &P,
                          DyadicSquareClasses<T> const &C) {
  NumberField<T> const &K = P.K;
  DyadicSquareClassData const &D = C.data;
  int e = P.e;
  std::vector<ElemE<T>> bong = DyadicGoodBong(H, P);
  size_t n = bong.size();
  std::vector<int> vb;
  for (auto const &b : bong) {
    // the elements of a bong are nonzero
    vb.push_back(LocalVal(b, P).value());
  }
  auto ratio = [&](size_t i) -> ElemE<T> {
    return EMul(bong[i + 1], EInv(bong[i], K), K);
  };
  if (!DyadicHasPropertyA(KirschmerSymbolDyadic(H, P, P.F))) {
    // Beli 2002, Section 7, Theorem 3: K_P^* or O_P^* K_P^*2
    for (size_t i = 0; i + 1 < n; i++) {
      for (uint64_t r : BeliG(ratio(i), P, C).rows) {
        if (r & 1) {
          return DyadicSpinorAll(D);
        }
      }
    }
    for (size_t i = 0; i + 2 < n; i++) {
      if (vb[i] == vb[i + 2]) {
        int half = (vb[i + 1] - vb[i]) / 2;
        if (ResInt(half, 2) != ResInt(e, 2)) {
          return DyadicSpinorAll(D);
        }
      }
    }
    return DyadicSpinorUnits(D);
  }
  // Beli 2003, Theorem 1
  F2Span64 SN;
  for (size_t i = 0; i + 1 < n; i++) {
    SN.add(BeliG(ratio(i), P, C));
  }
  std::optional<int> alpha;
  for (size_t i = 0; i + 2 < n; i++) {
    int dv = vb[i + 2] - vb[i];
    if (dv % 2 == 0 && (!alpha || dv / 2 < *alpha)) {
      alpha = dv / 2;
    }
  }
  if (alpha) {
    SN.add(DyadicOnePlusPower(D, *alpha));
  }
  return SN;
}

// The class of a Jordan block of rank one at an odd prime: bit 0 the
// parity of the scale, bit 1 a non-square unit part.
inline uint64_t OddBlockClass(LocalJordanBlock const &b) {
  return ((b.scale % 2 != 0) ? uint64_t(1) : uint64_t(0)) |
         ((b.det == -1) ? uint64_t(2) : uint64_t(0));
}

// theta(O^+(L_P)) at an odd prime P, from the local symbol (Kneser).
inline F2Span64 OddSpinorNorm(LocalSymbol const &ls) {
  F2Span64 res;
  bool rank2 = false, parities = false;
  for (auto const &b : ls.blocks) {
    if (b.rank >= 2) {
      rank2 = true;
    }
    if ((b.scale - ls.blocks[0].scale) % 2 != 0) {
      parities = true;
    }
  }
  if (rank2) {
    res.add(2);
    if (parities) {
      res.add(1);
    }
    return res;
  }
  uint64_t n0 = OddBlockClass(ls.blocks[0]);
  for (auto const &b : ls.blocks) {
    res.add(OddBlockClass(b) ^ n0);
  }
  return res;
}

/*
  The spinor genera of the genus of L: Y the dual of the proper spinor
  genera (combinations of the l_y of the global data gd of S), h the
  improper shift on the elements of Y, and the key of S in the cache of
  the global data.
 */
template <typename Tint> struct QuadSpinorGenera {
  std::vector<QuadGeneraPrimeKey<Tint>> key_S;
  std::vector<F2Vector> Y;
  std::vector<bool> h;
  // the number of negative entries of a diagonal form of V at each real
  // place, of the order of gd.signs
  std::vector<int> n_neg;
  // the numbers of proper and improper spinor genera are 2^dim
  size_t dim_proper() const { return Y.size(); }
  size_t dim_improper() const {
    return Y.size() - (std::find(h.begin(), h.end(), true) != h.end() ? 1 : 0);
  }
};

// The quadratic character of the combination c of the l_y at the odd
// prime (ell, k) outside S.
template <typename T, typename Tint>
bool QuadSpinorChi(QuadGeneraGlobalData<T, Tint> &gd, Tint const &ell,
                   size_t k, F2Vector const &c) {
  bool res = false;
  for (size_t i = 0; i < gd.l_y.size(); i++) {
    if (c.get(i) && QuadGeneraChi(gd, ell, k, gd.l_y[i])) {
      res = !res;
    }
  }
  return res;
}

template <typename T, typename Tint>
QuadSpinorGenera<Tint> QuadSpinorGeneraOfOrderLattice(
    OrderLattice<T, Tint> const &L,
    std::unordered_map<std::vector<QuadGeneraPrimeKey<Tint>>, QuadGeneraGlobalData<T, Tint>> &gd_cache,
    std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  NumberField<T> const &K = ord.field;
  QuadLatticePrimesS<Tint> ps = QuadLatticePrimesSOf(L, gd_cache, os);
  QuadGeneraGlobalData<T, Tint> &gd = gd_cache.find(ps.key_S)->second;
  int m = ps.m;
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
  if (m < 3) {
    std::cerr << "QSPIN: the spinor genera need a rank >= 3\n";
    throw TerminalException{1};
  }
#endif
  // the local spinor norms and the norm generators at the places of S
  std::vector<F2Span64> theta;
  std::vector<uint64_t> norm_gen;
  for (auto &pl : gd.places) {
    if (pl.dyadic) {
      QuadDyadicLocalData<T> Dl =
          QuadDyadicLocalDataOfOrderLattice(L, gd.above(pl.ell), pl.i_P);
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
      if (Dl.C.data != pl.dyadic->C.data) {
        std::cerr << "QSPIN: the square classes of the lattice and of the "
                     "place differ\n";
        throw TerminalException{1};
      }
#endif
      theta.push_back(DyadicSpinorNorm(Dl.H, Dl.P, Dl.C));
      // a norm generator: the diagonal entries of a Jordan splitting and
      // the norms x + y of its binary pieces
      std::optional<ElemE<T>> best;
      Valuation best_v = Valuation::infinite();
      auto consider = [&](ElemE<T> const &x) -> void {
        Valuation v = LocalVal(x, Dl.P);
        if (v < best_v) {
          best_v = v;
          best = x;
        }
      };
      for (auto const &C : LocalJordanSplit(Dl.H, Dl.P, JordanForm::Quadratic)) {
        for (auto const &Gp : C.pieces) {
          for (size_t a = 0; a < Gp.n; a++) {
            consider(Gp(a, a));
          }
          if (Gp.n == 2) {
            consider(EAdd(EAdd(Gp(0, 0), Gp(1, 1), K),
                          EScale(T(2), Gp(0, 1), K), K));
          }
        }
      }
      norm_gen.push_back(DyadicSquareClassOf(*best, Dl.C, Dl.P));
    } else {
      LocalSymbol const &ls = ps.entries.at({pl.ell, pl.i_P}).sym;
      theta.push_back(OddSpinorNorm(ls));
      LocalJordanBlock const &b0 = ls.blocks[0];
      norm_gen.push_back((b0.scale % 2 != 0 ? uint64_t(1) : uint64_t(0)) |
                         ((b0.rank == 1 && b0.det == -1) ? uint64_t(2) : uint64_t(0)));
    }
  }
  // the real places where V is indefinite
  std::vector<MyVector<Tint>> l_v = HermLocalBasis(L, Tint(3));
  FieldGram<T> HK(l_v.size(), K);
  for (size_t i = 0; i < l_v.size(); i++) {
    for (size_t j = 0; j < l_v.size(); j++) {
      HK(i, j) = ord.to_theta(L.form(l_v[i], l_v[j]));
    }
  }
  size_t n_real = gd.signs.n_real();
  std::vector<int> n_neg(n_real, 0);
  for (auto const &x : DiagonalizeK(HK, K)) {
    std::vector<bool> neg = gd.signs.negative(x);
    for (size_t i = 0; i < n_real; i++) {
      if (neg[i]) {
        n_neg[i]++;
      }
    }
  }
  // the conditions on an element of W of image x
  auto conditions = [&](F2Vector const &x) -> F2Vector {
    F2Vector res;
    size_t pos = 0;
    for (size_t ip = 0; ip < gd.places.size(); ip++) {
      auto const &pl = gd.places[ip];
      uint64_t xb = x.bits(pl.offset, pl.dim);
      for (uint64_t t : theta[ip].rows) {
        if (QuadGeneraPlaceHilbert(pl, xb, t) == -1) {
          res.flip(pos);
        }
        pos++;
      }
    }
    for (size_t i = 0; i < n_real; i++) {
      if (n_neg[i] > 0 && n_neg[i] < m && x.get(gd.real_offset + i)) {
        res.flip(pos);
      }
      pos++;
    }
    return res;
  };
  QuadSpinorGenera<Tint> res{ps.key_S, {}, {}, n_neg};
  // the combinations of the rows of W with no condition violated
  F2Echelon E;
  for (size_t r = 0; r < gd.W.rows.size(); r++) {
    if (gd.W.pivots[r] >= gd.dim_V) {
      continue;
    }
    F2Vector c = gd.W.combs[r];
    if (!E.insert(conditions(gd.W.rows[r]), c)) {
      res.Y.push_back(c);
    }
  }
  for (auto const &z : gd.ker) {
    res.Y.push_back(z);
  }
  // the improper shift: v a vector of L of nonzero norm q, a basis vector
  // or a sum of two (q(e_i + e_j) = 2 B(e_i, e_j) when the q(e_i) vanish,
  // nonzero for some i, j as the form is nondegenerate)
  MyVector<Tint> q_e;
  {
    int N = L.n();
    std::optional<MyVector<T>> opt_q;
    for (int i = 0; i < N && !opt_q; i++) {
      for (int j = i; j < N && !opt_q; j++) {
        MyVector<Tint> b = ZeroVector<Tint>(N);
        b(i) += 1;
        if (j > i) {
          b(j) += 1;
        }
        MyVector<T> q = L.form(b, b);
        if (!IsZeroVector(q)) {
          opt_q = q;
        }
      }
    }
#ifdef SANITY_CHECK_QUADRATIC_SPINOR
    if (!opt_q) {
      std::cerr << "QSPIN: no vector of nonzero norm, the form is degenerate\n";
      throw TerminalException{1};
    }
#endif
    q_e = UniversalVectorConversion<Tint, T>(*opt_q);
  }
  MyVector<T> q_T = UniversalVectorConversion<T, Tint>(q_e);
  std::vector<uint64_t> q_bits;
  for (auto &pl : gd.places) {
    q_bits.push_back(QuadGeneraPlaceBits(gd, pl, q_T));
  }
  // the primes outside S where q has an odd valuation
  std::vector<QuadGeneraPrimeKey<Tint>> odd_q;
  for (Tint const &ell : QuadGeneraNormPrimes(ord, q_e)) {
    std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
    for (size_t k = 0; k < l_prime.size(); k++) {
      // q is nonzero (a prime of its norm)
      if (!gd.in_S(ell, k) && PrimeIdealVal(ord, l_prime[k], q_T).value() % 2 != 0) {
        odd_q.push_back({ell, k});
      }
    }
  }
  for (auto const &c : res.Y) {
    // the image of the element of c in V
    F2Vector img;
    for (size_t i = 0; i < gd.l_y.size(); i++) {
      if (c.get(i)) {
        img.add(QuadGeneraImage(gd, gd.l_y[i]));
      }
    }
    int val = 1;
    for (size_t ip = 0; ip < gd.places.size(); ip++) {
      auto const &pl = gd.places[ip];
      val *= QuadGeneraPlaceHilbert(pl, img.bits(pl.offset, pl.dim),
                                    q_bits[ip] ^ norm_gen[ip]);
    }
    for (auto const &[ell, k] : odd_q) {
      if (QuadSpinorChi(gd, ell, k, c)) {
        val = -val;
      }
    }
    res.h.push_back(val == -1);
  }
#ifdef DEBUG_QUADRATIC_SPINOR
  os << "QSPIN: dim Y=" << res.Y.size() << ", kernel " << gd.ker.size()
     << ", improper shift " << (res.dim_improper() < res.dim_proper()) << "\n";
#endif
  return res;
}

/*
  The connected components of the P-neighbour graph of the isometry
  classes of the genus, P = (ell, k) a prime outside S: they are 2^k, k =
  dim Y - rank{h, pi_P} the dimension returned.
 */
template <typename T, typename Tint>
size_t QuadSpinorNeighborComponentsDim(QuadSpinorGenera<Tint> const &sg,
                                    QuadGeneraGlobalData<T, Tint> &gd,
                                    Tint const &ell, size_t k) {
  F2Echelon E;
  F2Vector h, delta;
  for (size_t j = 0; j < sg.Y.size(); j++) {
    if (sg.h[j]) {
      h.flip(j);
    }
    if (QuadSpinorChi(gd, ell, k, sg.Y[j])) {
      delta.flip(j);
    }
  }
  E.insert(h);
  E.insert(delta);
  return sg.Y.size() - E.rows.size();
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICSPINOR_H_
// clang-format on
