// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSSEED_H_
#define SRC_GENERA_HERMITIANGENUSSEED_H_

// clang-format off
#include "HermitianGenusSymbol.h"
#include <limits>
#include <optional>
#include <deque>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_HERMITIAN_GENUS_SEED
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_HERMITIAN_GENUS_SEED
#endif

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
  The result is checked against the symbol at every prime.
 */

// The primes of O_E above each ell, kept so that their indices stay fixed.
template <typename T, typename Tint> struct HermPrimeCache {
  NumberFieldOrder<T, Tint> const *ord;
  std::map<Tint, std::vector<HermIdealPrime<Tint>>> primes;
  std::vector<HermIdealPrime<Tint>> const &at(Tint const &ell) {
    auto iter = primes.find(ell);
    if (iter == primes.end()) {
      iter = primes.emplace(ell, HermIdealPrimesAbove(*ord, ell)).first;
    }
    return iter->second;
  }
};

// A prime of K_0: the rational prime and the index of a prime of E above it.
template <typename Tint> struct HermK0Ref {
  Tint ell;
  size_t i_P;
  bool operator<(HermK0Ref const &o) const {
    return std::make_pair(ell, i_P) < std::make_pair(o.ell, o.i_P);
  }
  bool operator==(HermK0Ref const &o) const {
    return ell == o.ell && i_P == o.i_P;
  }
};

// The representative i_P of the prime of K_0 under the prime j of E.
template <typename Tint>
size_t HermK0Representative(std::vector<HermIdealPrime<Tint>> const &l_prime,
                            size_t j) {
  return std::min(j, l_prime[j].conj_index);
}

/*
  The parsed symbol: for each prime, ell, the element named (theta
  coordinates, empty for ell alone) and the local symbol.
 */
template <typename T, typename Tint> struct HermSymbolInput {
  int m;
  std::vector<Tint> l_ell;
  std::vector<std::vector<T>> l_elt;
  std::vector<HermLocalSymbol> l_sym;
};

inline std::string HermTrim(std::string const &s) {
  size_t a = s.find_first_not_of(" \t\n");
  if (a == std::string::npos) {
    return "";
  }
  size_t b = s.find_last_not_of(" \t\n");
  return s.substr(a, b - a + 1);
}

template <typename T, typename Tint>
HermSymbolInput<T, Tint> ParseHermSymbol(std::string const &str) {
  HermSymbolInput<T, Tint> res;
  std::vector<std::string> parts = STRING_Split(str, ";");
  if (parts.empty()) {
    std::cerr << "HERMSEED: empty symbol\n";
    throw TerminalException{1};
  }
  std::string head = HermTrim(parts[0]);
  if (head.substr(0, 2) != "m=") {
    std::cerr << "HERMSEED: the symbol must start with m=<rank>\n";
    throw TerminalException{1};
  }
  res.m = ParseScalar<int>(head.substr(2));
  for (size_t i = 1; i < parts.size(); i++) {
    std::string part = HermTrim(parts[i]);
    if (part.empty()) {
      continue;
    }
    // the prime name ends at the ':' following its closing parenthesis
    size_t pos_colon = part.find(':', part[0] == '(' ? part.find(')') : 0);
    std::string name = HermTrim(part.substr(0, pos_colon));
    std::string blocks = HermTrim(part.substr(pos_colon + 1));
    std::vector<T> elt;
    Tint ell;
    if (name[0] == '(') {
      size_t pos_comma = name.find(',');
      ell = ParseScalar<Tint>(name.substr(1, pos_comma - 1));
      size_t a = name.find('['), b = name.find(']');
      for (auto &c : STRING_Split(name.substr(a + 1, b - a - 1), ",")) {
        elt.push_back(ParseScalar<T>(HermTrim(c)));
      }
    } else {
      ell = ParseScalar<Tint>(name);
    }
    HermLocalSymbol sym;
    size_t pos = 0;
    while ((pos = blocks.find('(', pos)) != std::string::npos) {
      size_t end = blocks.find(')', pos);
      std::vector<std::string> f =
          STRING_Split(blocks.substr(pos + 1, end - pos - 1), ",");
      if (f.size() != 3 && f.size() != 4) {
        std::cerr << "HERMSEED: a block is (s,r,+) or (s,r,-), with the "
                     "norm valuation (s,r,+,n) at a dyadic ramified prime\n";
        throw TerminalException{1};
      }
      std::string sign = HermTrim(f[2]);
      sym.blocks.push_back({ParseScalar<int>(HermTrim(f[0])),
                            ParseScalar<int>(HermTrim(f[1])),
                            sign == "+" ? 1 : -1});
      if (f.size() == 4) {
        sym.norms.push_back(ParseScalar<int>(HermTrim(f[3])));
      }
      pos = end + 1;
    }
    res.l_ell.push_back(ell);
    res.l_elt.push_back(elt);
    res.l_sym.push_back(sym);
  }
  return res;
}

// The prime of K_0 named by ell and the element elt (theta coordinates).
template <typename T, typename Tint>
HermK0Ref<Tint> HermResolvePrime(HermPrimeCache<T, Tint> &cache,
                                 Tint const &ell,
                           std::vector<T> const &elt) {
  NumberFieldOrder<T, Tint> const &ord = *cache.ord;
  std::vector<HermIdealPrime<Tint>> const &l_prime = cache.at(ell);
  std::vector<size_t> l_rep;
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (HermK0Representative(l_prime, j) == j) {
      l_rep.push_back(j);
    }
  }
  if (elt.empty()) {
    if (l_rep.size() != 1) {
      std::cerr << "HERMSEED: several primes of K_0 above " << ell
                << ", one must be named by an element\n";
      throw TerminalException{1};
    }
    return {ell, l_rep[0]};
  }
  if (static_cast<int>(elt.size()) != ord.deg) {
    std::cerr << "HERMSEED: the element naming a prime above " << ell
              << " has " << elt.size() << " coordinates, the field degree is "
              << ord.deg << "\n";
    throw TerminalException{1};
  }
  MyVector<T> a_e = ord.to_e(ElemE<T>(elt));
  for (size_t j : l_rep) {
    if (HermResidueRat(l_prime[j], a_e).is_zero()) {
      return {ell, j};
    }
  }
  std::cerr << "HERMSEED: the element names no prime above " << ell << "\n";
  throw TerminalException{1};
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
inline bool HermLocalSymbolEquivalent(HermLocalSymbol const &a,
                                      HermLocalSymbol const &b, bool ramified,
                                      bool dyadic = false, int diff_val = 0) {
  size_t t = a.blocks.size();
  if (t != b.blocks.size()) {
    return false;
  }
  for (size_t i = 0; i < t; i++) {
    if (a.blocks[i][0] != b.blocks[i][0] || a.blocks[i][1] != b.blocks[i][1]) {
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
      if (a.blocks[i][0] % 2 == 0 && a.blocks[i][2] != b.blocks[i][2]) {
        return false;
      }
    }
    return true;
  }
  if (a.norms.size() != t || b.norms.size() != t) {
    std::cerr << "HERMSEED: a dyadic ramified symbol needs the norm "
                 "valuations\n";
    throw TerminalException{1};
  }
  // the dyadic conditions of HermitianGenus.h
  return HermDyadicEquivalent(a, b, diff_val);
}

inline int HermLocalSymbolVolume(HermLocalSymbol const &a) {
  int v = 0;
  for (auto const &bl : a.blocks) {
    v += bl[0] * bl[1];
  }
  return v;
}

// Whether the lattice of basis A has its norm in O_{K_0}.
template <typename T, typename Tint>
bool HermIsNormIntegral(HermLatticeData<T, Tint> const &L) {
  int n = L.n();
  MyMatrix<T> C = UniversalMatrixConversion<T, Tint>(L.ord->conj).transpose();
  for (int k = 0; k < n; k++) {
    MyVector<Tint> ek = ZeroVector<Tint>(n);
    ek(k) = 1;
    if (!IsIntegralVector(L.herm(ek, ek))) {
      return false;
    }
    for (int l = k + 1; l < n; l++) {
      MyVector<Tint> el = ZeroVector<Tint>(n);
      el(l) = 1;
      MyVector<T> h = L.herm(ek, el);
      if (!IsIntegralVector(MyVector<T>(h + C * h))) {
        return false;
      }
    }
  }
  return true;
}

// The lattice M + I x for x in M and I a fractional ideal (rows on e), in
// the coordinates of M.
template <typename T, typename Tint>
MyMatrix<T> HermAddIdealTimes(HermLatticeData<T, Tint> const &L,
                              MyMatrix<T> const &I, MyVector<Tint> const &x) {
  int n = L.n();
  int d = L.ord->deg;
  MyMatrix<T> Gens(n + I.rows(), n);
  for (int i = 0; i < n; i++) {
    for (int k = 0; k < n; k++) {
      Gens(i, k) = (i == k) ? T(1) : T(0);
    }
  }
  MyVector<T> x_T = UniversalVectorConversion<T, Tint>(x);
  for (int r = 0; r < I.rows(); r++) {
    MyMatrix<T> Mc = ZeroMatrix<T>(n, n);
    for (int a = 0; a < d; a++) {
      if (I(r, a) != 0) {
        Mc += I(r, a) * UniversalMatrixConversion<T, Tint>(L.Omega[a]);
      }
    }
    MyVector<T> cx = Mc.transpose() * x_T;
    for (int k = 0; k < n; k++) {
      Gens(n + r, k) = cx(k);
    }
  }
  return GetZbasis(Gens);
}

/*
  The kernel of the O_E-linear map M -> O_E / P whose coordinates on the
  F_q-basis of the line space are c (codes), in the coordinates of M.
 */
template <typename T, typename Tint>
MyMatrix<T> HermHyperplaneSublattice(HermLatticeData<T, Tint> const &L,
                                     HermLineSpace const &ls,
                                     ModVector const &c) {
  int n = L.n();
  int64_t ell = ls.ell();
  int f = ls.F.f;
  std::vector<std::vector<int64_t>> func;
  for (int k = 0; k < n; k++) {
    std::vector<int64_t> z(n, 0);
    z[k] = 1;
    std::vector<uint64_t> coord = ls.coordinates(z);
    uint64_t val = 0;
    for (int j = 0; j < ls.m; j++) {
      val = FqCodeAdd(ls.F, val,
                      FqCodeMul(ls.F, coord[j], c[j]));
    }
    std::vector<int64_t> row(f, 0);
    for (int t = 0; t < f; t++) {
      row[t] = static_cast<int64_t>(val % static_cast<uint64_t>(ell));
      val /= static_cast<uint64_t>(ell);
    }
    func.push_back(row);
  }
  Tint ell_T = UniversalScalarConversion<Tint, int64_t>(ell);
  MyMatrix<Tint> Ker = NullspaceMatMod(HermRowsToMatrix<Tint>(func, f), ell_T);
  MyMatrix<T> Gens(Ker.rows() + n, n);
  for (int i = 0; i < Ker.rows(); i++) {
    for (int k = 0; k < n; k++) {
      Gens(i, k) = UniversalScalarConversion<T, Tint>(Ker(i, k));
    }
  }
  for (int i = 0; i < n; i++) {
    for (int k = 0; k < n; k++) {
      Gens(Ker.rows() + i, k) =
          (i == k) ? UniversalScalarConversion<T, int64_t>(ell) : T(0);
    }
  }
  return GetZbasis(Gens);
}

/*
  The residue res_P(pi^{-s} h(x, y)) (code), for x, y in the coordinates of
  L with h(x, y) in P^s: pi a uniformizer of P prime to the other primes
  above ell.
 */
template <typename T, typename Tint> struct HermScaledResidue {
  HermLatticeData<T, Tint> const *L;
  std::vector<HermIdealPrime<Tint>> const *l_prime;
  size_t i_P;
  // y -> y pi^{-1} (s > 0) or y pi (s <= 0), n_mul = |s| times
  MyMatrix<T> Mul;
  int n_mul;
  uint64_t operator()(MyVector<Tint> const &x, MyVector<Tint> const &y) const {
    MyVector<T> u = L->herm(x, y);
    for (int t = 0; t < n_mul; t++) {
      u = Mul * u;
    }
    return FqEncode((*l_prime)[i_P].F,
                    HermResidueAtP(*L->ord, *l_prime, i_P, u));
  }
};

template <typename T, typename Tint>
HermScaledResidue<T, Tint>
MakeHermScaledResidue(HermLatticeData<T, Tint> const &L,
                      std::vector<HermIdealPrime<Tint>> const &l_prime,
                      size_t i_P, int scale) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  HermIdealPrime<Tint> const &P = l_prime[i_P];
  std::vector<HermIdealPrime<Tint>> l_other;
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (j != i_P) {
      l_other.push_back(l_prime[j]);
    }
  }
  MyVector<Tint> pi = HermFindUniformizer<T, Tint>(P.ideal, P, l_other);
  MyMatrix<T> M_pi = UniversalMatrixConversion<T, Tint>(ord.mult_matrix(pi));
  // y -> y pi (product(pi, y) = mult_matrix(pi)^T y), and its inverse
  MyMatrix<T> M_pi_t = M_pi.transpose();
  HermScaledResidue<T, Tint> res;
  res.L = &L;
  res.l_prime = &l_prime;
  res.i_P = i_P;
  res.Mul = (scale <= 0) ? M_pi_t : MyMatrix<T>(Inverse(M_pi_t));
  res.n_mul = (scale <= 0) ? -scale : scale;
  return res;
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
HermResidueFormMatrix(HermLatticeData<T, Tint> const &L,
                      std::vector<HermIdealPrime<Tint>> const &l_prime,
                      size_t i_P, HermLineSpace const &ls, int scale,
                      bool right_all = false) {
  int n = L.n();
  int m = ls.m;
  HermScaledResidue<T, Tint> res = MakeHermScaledResidue(L, l_prime, i_P, scale);
  std::vector<MyVector<Tint>> l_w;
  for (int j = 0; j < m; j++) {
    ModVector e(m, 0);
    e[j] = 1;
    std::vector<int64_t> z = ls.vector_of_codes(e);
    MyVector<Tint> w(n);
    for (int k = 0; k < n; k++) {
      w(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
    }
    l_w.push_back(w);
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
  int n_right = static_cast<int>(l_right.size());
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
  uint64_t minus_one = FqEncode(F, FqNeg(F, FqOne(F)));
  std::vector<std::vector<uint64_t>> basis;
  std::vector<int> pivots;
  for (auto &col : l_v) {
    int m = static_cast<int>(col.size());
    for (size_t b = 0; b < basis.size(); b++) {
      uint64_t c = col[pivots[b]];
      if (c != 0) {
        uint64_t f = FqCodeMul(F, c, minus_one);
        for (int j = 0; j < m; j++) {
          col[j] = FqCodeAdd(F, col[j], FqCodeMul(F, f, basis[b][j]));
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
    uint64_t inv = FqCodeInv(F, col[piv]);
    for (int j = 0; j < m; j++) {
      col[j] = FqCodeMul(F, col[j], inv);
    }
    // keep the basis reduced at the new pivot
    for (size_t b = 0; b < basis.size(); b++) {
      uint64_t c = basis[b][piv];
      if (c != 0) {
        uint64_t f = FqCodeMul(F, c, minus_one);
        for (int j = 0; j < m; j++) {
          basis[b][j] = FqCodeAdd(F, basis[b][j], FqCodeMul(F, f, col[j]));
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
  std::vector<ModVector> res;
  int r = static_cast<int>(basis.size());
  if (r == 0) {
    return res;
  }
  int m = static_cast<int>(basis[0].size());
  FqCheckCodes(F);
  size_t n_line = NumberProjectiveLinesCapped(r, F.q, max_lines);
  for (size_t idx = 0; idx < n_line; idx++) {
    ModVector a = ProjectiveLineOfIndex(r, F.q, idx);
    ModVector c(m, 0);
    for (int j = 0; j < m; j++) {
      uint64_t val = 0;
      for (int b = 0; b < r; b++) {
        val = FqCodeAdd(F, val,
                        FqCodeMul(F, a[b], basis[b][j]));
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
  int m = static_cast<int>(R.size());
  uint64_t minus_one = FqEncode(F, FqNeg(F, FqOne(F)));
  // row reduction of [R | I]: the rows of I next to the zero rows of R
  int nc = m == 0 ? 0 : static_cast<int>(R[0].size());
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
    uint64_t inv = FqCodeInv(F, A[row][col]);
    for (auto &x : A[row]) {
      x = FqCodeMul(F, x, inv);
    }
    for (int j = 0; j < m; j++) {
      if (j != row && A[j][col] != 0) {
        uint64_t f = FqCodeMul(F, A[j][col], minus_one);
        for (int c = 0; c < nc + m; c++) {
          A[j][c] = FqCodeAdd(F, A[j][c], FqCodeMul(F, f, A[row][c]));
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
HermFormHyperplanes(HermLatticeData<T, Tint> const &L,
                    std::vector<HermIdealPrime<Tint>> const &l_prime,
                    size_t i_P, HermLineSpace const &ls, int scale,
                    size_t max_forms) {
  std::vector<std::vector<uint64_t>> R =
      HermResidueFormMatrix(L, l_prime, i_P, ls, scale,
                            l_prime[i_P].type == HermIdealType::Split);
  int m = ls.m;
  int n_right = m == 0 ? 0 : static_cast<int>(R[0].size());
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
HermBlockHyperplanes(HermLatticeData<T, Tint> const &L, MyMatrix<T> const &A,
                     Flattice const &lattice_of,
                     std::vector<HermIdealPrime<Tint>> const &l_prime,
                     size_t i_P, HermLineSpace const &ls,
                     HermLocalSymbol const &sym) {
  HermIdealPrime<Tint> const &P = l_prime[i_P];
  FiniteField const &F = ls.F;
  int n = L.n();
  int f = F.f;
  Tint const &ell = P.ell;
  uint64_t ell_u = static_cast<uint64_t>(F.p);
  bool ramified = P.type == HermIdealType::Ramified;
  std::vector<int> l_scale;
  for (auto const &bl : sym.blocks) {
    l_scale.push_back(bl[0]);
  }
  std::sort(l_scale.begin(), l_scale.end());
  std::vector<ModVector> res;
  std::set<ModVector> seen;
  auto basis_vector = [&](int k) -> MyVector<Tint> {
    MyVector<Tint> ek = ZeroVector<Tint>(n);
    ek(k) = 1;
    return ek;
  };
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
            row[k * f + u] = static_cast<int64_t>(c % ell_u);
            c /= ell_u;
          }
        }
        rows.push_back(row);
      }
      MyMatrix<Tint> Ker = NullspaceMatMod(HermRowsToMatrix<Tint>(rows, n * f), ell);
      MyMatrix<T> Gens(Ker.rows() + n, n);
      MyMatrix<T> KerW = UniversalMatrixConversion<T, Tint>(Ker) * W;
      T ell_T = UniversalScalarConversion<T, Tint>(ell);
      for (int i = 0; i < Ker.rows(); i++) {
        Gens.row(i) = KerW.row(i);
      }
      for (int i = 0; i < n; i++) {
        Gens.row(Ker.rows() + i) = ell_T * W.row(i);
      }
      W = GetZbasis(Gens);
      s++;
    }
    // the residue form B_t on W_t, on the F_q-basis of W_t / P W_t
    HermLatticeData<T, Tint> LW = lattice_of(MyMatrix<T>(W * A));
    HermLineSpace lsW = HermGetLineSpace(LW, P);
    HermScaledResidue<T, Tint> resW = MakeHermScaledResidue(LW, l_prime, i_P, t);
    int mW = lsW.m;
    auto vec_of = [&](ModVector const &c) -> MyVector<Tint> {
      std::vector<int64_t> z = lsW.vector_of_codes(c);
      MyVector<Tint> v(n);
      for (int k = 0; k < n; k++) {
        v(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
      }
      return v;
    };
    auto B = [&](ModVector const &x, ModVector const &y) -> FqElt {
      return FqDecode(F, resW(vec_of(x), vec_of(y)));
    };
    auto unit = [&](int j) -> ModVector {
      ModVector e(mW, 0);
      e[j] = 1;
      return e;
    };
    // x + lambda y
    auto axpy = [&](ModVector const &x, FqElt const &lambda,
                    ModVector const &y) -> ModVector {
      uint64_t l = FqEncode(F, lambda);
      ModVector z = x;
      for (int j = 0; j < mW; j++) {
        z[j] = FqCodeAdd(F, z[j], FqCodeMul(F, l, y[j]));
      }
      return z;
    };
    auto is_radical = [&](ModVector const &x) -> bool {
      for (int j = 0; j < mW; j++) {
        if (!B(unit(j), x).is_zero()) {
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
        FqElt coef = FqMul(F, B(u, O[i]), FqInv(F, dO[i]));
        u = axpy(u, FqNeg(F, coef), O[i]);
      }
      FqElt du = B(u, u);
      if (!du.is_zero()) {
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
      int cls0 = FqQuadraticCharacter(F, dO[0]);
      bool other = false;
      for (size_t i = 1; i < O.size() && !other; i++) {
        if (FqQuadraticCharacter(F, dO[i]) != cls0) {
          l_v.push_back(O[i]);
          other = true;
        }
      }
      // O[0] + lambda O[1] takes the values d_0 + lambda^2 d_1
      for (uint64_t code = 1; O.size() >= 2 && !other && code < F.q; code++) {
        ModVector x = axpy(O[0], FqDecode(F, code), O[1]);
        FqElt dx = B(x, x);
        if (!dx.is_zero() && FqQuadraticCharacter(F, dx) != cls0) {
          l_v.push_back(x);
          other = true;
        }
      }
    }
    // an isotropic vector in the plane of O[0], O[1] (or the space of O[0],
    // O[1], O[2] at a ramified P)
    if (!iso && O.size() >= 2) {
      FqElt c = FqNeg(F, FqMul(F, dO[0], FqInv(F, dO[1])));
      if (ramified) {
        // d_0 + lambda^2 d_1 = 0
        std::optional<FqElt> r = FqSqrt(F, c);
        if (r) {
          ModVector x = axpy(O[0], *r, O[1]);
          if (B(x, x).is_zero()) {
            iso = x;
          }
        }
        // d_0 + lambda^2 d_1 + mu^2 d_2 = 0
        for (uint64_t code = 0; !iso && O.size() >= 3 && code < F.q; code++) {
          ModVector x = axpy(O[0], FqDecode(F, code), O[1]);
          FqElt e = FqNeg(F, FqMul(F, B(x, x), FqInv(F, dO[2])));
          std::optional<FqElt> mu = FqSqrt(F, e);
          if (mu) {
            ModVector y = axpy(x, *mu, O[2]);
            if (B(y, y).is_zero()) {
              iso = y;
            }
          }
        }
      } else {
        // N(lambda) = c, with lambda = mu r: N(mu) N(r) = N(mu) r^2 for r in
        // the residue field of K_0, the square roots of c / N(mu) when they
        // are there (for half of the mu)
        for (uint64_t code = 1; !iso && code < F.q; code++) {
          FqElt mu = FqDecode(F, code);
          ModVector mo = axpy(ModVector(mW, 0), mu, O[1]);
          FqElt n_mu = FqMul(F, B(mo, mo), FqInv(F, dO[1]));
          std::optional<FqElt> r = FqSqrt(F, FqMul(F, c, FqInv(F, n_mu)));
          if (r) {
            ModVector x = axpy(O[0], FqMul(F, mu, *r), O[1]);
            if (B(x, x).is_zero()) {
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
    for (auto const &x : l_v) {
      MyVector<Tint> vW = vec_of(x);
      MyVector<Tint> vL = ZeroVector<Tint>(n);
      for (int i = 0; i < n; i++) {
        if (vW(i) != 0) {
          for (int k = 0; k < n; k++) {
            vL(k) += vW(i) * UniversalScalarConversion<Tint, T>(W(i, k));
          }
        }
      }
      ModVector c(ls.m);
      for (int j = 0; j < ls.m; j++) {
        ModVector e(ls.m, 0);
        e[j] = 1;
        std::vector<int64_t> z = ls.vector_of_codes(e);
        MyVector<Tint> w(n);
        for (int k = 0; k < n; k++) {
          w(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
        }
        c[j] = resL(w, vL);
      }
      size_t i0 = 0;
      while (i0 < c.size() && c[i0] == 0) {
        i0++;
      }
      if (i0 == c.size()) {
        continue;
      }
      uint64_t inv = FqCodeInv(F, c[i0]);
      for (auto &y : c) {
        y = FqCodeMul(F, y, inv);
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

template <typename T, typename Tint>
HermSeed<T, Tint> HermSeedFromSymbol(NumberFieldOrder<T, Tint> const &ord,
                                     std::string const &str, std::ostream &os) {
  int d = ord.deg;
  HermSymbolInput<T, Tint> input = ParseHermSymbol<T, Tint>(str);
  int m = input.m;
  HermPrimeCache<T, Tint> cache;
  cache.ord = &ord;
  // the symbol, by prime of K_0
  std::map<HermK0Ref<Tint>, HermLocalSymbol> target;
  std::set<HermK0Ref<Tint>> non_norm;
  for (size_t i = 0; i < input.l_ell.size(); i++) {
    HermK0Ref<Tint> ref = HermResolvePrime(cache, input.l_ell[i], input.l_elt[i]);
    HermIdealPrime<Tint> const &P = cache.at(ref.ell)[ref.i_P];
    int rk = 0;
    for (auto const &b : input.l_sym[i].blocks) {
      rk += b[1];
    }
    if (rk != m) {
      std::cerr << "HERMSEED: a local symbol is not of rank " << m << "\n";
      throw TerminalException{1};
    }
    target[ref] = input.l_sym[i];
    if (input.l_sym[i].det() == -1 && P.type != HermIdealType::Split) {
      non_norm.insert(ref);
    }
  }
  if (non_norm.size() % 2 != 0) {
    std::cerr << "HERMSEED: the determinant is not a norm at an odd number of "
                 "primes, there is no such positive definite lattice\n";
    throw TerminalException{1};
  }
  // 1. the space diag(1, ..., 1, a)
  MyMatrix<Tint> Cm = ord.conj - IdentityMat<Tint>(d);
  MyMatrix<Tint> B0 = NullspaceIntMat(Cm);
  MyMatrix<Tint> Q = ord.trace_norm_form();
  MyMatrix<T> Q0 = UniversalMatrixConversion<T, Tint>(MyMatrix<Tint>(B0 * Q * B0.transpose()));
  Tint disc = DeterminantMat(Q);
  std::optional<MyVector<Tint>> opt_a;
  if (non_norm.empty()) {
    // a = 1, a norm everywhere: the space of O_E^m, whose lattice O_E^m
    // then has the symbol already at most primes
    MyVector<Tint> one = ZeroVector<Tint>(d);
    one(0) = 1;
    opt_a = one;
  }
  CVPSolver<T, Tint> solver(Q0, os);
  for (int bound = 4 * d; !opt_a && bound < 1000000; bound *= 2) {
    // stops at the first element found
    auto f_try = [&](MyVector<Tint> const &v,
                     [[maybe_unused]] T const &norm) -> bool {
      for (int sgn : {1, -1}) {
        if (opt_a) {
          break;
        }
        MyVector<Tint> a = Tint(sgn) * (B0.transpose() * v);
        // totally positive: Tr(a y^2) > 0 on K_0
        MyMatrix<Tint> Ta = B0 * ord.mult_matrix(a) * Q * B0.transpose();
        // Q(b_i, b_j) = Tr(b_i conj(b_j)) = Tr(b_i b_j) on K_0, so Ta is the
        // form Tr(a y z)
        if (!IsPositiveDefinite(UniversalMatrixConversion<T, Tint>(Ta), os)) {
          continue;
        }
        Tint nrm = DeterminantMat(ord.mult_matrix(a));
        std::set<Tint> l_ell;
        for (Tint const &p : PrimeDivisors(nrm)) {
          l_ell.insert(p);
        }
        for (Tint const &p : PrimeDivisors(disc)) {
          l_ell.insert(p);
        }
        for (auto const &ref : non_norm) {
          l_ell.insert(ref.ell);
        }
        bool ok = true;
        std::set<HermK0Ref<Tint>> found;
        MyVector<T> a_T = UniversalVectorConversion<T, Tint>(a);
        for (Tint const &ell : l_ell) {
          std::vector<HermIdealPrime<Tint>> const &l_prime = cache.at(ell);
          for (size_t j = 0; j < l_prime.size() && ok; j++) {
            if (HermK0Representative(l_prime, j) != j) {
              continue;
            }
            if (HermLocalNormClass(ord, l_prime, j, a_T) == -1) {
              found.insert({ell, j});
            }
          }
        }
        if (ok && found == non_norm) {
          opt_a = a;
        }
      }
      return !opt_a;
    };
    solver.at_most_norm_vectors_f(T(bound), f_try);
  }
  if (!opt_a) {
    std::cerr << "HERMSEED: no element a for the space found\n";
    throw TerminalException{1};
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
  HermSeed<T, Tint> seed;
  seed.ring = NumberFieldOrderRealifiedRing<T, Tint>(ord, m, h);
  seed.h = h;
  int n = seed.ring.n();
  seed.basis = IdentityMat<T>(n);
#ifdef DEBUG_HERMITIAN_GENUS_SEED
  os << "HERMSEED: the space diag(1, ..., 1, a), a = " << StringVector(a_th)
     << "\n";
#endif
  auto lattice_of = [&](MyMatrix<T> const &A) -> HermLatticeData<T, Tint> {
    return HermLatticeOfBasis(ord, seed.ring, A);
  };
  // the primes to treat: those of the symbol and those above 2 det
  std::set<Tint> l_ell_all;
  for (Tint const &p : PrimeDivisors(Tint(DeterminantMat(seed.ring.B)))) {
    l_ell_all.insert(p);
  }
  l_ell_all.insert(Tint(2));
  for (auto const &kv : target) {
    l_ell_all.insert(kv.first.ell);
  }
  HermLocalSymbol unimod;
  unimod.blocks.push_back({0, m, 1});
  // The primes where the lattice of the space (O_E^m, diag(1, ..., 1, a))
  // has the symbol already: nothing to do there (the steps 2 and 3 change
  // the lattice only at the primes above ell). This is every prime for
  // the genus of O_E^m.
  auto has_target_at = [&](Tint const &ell) -> bool {
    std::vector<HermIdealPrime<Tint>> const &l_prime = cache.at(ell);
    HermLatticeData<T, Tint> L = lattice_of(seed.basis);
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (HermK0Representative(l_prime, j) != j) {
        continue;
      }
      HermK0Ref<Tint> ref{ell, j};
      HermLocalSymbol tgt = target.count(ref) ? target[ref] : unimod;
      bool ramified = l_prime[j].type == HermIdealType::Ramified;
      bool dyadic = ramified && ell == 2;
      int diff_val = dyadic ? HermDifferentVal(ord, l_prime, j) : 0;
      if (dyadic && tgt.norms.empty()) {
        return false;
      }
      HermLocalSymbol sym = HermLocalSymbolOfLattice(L, l_prime, j);
      if (!HermLocalSymbolEquivalent(sym, tgt, ramified, dyadic, diff_val)) {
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
    std::vector<HermIdealPrime<Tint>> const &l_prime = cache.at(ell);
    for (size_t j = 0; j < l_prime.size(); j++) {
      MyMatrix<T> P_inv = HermIdealInverse(ord, l_prime[j]);
      HermIdealPrime<Tint> const &P = l_prime[j];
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
      int t_min = 1;
      if (P.type == HermIdealType::Ramified) {
        t_min = 1 - ((ell == 2) ? HermDifferentVal(ord, l_prime, j) : 1);
      }
      bool progress = true;
      while (progress) {
        progress = false;
        HermLatticeData<T, Tint> L = lattice_of(seed.basis);
        HermLineSpace ls = HermGetLineSpace(L, l_prime[j]);
        std::optional<std::vector<ModVector>> l_radical;
        bool split = P.type == HermIdealType::Split;
        {
          int sc = 1 << 28;
          for (int k = 0; k < n; k++) {
            MyVector<Tint> ek = ZeroVector<Tint>(n);
            ek(k) = 1;
            // h(e_l, e_k) is the conjugate, of the same valuation at P when
            // P = conj(P)
            for (int l = split ? 0 : k; l < n; l++) {
              MyVector<Tint> el = ZeroVector<Tint>(n);
              el(l) = 1;
              sc = std::min(sc, HermIdealVal(ord, P, L.herm(ek, el)));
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
            uint64_t inv = FqCodeInv(ls.F, a[i0]);
            for (auto &x : a) {
              x = FqCodeMul(ls.F, x, inv);
            }
            idx = IndexOfProjectiveLine(a, ls.F.q);
          }
          std::vector<int64_t> z = ls.line_vector(idx);
          MyVector<Tint> x(n);
          for (int k = 0; k < n; k++) {
            x(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
          }
          MyMatrix<T> Bn = HermAddIdealTimes(L, P_inv, x);
          MyMatrix<T> A = Bn * seed.basis;
          // the norm integral lattices have an integral trace form
          MyMatrix<T> G_A = A * UniversalMatrixConversion<T, Tint>(seed.ring.B) * A.transpose();
          if (!IsIntegralMatrix(G_A)) {
            continue;
          }
          if (HermIsNormIntegral(lattice_of(A))) {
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
    std::vector<HermIdealPrime<Tint>> const &l_prime = cache.at(ell);
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (HermK0Representative(l_prime, j) != j) {
        continue;
      }
      HermK0Ref<Tint> ref{ell, j};
      bool ramified = l_prime[j].type == HermIdealType::Ramified;
      bool dyadic = ramified && ell == 2;
      int diff_val = dyadic ? HermDifferentVal(ord, l_prime, j) : 0;
      HermLocalSymbol tgt = target.count(ref) ? target[ref] : unimod;
      if (dyadic && tgt.norms.empty()) {
        std::cerr << "HERMSEED: the symbol at the dyadic ramified prime "
                  << ell << " needs the norm valuations\n";
        throw TerminalException{1};
      }
      int vol_tgt = HermLocalSymbolVolume(tgt);
      std::vector<size_t> l_side{j};
      if (l_prime[j].type == HermIdealType::Split) {
        l_side.push_back(l_prime[j].conj_index);
      }
      HermLocalSymbol sym0 = HermLocalSymbolOfLattice(lattice_of(seed.basis), l_prime, j);
#ifdef DEBUG_HERMITIAN_GENUS_SEED
      os << "HERMSEED: at " << ell << " the maximal lattice has "
         << HermLocalSymbolString(sym0) << " (volume "
         << HermLocalSymbolVolume(sym0) << "), the target "
         << HermLocalSymbolString(tgt) << " (volume " << vol_tgt << ")\n";
#endif
      if (HermLocalSymbolEquivalent(sym0, tgt, ramified, dyadic, diff_val)) {
        continue;
      }
      // Two passes of the search: first with the hyperplanes built per
      // Jordan block only (HermBlockHyperplanes, at a prime conj(P) = P
      // that is not dyadic), which are few; then, if the symbol is not
      // reached, with those of the span of the form and with lines (all of
      // them, or a random sample).
      bool built = l_prime[j].type != HermIdealType::Split && !dyadic;
      std::optional<MyMatrix<T>> found;
      for (int pass = built ? 0 : 1; pass < 2 && !found; pass++) {
        std::deque<MyMatrix<T>> queue{seed.basis};
        std::set<std::string> seen{HermLocalSymbolString(sym0)};
        while (!queue.empty() && !found) {
          MyMatrix<T> A = queue.front();
          queue.pop_front();
          HermLatticeData<T, Tint> L = lattice_of(A);
          for (size_t side : l_side) {
            if (found) {
              break;
            }
            HermLineSpace ls = HermGetLineSpace(L, l_prime[side]);
            size_t const max_try = 3000;
            size_t n_line = NumberProjectiveLinesCapped(ls.m, ls.F.q, max_try + 1);
            size_t n_try = (pass == 0) ? 0 : std::min(n_line, max_try);
            HermLocalSymbol sym_L = HermLocalSymbolOfLattice(L, l_prime, j);
            std::vector<ModVector> l_form;
            if (built) {
              l_form = HermBlockHyperplanes(L, A, lattice_of, l_prime, side, ls,
                                            sym_L);
            }
            if (pass == 1) {
              // at a split prime there are no isotropic hyperplanes to look
              // for: over a large field a part of those of the span is enough
              bool split = l_prime[side].type == HermIdealType::Split;
              size_t max_forms = (split && ls.F.q > 1000) ? 1000 : 100000;
              std::vector<ModVector> l_form_span = HermFormHyperplanes(
                  L, l_prime, side, ls, sym_L.blocks[0][0], max_forms);
              l_form.insert(l_form.end(), l_form_span.begin(), l_form_span.end());
            }
            size_t n_form = l_form.size();
            for (size_t t = 0; t < n_form + n_try && !found; t++) {
              ModVector c;
              if (t < n_form) {
                c = l_form[t];
              } else if (n_line <= max_try) {
                c = ProjectiveLineOfIndex(ls.m, ls.F.q, t - n_form);
              } else {
                // a random non-zero vector: the lines are too many to count
                c.assign(ls.m, 0);
                while (std::all_of(c.begin(), c.end(),
                                   [](uint64_t x) { return x == 0; })) {
                  for (auto &x : c) {
                    x = random_u64() % ls.F.q;
                  }
                }
              }
              MyMatrix<T> A_sub = HermHyperplaneSublattice(L, ls, c) * A;
              HermLocalSymbol sym =
                  HermLocalSymbolOfLattice(lattice_of(A_sub), l_prime, j);
              if (HermLocalSymbolVolume(sym) > vol_tgt) {
                continue;
              }
              if (HermLocalSymbolEquivalent(sym, tgt, ramified, dyadic,
                                            diff_val)) {
                found = A_sub;
                break;
              }
              std::string key = HermLocalSymbolString(sym);
              if (seen.insert(key).second) {
  #ifdef DEBUG_HERMITIAN_GENUS_SEED
                os << "HERMSEED: at " << ell << " pass " << pass << " reached "
                   << key << " (volume " << HermLocalSymbolVolume(sym)
                   << ") at the candidate " << t + 1 << " (" << n_form
                   << " from the form, then " << n_try << " lines)\n";
  #endif
                queue.push_back(A_sub);
              }
            }
          }
        }
      }
      if (!found) {
        std::cerr << "HERMSEED: no sublattice with the local symbol "
                  << HermLocalSymbolString(tgt) << " at " << ell
                  << ": the symbol is not that of an integral lattice of the "
                     "space\n";
        throw TerminalException{1};
      }
      seed.basis = *found;
    }
  }
  // 4. the check
  HermLatticeData<T, Tint> L = lattice_of(seed.basis);
  for (Tint const &ell : l_ell_all) {
    std::vector<HermIdealPrime<Tint>> const &l_prime = cache.at(ell);
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (HermK0Representative(l_prime, j) != j) {
        continue;
      }
      HermK0Ref<Tint> ref{ell, j};
      HermLocalSymbol tgt = target.count(ref) ? target[ref] : unimod;
      HermLocalSymbol sym = HermLocalSymbolOfLattice(L, l_prime, j);
      bool ramified = l_prime[j].type == HermIdealType::Ramified;
      bool dyadic = ramified && ell == 2;
      int diff_val = dyadic ? HermDifferentVal(ord, l_prime, j) : 0;
      if (!HermLocalSymbolEquivalent(sym, tgt, ramified, dyadic, diff_val)) {
        std::cerr << "HERMSEED: the seed has the symbol "
                  << HermLocalSymbolString(sym) << " at " << ell
                  << " instead of " << HermLocalSymbolString(tgt) << "\n";
        throw TerminalException{1};
      }
    }
  }
  return seed;
}

// Whether L and L2 have the same local symbols at the primes l_prime above
// ell (one per prime of K_0), as a neighbor at a prime above ell must.
template <typename T, typename Tint>
bool HermSameLocalSymbolsAbove(HermLatticeData<T, Tint> const &L,
                               HermLatticeData<T, Tint> const &L2,
                               std::vector<HermIdealPrime<Tint>> const &l_prime) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  for (size_t jp = 0; jp < l_prime.size(); jp++) {
    if (HermK0Representative(l_prime, jp) != jp) {
      continue;
    }
    bool ram = l_prime[jp].type == HermIdealType::Ramified;
    bool dy = ram && l_prime[jp].ell == 2;
    int dv = dy ? HermDifferentVal(ord, l_prime, jp) : 0;
    if (!HermLocalSymbolEquivalent(HermLocalSymbolOfLattice(L2, l_prime, jp),
                                   HermLocalSymbolOfLattice(L, l_prime, jp),
                                   ram, dy, dv)) {
      return false;
    }
  }
  return true;
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENUSSEED_H_
// clang-format on
