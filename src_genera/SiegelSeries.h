// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SIEGELSERIES_H_
#define SRC_GENERA_SIEGELSERIES_H_

// clang-format off
#include "ScalarRationalFunctions.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "MAT_Matrix.h"
#include "NumberTheoryModular.h"
#include <algorithm>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_SIEGEL_SERIES
#endif

/*
  The local Siegel series of a half-integral matrix B over Z_p, and from it
  the local density alpha_p(S, T) when T is unimodular at p.

  Katsurada (H. Katsurada, An explicit formula for Siegel series, Amer. J.
  Math. 121 (1999), 415-452) writes the Siegel series as
  b_p(B, s) = gamma_p(B, X) F_p(B, X) with X = p^{-s}, F_p a polynomial,
  and gives a recursion for F_p along a Jordan decomposition of B
  (Theorems 4.1 and 4.2). The code below follows the Sage package
  siegel_series of S. Takemori (GPL-3, github.com/stakemori/siegel_series),
  which implements that recursion, translated to exact C++ arithmetic: the
  recursion is carried out on polynomials and rational functions in X, never
  at a point, since its coefficients have poles that only cancel in the sum.

  For T even unimodular at p of rank n = 2k (at p = 2 one of the two even
  unimodular classes), with S = 2B of rank m, the density in the convention
  of LocalDensity.h is the Siegel series at X = xi_T p^{-k}:

      alpha_p(S, T) = 2^{(m-1)[p=2]} gamma_p(B, X) F_p(B, X),
      gamma_p(B, X) = (1 - X) prod_{i=1}^{[m/2]} (1 - p^{2i} X^2)
                      / (1 - p^{m/2} xi_B X)          (last factor: m even),

  xi_T = kronecker((-1)^k det T, p), xi_B = kronecker(D_B, p) with D_B the
  fundamental discriminant of (-1)^{m/2} det S. This identity was pinned in
  the Sage prototype on exact representation numbers of E8 and of the
  rank-16 even unimodular genus. At p = 2 the factor 2^{m-1} is a
  convention: it makes the global constant of LocalDensity.h equal to 2;
  the density of the definition (exhaustive counting modulo 2^k) is the
  value without it.

  All the local invariants of Katsurada's recursion depend only on p-adic
  square classes, carried as (valuation, unit residue), the residue being
  taken modulo 8 at p = 2 and modulo p otherwise.

  References:
  - H. Katsurada, An explicit formula for Siegel series, Amer. J. Math. 121
    (1999), 415-452. (the recursion for the Siegel series)
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (Section 63B: the Hilbert symbol and the Hasse symbol;
    Theorem 63:20: the local spaces are classified by the dimension, the
    discriminant and the Hasse symbol)
  - S. Takemori, siegel_series, a SageMath package (GPL-3),
    https://github.com/stakemori/siegel_series. (the code followed)
  - The Sage Developers, SageMath, the Sage Mathematics Software System,
    https://www.sagemath.org.
 */


//
// p-adic square classes
//

// The modulus of the unit residues at p. The primes and the units are of type
// Tint: a prime of a determinant has no reason to be small.
template <typename Tint> Tint UnitModulus(Tint const &p) {
  return (p == 2) ? Tint(8) : p;
}

// x y modulo m, in [0, m), for residues x and y.
template <typename Tint>
Tint ResidueProduct(Tint const &x, Tint const &y, Tint const &m) {
  return ResInt(x * y, m);
}

// The least quadratic non-residue modulo the odd prime p.
template <typename Tint> Tint LeastNonResidue(Tint const &p) {
  Tint u(2);
  while (jacobi_symbol(u, p) != -1) {
    u += 1;
  }
  return u;
}

// A non-zero element of Q_p up to the information Hilbert symbols and
// characters need: p^val * u, u a unit known modulo UnitModulus(p).
template <typename Tint> struct PadicClass {
  int val;
  Tint unit;
};

// The class of -1.
template <typename Tint> PadicClass<Tint> PadicMinusOne(Tint const &p) {
  Tint unit = UnitModulus(p) - 1;
  return {0, unit};
}

template <typename Tint>
PadicClass<Tint> PadicMul(PadicClass<Tint> const &x, PadicClass<Tint> const &y,
                          Tint const &p) {
  return {x.val + y.val, ResidueProduct(x.unit, y.unit, UnitModulus(p))};
}

// The class of a non-zero rational, from its numerator and denominator.
template <typename T, typename Tint>
PadicClass<Tint> PadicFromRational(T const &x, Tint const &p) {
#ifdef SANITY_CHECK_SIEGEL_SERIES
  if (x == 0) {
    std::cerr << "SSER: PadicFromRational called on zero\n";
    throw TerminalException{1};
  }
#endif
  Tint num = UniversalScalarConversion<Tint, T>(GetNumerator(x));
  Tint den = UniversalScalarConversion<Tint, T>(GetDenominator(x));
  int val = RemovePrimePower(num, p);
  val -= RemovePrimePower(den, p);
  Tint M = UnitModulus(p);
  Tint num_M = ResInt(num, M);
  Tint den_M = ResInt(den, M);
  Tint inv = ResInt(mod_inv(den_M, M), M);
  return {val, ResidueProduct(num_M, inv, M)};
}

// The Hilbert symbol (x, y)_p.
template <typename Tint>
int HilbertSymbolClass(PadicClass<Tint> const &x, PadicClass<Tint> const &y,
                       Tint const &p) {
  bool a_odd = x.val % 2 != 0, b_odd = y.val % 2 != 0;
  if (p != 2) {
    int sign = 1;
    if (a_odd && b_odd && ResInt(p, Tint(4)) == 3) {
      sign = -1;
    }
    if (b_odd) {
      sign *= jacobi_symbol(x.unit, p);
    }
    if (a_odd) {
      sign *= jacobi_symbol(y.unit, p);
    }
    return sign;
  }
  // the units are odd residues modulo 8
  auto eps = [](Tint const &w) -> bool { return w == 3 || w == 7; };
  auto omega = [](Tint const &w) -> bool { return w == 3 || w == 5; };
  bool minus = (eps(x.unit) && eps(y.unit)) != (a_odd && omega(y.unit));
  minus = minus != (b_odd && omega(x.unit));
  return minus ? -1 : 1;
}

// The quadratic character chi_p of Katsurada: 0 when Q_p(sqrt x) / Q_p is
// ramified, +1 when x is a square, -1 when it is unramified non-trivial.
template <typename Tint>
int ChiPadic(PadicClass<Tint> const &x, Tint const &p) {
  if (x.val % 2 != 0) {
    return 0;
  }
  if (p != 2) {
    return jacobi_symbol(x.unit, p);
  }
  if (x.unit == 1) {
    return 1;
  }
  if (x.unit == 5) {
    return -1;
  }
  return 0;
}

//
// Jordan blocks
//

enum class SiegelBlockKind { Unit = 0, H = 1, Y = 2 };

// p^e * (unit) for a Unit block, 2^e times the binary form h = [[0, 1/2],
// [1/2, 0]] or y = [[1, 1/2], [1/2, 1]] for an H or Y block (p = 2 only).
template <typename Tint> struct SiegelJordanBlock {
  int e;
  SiegelBlockKind kind;
  Tint unit;
  bool operator==(SiegelJordanBlock const &) const = default;
};

// The hashing (RustHash.h): the fields.
template <typename Tint, RustHasher H>
void rust_hash(SiegelJordanBlock<Tint> const &b, H &h) {
  rust_hash(b.e, h);
  rust_hash(b.kind, h);
  rust_hash(b.unit, h);
}

template <typename Tint>
bool operator<(SiegelJordanBlock<Tint> const &a,
               SiegelJordanBlock<Tint> const &b) {
  if (a.e != b.e) {
    return a.e < b.e;
  }
  if (a.kind != b.kind) {
    return a.kind < b.kind;
  }
  return a.unit < b.unit;
}

// The Jordan blocks of a form at p; also the key of the caches of the
// Siegel series and of the rank one densities.
template <typename Tint> struct SiegelJordanBlocks {
  Tint p;
  std::vector<SiegelJordanBlock<Tint>> blocks;
  int dim() const {
    int d = 0;
    for (auto const &b : blocks) {
      d += (b.kind == SiegelBlockKind::Unit) ? 1 : 2;
    }
    return d;
  }
  bool operator==(SiegelJordanBlocks const &) const = default;
};

// The hashing (RustHash.h): the prime, then the blocks.
template <typename Tint, RustHasher H>
void rust_hash(SiegelJordanBlocks<Tint> const &x, H &h) {
  rust_hash(x.p, h);
  rust_hash(x.blocks, h);
}

template <typename Tint>
bool operator<(SiegelJordanBlocks<Tint> const &a,
               SiegelJordanBlocks<Tint> const &b) {
  if (a.p != b.p) {
    return a.p < b.p;
  }
  return a.blocks < b.blocks;
}

// The rational diagonal entries of the form the blocks describe (for the
// Hasse invariant), as p-adic classes.
template <typename Tint>
std::vector<PadicClass<Tint>> RationalDiagonal(SiegelJordanBlocks<Tint> const &q) {
  std::vector<PadicClass<Tint>> diag;
  for (auto const &b : q.blocks) {
    if (b.kind == SiegelBlockKind::Unit) {
      diag.push_back({b.e, b.unit});
    } else if (b.kind == SiegelBlockKind::H) {
      diag.push_back({b.e, 1});
      diag.push_back({b.e, 7});
    } else {
      diag.push_back({b.e, 1});
      diag.push_back({b.e, 3});
    }
  }
  return diag;
}

template <typename Tint>
PadicClass<Tint> GramDetClass(SiegelJordanBlocks<Tint> const &q) {
  Tint const &p = q.p;
  PadicClass<Tint> det = {0, 1};
  for (auto const &b : q.blocks) {
    if (b.kind == SiegelBlockKind::Unit) {
      det = PadicMul(det, {b.e, b.unit}, p);
    } else if (b.kind == SiegelBlockKind::H) {
      // 2^{2e} * (-1/4)
      det = PadicMul(det, {2 * b.e - 2, 7}, p);
    } else {
      // 2^{2e} * (3/4)
      det = PadicMul(det, {2 * b.e - 2, 3}, p);
    }
  }
  return det;
}

template <typename Tint>
int ContentOrder(SiegelJordanBlocks<Tint> const &q) {
  int c = q.blocks[0].e;
  for (auto const &b : q.blocks) {
    c = std::min(c, b.e);
  }
  return c;
}

template <typename Tint>
int HasseInvariantOMeara(SiegelJordanBlocks<Tint> const &q) {
  Tint const &p = q.p;
  std::vector<PadicClass<Tint>> diag = RationalDiagonal(q);
  int res = 1;
  for (size_t i = 0; i < diag.size(); i++) {
    for (size_t j = i + 1; j < diag.size(); j++) {
      res *= HilbertSymbolClass(diag[i], diag[j], p);
    }
  }
  return res * HilbertSymbolClass(GramDetClass(q), PadicMinusOne(p), p);
}

template <typename Tint>
PadicClass<Tint> PadicSignedPower(int r, PadicClass<Tint> const &x,
                                   Tint const &p) {
  if (r % 2 == 0) {
    return x;
  }
  Tint unit = UnitModulus(p) - x.unit;
  return {x.val, unit};
}

// The invariants of Katsurada, Section 3.
template <typename Tint>
int XiInvariant(SiegelJordanBlocks<Tint> const &q) {
  return ChiPadic(PadicSignedPower(q.dim() / 2, GramDetClass(q), q.p), q.p);
}

template <typename Tint>
int EtaInvariant(SiegelJordanBlocks<Tint> const &q) {
  Tint const &p = q.p;
  int n = q.dim();
  PadicClass<Tint> det = GramDetClass(q);
  int h1 = HilbertSymbolClass(det, PadicSignedPower((n - 1) / 2, det, p), p);
  PadicClass<Tint> minus_one = PadicMinusOne(p);
  int h2 = HilbertSymbolClass(minus_one, minus_one, p);
  int exp_h2 = ((n * n - 1) / 8) % 2;
  return HasseInvariantOMeara(q) * h1 * ((exp_h2 == 0) ? 1 : h2);
}

template <typename Tint>
int SmallD(SiegelJordanBlocks<Tint> const &q) {
  int v = GramDetClass(q).val;
  if (q.p == 2) {
    v += 2 * (q.dim() / 2);
  }
  return v;
}

template <typename Tint>
int DeltaInvariant(SiegelJordanBlocks<Tint> const &q) {
  int db = SmallD(q);
  if (q.dim() % 2 == 0) {
    int dl = (q.p == 2) ? 1 : 0;
    return 2 * FloorDiv2(db + 1 - dl);
  }
  return db;
}

inline int XiDash(int xi) { return 1 + xi - xi * xi; }

//
// Jordan decomposition over Z_p of a half-integral matrix
//

template <typename T>
MyMatrix<T> BracketAction(MyMatrix<T> const &A, MyMatrix<T> const &B) {
  return B.transpose() * A * B;
}

/*
  The entry of minimal order, the order of an off-diagonal entry being that
  of twice it. Among the entries of minimal order, a diagonal one is
  preferred for odd p and an off-diagonal one for p = 2; otherwise the first
  in the order (0,0), (0,1), ..., (1,1), ...
 */
struct MatrixEntryPosition {
  int i;
  int j;
};

template <typename T, typename Tint>
MatrixEntryPosition FindMinOrderEntry(MyMatrix<T> const &S, Tint const &p) {
  int n = S.rows();
  // the non-zero entries (i, j), i <= j, with their orders
  struct OrderedEntry {
    int val;
    int i;
    int j;
  };
  std::vector<OrderedEntry> list;
  int min_val = 0;
  bool first = true;
  for (int i = 0; i < n; i++) {
    for (int j = i; j < n; j++) {
      if (S(i, j) == 0) {
        continue;
      }
      T val = (i == j) ? S(i, j) : T(2) * S(i, j);
      int v = PadicFromRational<T, Tint>(val, p).val;
      list.push_back({v, i, j});
      if (first || v < min_val) {
        min_val = v;
        first = false;
      }
    }
  }
#ifdef SANITY_CHECK_SIEGEL_SERIES
  if (first) {
    std::cerr << "SSER: Jordan decomposition of a zero matrix\n";
    throw TerminalException{1};
  }
#endif
  bool want_diag = (p != 2);
  for (auto const &x : list) {
    if (x.val == min_val && ((x.i == x.j) == want_diag)) {
      return {x.i, x.j};
    }
  }
  for (auto const &x : list) {
    if (x.val == min_val) {
      return {x.i, x.j};
    }
  }
  return {0, 0};
}

/*
  Moves the (i0, i0) entry to (0, 0) and clears the first row and column: the
  form in the basis e_j - (S_{0j} / a) e_0 (j >= 1) after the exchange of e_0
  and e_{i0}, a the new S_{00}. The entries are those of the Schur complement,
  S_{ij} - S_{i0} S_{0j} / a, computed directly in O(n^2) rather than by the
  two n x n products of the basis changes, which made the Jordan splittings
  O(n^4) over the rationals: 16% of the enumeration of I_16.
 */
template <typename T>
MyMatrix<T> JordanDiagonalStep(int i0, MyMatrix<T> const &Sin) {
  int n = Sin.rows();
  auto idx = [&](int a) -> int {
    return (a == 0) ? i0 : ((a == i0) ? 0 : a);
  };
  T const &a = Sin(i0, i0);
  MyMatrix<T> S(n, n);
  S(0, 0) = a;
  for (int j = 1; j < n; j++) {
    S(0, j) = 0;
    S(j, 0) = 0;
  }
  for (int i = 1; i < n; i++) {
    T c_i = Sin(idx(i), i0) / a;
    for (int j = i; j < n; j++) {
      S(i, j) = Sin(idx(i), idx(j)) - c_i * Sin(i0, idx(j));
      S(j, i) = S(i, j);
    }
  }
#ifdef SANITY_CHECK_SIEGEL_SERIES
  {
    // the two basis changes, as products
    MyMatrix<T> P = IdentityMat<T>(n);
    if (i0 != 0) {
      P(0, 0) = 0;
      P(i0, i0) = 0;
      P(0, i0) = 1;
      P(i0, 0) = 1;
    }
    MyMatrix<T> Sp = BracketAction(Sin, P);
    MyMatrix<T> U = IdentityMat<T>(n);
    for (int j = 1; j < n; j++) {
      U(0, j) = -Sp(0, j) / Sp(0, 0);
    }
    if (Sin != Sin.transpose() || BracketAction(Sp, U) != S) {
      std::cerr << "SSER: JordanDiagonalStep differs from the basis change\n";
      throw TerminalException{1};
    }
  }
#endif
  return S;
}

template <typename T>
MyMatrix<T> SubMatrixFrom(MyMatrix<T> const &S, int start) {
  int n = S.rows() - start;
  MyMatrix<T> R(n, n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      R(i, j) = S(start + i, start + j);
    }
  }
  return R;
}

// p odd: diagonal entries p^{n_1} u_1, ... with n_1 <= n_2 <= ...
template <typename T, typename Tint>
std::vector<T> JordanDiagonalOdd(MyMatrix<T> S, Tint const &p) {
  std::vector<T> acc;
  int n = S.rows();
  while (true) {
    if (n == 1) {
      acc.push_back(S(0, 0));
      return acc;
    }
    auto [i0, j0] = FindMinOrderEntry<T, Tint>(S, p);
    if (i0 != j0) {
      MyMatrix<T> U = IdentityMat<T>(n);
      U(j0, i0) = 1;
      S = BracketAction(S, U);
    }
    S = JordanDiagonalStep(i0, S);
    acc.push_back(S(0, 0));
    S = SubMatrixFrom(S, 1);
    n--;
  }
}

template <typename T, typename Tint>
SiegelJordanBlocks<Tint> JordanBlocksOdd(MyMatrix<T> const &B, Tint const &p) {
  std::vector<T> diag = JordanDiagonalOdd<T, Tint>(B, p);
  Tint nonres = LeastNonResidue(p);
  std::vector<PadicClass<Tint>> classes;
  for (T const &x : diag) {
    classes.push_back(PadicFromRational<T, Tint>(x, p));
  }
  std::vector<SiegelJordanBlock<Tint>> res;
  size_t i = 0;
  while (i < classes.size()) {
    int e = classes[i].val;
    Tint prod(1);
    size_t j = i;
    std::vector<SiegelJordanBlock<Tint>> part;
    while (j < classes.size()) {
      PadicClass<Tint> const &c = classes[j];
      if (c.val != e) {
        break;
      }
      prod = ResidueProduct(prod, c.unit, p);
      part.push_back({e, SiegelBlockKind::Unit, 1});
      j++;
    }
    if (jacobi_symbol(prod, p) == -1) {
      part.back().unit = nonres;
    }
    res.insert(res.end(), part.begin(), part.end());
    i = j;
  }
  SiegelJordanBlocks<Tint> q;
  q.p = p;
  q.blocks.assign(res.rbegin(), res.rend());
  return q;
}

// Whether a x^2 + b y^2 + c z^2 represents zero over Z_2, a, b, c odd.
inline bool DoesTwoAdicallyRepresentZero(T_residue a, T_residue b,
                                         T_residue c) {
  for (T_residue x : {0, 1, 4}) {
    for (T_residue y : {0, 1, 4}) {
      for (T_residue z : {0, 1, 4}) {
        bool some_odd = (x % 2 == 1) || (y % 2 == 1) || (z % 2 == 1);
        if (some_odd && (a * x + b * y + c * z) % 8 == 0) {
          return true;
        }
      }
    }
  }
  return false;
}

// An element of a list of 2-adic unit diagonal entries of one scale, or a
// binary form h / y produced from three of them.
struct TwoAdicItem {
  bool is_binary;
  T_residue unit;
  SiegelBlockKind kind;
};

// Rewrites diag(us) so that at most two unit diagonal entries remain, the
// others being traded for h / y forms of the next scale.
inline std::vector<TwoAdicItem>
TransJordanDec2(std::vector<TwoAdicItem> const &us) {
  if (us.size() <= 2) {
    return us;
  }
  T_residue u1 = us[0].unit, u2 = us[1].unit, u3 = us[2].unit;
  T_residue u = (u1 * u2 * u3) % 8;
  std::vector<TwoAdicItem> rest(us.begin() + 3, us.end());
  std::vector<TwoAdicItem> l = TransJordanDec2(rest);
  if (DoesTwoAdicallyRepresentZero(u1, u2, u3)) {
    l.push_back({false, ENeg(u, ResidueRing{T_residue(8)}), SiegelBlockKind::Unit});
    l.push_back({true, 0, SiegelBlockKind::H});
  } else {
    l.push_back({false, (3 * u) % 8, SiegelBlockKind::Unit});
    l.push_back({true, 0, SiegelBlockKind::Y});
  }
  std::vector<TwoAdicItem> l_diag, l_non_diag;
  for (auto const &it : l) {
    if (it.is_binary) {
      l_non_diag.push_back(it);
    } else {
      l_diag.push_back(it);
    }
  }
  if (l_diag.size() <= 2) {
    return l;
  }
  std::vector<TwoAdicItem> l1 = TransJordanDec2(l_diag);
  l1.insert(l1.end(), l_non_diag.begin(), l_non_diag.end());
  return l1;
}

/*
  A Jordan splitting of the half-integral S at p = 2: unit diagonal entries
  2^e u and binary blocks h or y of level e, the latter meaning 2^e times
  [[0, 1/2], [1/2, 0]] (determinant -1/4) or [[1, 1/2], [1/2, 1]] (3/4) up
  to 2-adic isometry. It is an isometric decomposition, so it carries the
  2-adic symbol; JordanBlocks2 then trades triples of units of one level
  for a unit and an h or y (TransJordanDec2), as Katsurada's recursion
  needs. This is also an isometry: the determinants agree modulo 8 and the
  oddities agree, which determine a unimodular 2-adic lattice of odd type
  (its symbol 1^{+-n}_t).
 */
template <typename T, typename Tint>
std::vector<SiegelJordanBlock<Tint>> JordanSplitting2(MyMatrix<T> S) {
  Tint p(2);
  int n = S.rows();
  std::vector<MyMatrix<T>> mat_lst;
  while (true) {
    auto [i0, j0] = FindMinOrderEntry<T, Tint>(S, p);
    if (n == 1 || (n == 2 && i0 != j0)) {
      mat_lst.push_back(S);
      break;
    }
    if (i0 == j0) {
      S = JordanDiagonalStep(i0, S);
      MyMatrix<T> M(1, 1);
      M(0, 0) = S(0, 0);
      mat_lst.push_back(M);
      S = SubMatrixFrom(S, 1);
      n--;
    } else {
      // The block of (i0, j0), and the form on its orthogonal complement in
      // the basis e_k + u_{0k} e_{i0} + u_{1k} e_{j0} (k != i0, j0), the
      // Schur complement S_{kl} + u_{0l} S_{k i0} + u_{1l} S_{k j0}, in O(n^2)
      // (see JordanDiagonalStep).
      std::vector<int> order;
      for (int a = 0; a < n; a++) {
        if (a != i0 && a != j0) {
          order.push_back(a);
        }
      }
      T s00 = S(i0, i0), s01 = S(i0, j0), s11 = S(j0, j0);
      T d = s00 * s11 - s01 * s01;
      int m = n - 2;
      std::vector<T> u0(m), u1(m);
      for (int l = 0; l < m; l++) {
        T s0l = S(i0, order[l]), s1l = S(j0, order[l]);
        u0[l] = (-s11 * s0l + s01 * s1l) / d;
        u1[l] = (s01 * s0l - s00 * s1l) / d;
      }
      MyMatrix<T> M(2, 2);
      M(0, 0) = s00;
      M(0, 1) = s01;
      M(1, 0) = S(j0, i0);
      M(1, 1) = s11;
      mat_lst.push_back(M);
      MyMatrix<T> R(m, m);
      for (int k = 0; k < m; k++) {
        for (int l = k; l < m; l++) {
          R(k, l) = S(order[k], order[l]) + u0[l] * S(order[k], i0) +
                    u1[l] * S(order[k], j0);
          R(l, k) = R(k, l);
        }
      }
#ifdef SANITY_CHECK_SIEGEL_SERIES
      {
        // the basis e_{i0}, e_{j0}, then e_k + u_{0k} e_{i0} + u_{1k} e_{j0}
        MyMatrix<T> B = ZeroMatrix<T>(n, n);
        B(i0, 0) = 1;
        B(j0, 1) = 1;
        for (int l = 0; l < m; l++) {
          B(order[l], l + 2) = 1;
          B(i0, l + 2) = u0[l];
          B(j0, l + 2) = u1[l];
        }
        MyMatrix<T> SB = BracketAction(S, B);
        bool ok = S == S.transpose() && SB.block(2, 2, m, m) == R &&
                  SB.block(0, 0, 2, 2) == M;
        for (int l = 0; l < m && ok; l++) {
          ok = SB(0, l + 2) == 0 && SB(1, l + 2) == 0;
        }
        if (!ok) {
          std::cerr << "SSER: the binary Jordan step differs from the basis "
                       "change\n";
          throw TerminalException{1};
        }
      }
#endif
      S = std::move(R);
      n -= 2;
    }
  }
  // each block with its level and kind
  std::vector<SiegelJordanBlock<Tint>> raw;
  for (auto const &M : mat_lst) {
    if (M.rows() == 1) {
      PadicClass<Tint> c = PadicFromRational<T, Tint>(M(0, 0), p);
      raw.push_back({c.val, SiegelBlockKind::Unit, c.unit});
    } else {
      int e = PadicFromRational<T, Tint>(M(0, 1), p).val + 1;
      T scale = MyPowSigned<T>(T(2), e - 1);
      T det = (M(0, 0) * M(1, 1) - M(0, 1) * M(1, 0)) / (scale * scale);
      PadicClass<Tint> c = PadicFromRational<T, Tint>(det, p);
      bool is_y = (c.val == 0 && c.unit == 3);
      raw.push_back(
          {e, is_y ? SiegelBlockKind::Y : SiegelBlockKind::H, 0});
    }
  }
  return raw;
}

template <typename T, typename Tint>
SiegelJordanBlocks<Tint> JordanBlocks2(MyMatrix<T> const &S) {
  std::vector<SiegelJordanBlock<Tint>> raw = JordanSplitting2<T, Tint>(S);
  // the binary blocks, then each scale of unit diagonal entries reduced to at
  // most two units, the traded triples becoming binary forms one scale up
  std::vector<SiegelJordanBlock<Tint>> res;
  for (auto const &b : raw) {
    if (b.kind != SiegelBlockKind::Unit) {
      res.push_back(b);
    }
  }
  std::map<int, std::vector<TwoAdicItem>> by_scale;
  for (auto const &b : raw) {
    if (b.kind == SiegelBlockKind::Unit) {
      by_scale[b.e].push_back(
          {false, ResModOf(b.unit, T_residue(8)), SiegelBlockKind::Unit});
    }
  }
  for (auto const &[a, us] : by_scale) {
    for (auto const &it : TransJordanDec2(us)) {
      if (it.is_binary) {
        res.push_back({a + 1, it.kind, 0});
      } else {
        res.push_back({a, SiegelBlockKind::Unit,
                       UniversalScalarConversion<Tint, T_residue>(it.unit)});
      }
    }
  }
  // decreasing scale; within a scale the unit entries first
  std::map<int, std::vector<SiegelJordanBlock<Tint>>> groups;
  for (auto const &b : res) {
    groups[b.e].push_back(b);
  }
  SiegelJordanBlocks<Tint> q;
  q.p = 2;
  for (auto it = groups.rbegin(); it != groups.rend(); ++it) {
    for (auto const &b : it->second) {
      if (b.kind == SiegelBlockKind::Unit) {
        q.blocks.push_back(b);
      }
    }
    for (auto const &b : it->second) {
      if (b.kind != SiegelBlockKind::Unit) {
        q.blocks.push_back(b);
      }
    }
  }
  return q;
}

//
// Katsurada's recursion
//

inline int CheckedHalf(int a) {
#ifdef SANITY_CHECK_SIEGEL_SERIES
  if (a % 2 != 0) {
    std::cerr << "SSER: an exponent of Katsurada's recursion is not "
                 "integral\n";
    throw TerminalException{1};
  }
#endif
  return a / 2;
}

inline void CheckNonNegative([[maybe_unused]] int a) {
#ifdef SANITY_CHECK_SIEGEL_SERIES
  if (a < 0) {
    std::cerr << "SSER: a negative power of X in Katsurada's recursion\n";
    throw TerminalException{1};
  }
#endif
}

template <typename T, typename Tint>
UnivariatePolynomial<T> SiegelSeriesDim1(SiegelJordanBlocks<Tint> const &q) {
  T p_T = UniversalScalarConversion<T, Tint>(q.p);
  UnivariatePolynomial<T> P;
  for (int a = 0; a <= ContentOrder(q); a++) {
    P = P + PolyMonomial<T>(MyPowSigned(p_T, a), a);
  }
  return P;
}

template <typename T, typename Tint>
RationalFunction<T> SiegelSeriesDim2Kernel(Tint const &p, int a, int b) {
  if (b == 0) {
    return RatFromPoly(UnivariatePolynomial<T>());
  }
  a = std::min(a, b - 1);
  T p_T = UniversalScalarConversion<T, Tint>(p);
  // r1 = (1 - (p^2 X)^{a+1}) / (1 - p^2 X) = sum_{i=0}^{a} (p^2 X)^i
  UnivariatePolynomial<T> r1;
  for (int i = 0; i <= a; i++) {
    r1 = r1 + PolyMonomial<T>(MyPowSigned(p_T, 2 * i), i);
  }
  UnivariatePolynomial<T> rn2 =
      PolyMonomial<T>(MyPowSigned(p_T, 3 * b + 1), 2 * b + 1) -
      PolyMonomial<T>(MyPowSigned(p_T, b + 2 * b - a), 2 * b - a);
  UnivariatePolynomial<T> rd2 =
      PolyMonomial<T>(p_T, 1) - PolyConstant<T>(T(1));
  // (r1 - rn2 / rd2) / (1 - p^3 X^2)
  RationalFunction<T> res = {r1 * rd2 - rn2,
                             rd2 * OneMinus<T>(MyPowSigned(p_T, 3), 2)};
  return res;
}

template <typename T, typename Tint>
UnivariatePolynomial<T> SiegelSeriesDim2(SiegelJordanBlocks<Tint> const &q) {
  Tint const &p = q.p;
  T p_T = UniversalScalarConversion<T, Tint>(p);
  int c = ContentOrder(q);
  // det_4 = 4 * Gram_det, and the local class of the fundamental
  // discriminant of -det_4
  PadicClass<Tint> det4 = PadicMul(GramDetClass(q), PadicFromRational<T, Tint>(T(4), p), p);
  PadicClass<Tint> x = PadicSignedPower(1, det4, p);
  int val_fd;
  int kron_fd;
  if (p != 2) {
    if (x.val % 2 != 0) {
      val_fd = 1;
      kron_fd = 0;
    } else {
      val_fd = 0;
      kron_fd = jacobi_symbol(x.unit, p);
    }
  } else {
    if (x.val % 2 != 0) {
      val_fd = 3;
      kron_fd = 0;
    } else if (ResInt(x.unit, Tint(4)) == 1) {
      val_fd = 0;
      kron_fd = (x.unit == 1) ? 1 : -1;
    } else {
      val_fd = 2;
      kron_fd = 0;
    }
  }
  int f = CheckedHalf(det4.val - val_fd);
  RationalFunction<T> A = SiegelSeriesDim2Kernel<T, Tint>(p, c, f + 1);
  RationalFunction<T> B = SiegelSeriesDim2Kernel<T, Tint>(p, c, f);
  RationalFunction<T> coefB =
      RatFromPoly(PolyMonomial<T>(UniversalScalarConversion<T, int>(-kron_fd) * p_T, 1));
  return RatToPolynomial(A + coefB * B);
}

template <typename T, typename Tint>
RationalFunction<T> KatsuradaC1(SiegelJordanBlocks<Tint> const &q,
                                SiegelJordanBlocks<Tint> const &q2) {
  T p_T = UniversalScalarConversion<T, Tint>(q.p);
  int n = q.dim();
  if (n % 2 == 0) {
    int xi = XiInvariant(q);
    return {OneMinus<T>(MyPowSigned(p_T, n / 2) * UniversalScalarConversion<T, int>(xi), 1),
            OneMinus<T>(MyPowSigned(p_T, n + 1), 2)};
  }
  int xi_tilde = (n > 1) ? XiInvariant(q2) : 1;
  return {PolyConstant<T>(T(1)),
          OneMinus<T>(MyPowSigned(p_T, (n + 1) / 2) * UniversalScalarConversion<T, int>(xi_tilde), 1)};
}

template <typename T, typename Tint>
RationalFunction<T> KatsuradaC0(SiegelJordanBlocks<Tint> const &q,
                                SiegelJordanBlocks<Tint> const &q2) {
  T p_T = UniversalScalarConversion<T, Tint>(q.p);
  int n = q.dim();
  if (n % 2 == 0) {
    int xi = XiInvariant(q);
    int xi_dash = XiDash(xi);
    int eta_tilde = EtaInvariant(q2);
    int delta = DeltaInvariant(q);
    int delta_tilde = DeltaInvariant(q2);
    int expt = delta - delta_tilde + xi * xi;
    CheckNonNegative(expt);
    T coef = UniversalScalarConversion<T, int>(MinusOnePower(xi + 1) * xi_dash * eta_tilde) *
             MyPowSigned(p_T, (n / 2) * expt + CheckedHalf(delta));
    UnivariatePolynomial<T> num =
        OneMinus<T>(MyPowSigned(p_T, n / 2 + 1) * UniversalScalarConversion<T, int>(xi), 1) *
        PolyMonomial<T>(coef, expt);
    return {num, OneMinus<T>(MyPowSigned(p_T, n + 1), 2)};
  }
  int eta = EtaInvariant(q);
  int delta = DeltaInvariant(q);
  int xi_tilde = 1, xi_tilde_dash = 1, delta_tilde = 0;
  if (n > 1) {
    xi_tilde = XiInvariant(q2);
    xi_tilde_dash = XiDash(xi_tilde);
    delta_tilde = DeltaInvariant(q2);
  }
  int expt = delta - delta_tilde + 2 - xi_tilde * xi_tilde;
  CheckNonNegative(expt);
  T coef = UniversalScalarConversion<T, int>(MinusOnePower(xi_tilde) * xi_tilde_dash * eta) *
           MyPowSigned(p_T, ((n - 1) / 2) * expt +
                             CheckedHalf(2 * delta - delta_tilde + 2));
  return {PolyMonomial<T>(coef, expt),
          OneMinus<T>(MyPowSigned(p_T, (n + 1) / 2) * UniversalScalarConversion<T, int>(xi_tilde), 1)};
}

template <typename Tint>
SiegelJordanBlocks<Tint> BlocksTail(SiegelJordanBlocks<Tint> const &q,
                                     size_t start) {
  SiegelJordanBlocks<Tint> q2;
  q2.p = q.p;
  q2.blocks.assign(q.blocks.begin() + start, q.blocks.end());
  return q2;
}

template <typename Tint>
SiegelJordanBlocks<Tint> BlocksPrepend(std::vector<SiegelJordanBlock<Tint>> const &b,
                                        SiegelJordanBlocks<Tint> const &q) {
  SiegelJordanBlocks<Tint> res;
  res.p = q.p;
  res.blocks = b;
  res.blocks.insert(res.blocks.end(), q.blocks.begin(), q.blocks.end());
  return res;
}

// The four coefficients of Katsurada's Theorem 4.2 (p = 2), for the binary
// block b1 (two units, or h / y) in front of q2.
template <typename T> struct KatsuradaCoefficients42 {
  RationalFunction<T> c11;
  RationalFunction<T> c10;
  RationalFunction<T> c21;
  RationalFunction<T> c20;
};

template <typename T, typename Tint>
KatsuradaCoefficients42<T>
KatsuradaTheorem42Coefficients(std::vector<SiegelJordanBlock<Tint>> const &b1,
                               SiegelJordanBlocks<Tint> const &q2) {
  bool b1_unit = (b1[0].kind == SiegelBlockKind::Unit);
  int m = b1[0].e;
  int n = q2.dim() + 2;
  T two(2);
  Tint two_i(2);
  SiegelJordanBlocks<Tint> q = BlocksPrepend(b1, q2);
  SiegelJordanBlocks<Tint> q3 =
      BlocksPrepend({{m, SiegelBlockKind::Unit, 1}}, q2);
  int delta = DeltaInvariant(q);
  int delta_tilde = DeltaInvariant(q3);
  int delta_hat = DeltaInvariant(q2);
  int sigma2;  // twice sigma
  if ((n % 2 == 0 && b1_unit && SmallD(q) % 2 == 1) ||
      (n % 2 == 0 && !b1_unit && XiInvariant(q2) == 0)) {
    sigma2 = 2 * delta_tilde - delta - delta_hat + 2;
  } else if (n % 2 == 1 && !b1_unit && SmallD(q3) % 2 == 0) {
    sigma2 = 4;
  } else {
    sigma2 = 0;
  }
  int sigma = CheckedHalf(sigma2);
  RationalFunction<T> c11, c10, c21, c20;
  if (n % 2 == 0) {
    int xi = XiInvariant(q);
    int xi_dash = XiDash(xi);
    int xi_hat = XiInvariant(q2);
    int xi_hat_dash = XiDash(xi_hat);
    int eta_tilde;
    if (b1_unit && SmallD(q2) % 2 == 0) {
      SiegelJordanBlocks<Tint> qq =
          BlocksPrepend({{m, SiegelBlockKind::Unit, b1[1].unit}}, q2);
      eta_tilde = EtaInvariant(qq);
    } else if (!b1_unit && xi_hat != 0) {
      int sgn = MinusOnePower(((n - 1) * (n - 1) - 1) / 8);
      PadicClass<Tint> two_m = {m, 1};
      PadicClass<Tint> det2 = PadicSignedPower(n / 2 - 1, GramDetClass(q2), two_i);
      eta_tilde =
          sgn * HasseInvariantOMeara(q2) * HilbertSymbolClass(two_m, det2, two_i);
    } else {
      eta_tilde = 1;
    }
    c11 = {OneMinus<T>(MyPowSigned(two, n / 2) * UniversalScalarConversion<T, int>(xi), 1),
           OneMinus<T>(MyPowSigned(two, n + 1), 2)};
    int expt = delta - delta_tilde + xi * xi + sigma;
    CheckNonNegative(expt);
    T coef10 = UniversalScalarConversion<T, int>(MinusOnePower(xi + 1) * xi_dash * eta_tilde) *
               MyPowSigned(two, CheckedHalf(delta) + (n / 2) * expt);
    c10 = {OneMinus<T>(MyPowSigned(two, n / 2 + 1) * UniversalScalarConversion<T, int>(xi), 1) *
               PolyMonomial<T>(coef10, expt),
           OneMinus<T>(MyPowSigned(two, n + 1), 2)};
    c21 = {PolyConstant<T>(T(1)),
           OneMinus<T>(MyPowSigned(two, n / 2) * UniversalScalarConversion<T, int>(xi_hat), 1)};
    int expt2 = delta_tilde - delta_hat + 2 - xi_hat * xi_hat - sigma;
    CheckNonNegative(expt2);
    T coef20 = UniversalScalarConversion<T, int>(MinusOnePower(xi_hat) * xi_hat_dash * eta_tilde) *
               MyPowSigned(two, ((n - 2) / 2) * expt2 +
                                 CheckedHalf(2 * delta_tilde - delta_hat + 2 -
                                             2 * sigma));
    c20 = {PolyMonomial<T>(coef20, expt2),
           OneMinus<T>(MyPowSigned(two, n / 2) * UniversalScalarConversion<T, int>(xi_hat), 1)};
  } else {
    int eta = EtaInvariant(q);
    int eta_hat = EtaInvariant(q2);
    int xi_tilde = (!b1_unit && SmallD(q3) % 2 == 0) ? 1 : 0;
    c11 = {PolyConstant<T>(T(1)),
           OneMinus<T>(MyPowSigned(two, (n + 1) / 2) * UniversalScalarConversion<T, int>(xi_tilde), 1)};
    int expt = delta - delta_tilde + 2 - xi_tilde * xi_tilde + sigma;
    CheckNonNegative(expt);
    T coef10 = UniversalScalarConversion<T, int>(MinusOnePower(xi_tilde) * eta) *
               MyPowSigned(two, ((n - 1) / 2) * expt +
                                 CheckedHalf(2 * delta - delta_tilde + 2 +
                                             sigma));
    c10 = {PolyMonomial<T>(coef10, expt),
           OneMinus<T>(MyPowSigned(two, (n + 1) / 2) * UniversalScalarConversion<T, int>(xi_tilde), 1)};
    c21 = {OneMinus<T>(MyPowSigned(two, (n - 1) / 2) * UniversalScalarConversion<T, int>(xi_tilde), 1),
           OneMinus<T>(MyPowSigned(two, n), 2)};
    int expt2 = delta_tilde - delta_hat + xi_tilde * xi_tilde - sigma;
    CheckNonNegative(expt2);
    T coef20 = UniversalScalarConversion<T, int>(MinusOnePower(xi_tilde + 1) * eta_hat) *
               MyPowSigned(two, ((n - 1) / 2) * expt2 +
                                 CheckedHalf(delta_tilde - sigma));
    c20 = {OneMinus<T>(MyPowSigned(two, (n + 1) / 2) * UniversalScalarConversion<T, int>(xi_tilde), 1) *
               PolyMonomial<T>(coef20, expt2),
           OneMinus<T>(MyPowSigned(two, n), 2)};
  }
  return {std::move(c11), std::move(c10), std::move(c21), std::move(c20)};
}

/*
  F_p(B, X) for the Jordan blocks q of B, memoized on the blocks: the
  recursion of a matrix runs through the tails of its own decomposition,
  and a sweep over many matrices meets the same tails again and again.
 */
template <typename T, typename Tint> struct SiegelSeriesCache {
  std::unordered_map<SiegelJordanBlocks<Tint>, UnivariatePolynomial<T>> map;
};

template <typename T, typename Tint>
UnivariatePolynomial<T> SiegelSeriesPolynomialBlocks(SiegelJordanBlocks<Tint> const &q,
                                                     SiegelSeriesCache<T, Tint> &cache) {
  auto iter = cache.map.find(q);
  if (iter != cache.map.end()) {
    return iter->second;
  }
  UnivariatePolynomial<T> res;
  Tint const &p = q.p;
  T p_T = UniversalScalarConversion<T, Tint>(p);
  int dim = q.dim();
  if (dim == 1) {
    res = SiegelSeriesDim1<T, Tint>(q);
  } else if (dim == 2) {
    res = SiegelSeriesDim2<T, Tint>(q);
  } else {
    // Theorem 4.1 applies for odd p always, and for p = 2 when the first
    // scale has exactly one unit diagonal entry.
    bool use41 = (p != 2);
    if (p == 2) {
      int max_e = q.blocks[0].e;
      int n_unit = 0;
      for (auto const &b : q.blocks) {
        if (b.e == max_e && b.kind == SiegelBlockKind::Unit) {
          n_unit++;
        }
      }
      use41 = (n_unit == 1);
    }
    if (use41) {
      SiegelJordanBlocks<Tint> q2 = BlocksTail(q, 1);
      UnivariatePolynomial<T> F2 = SiegelSeriesPolynomialBlocks(q2, cache);
      RationalFunction<T> sum =
          KatsuradaC1<T, Tint>(q, q2) * RatFromPoly(PolyScaleVariable(F2, p_T)) +
          KatsuradaC0<T, Tint>(q, q2) * RatFromPoly(F2);
      res = RatToPolynomial(sum);
    } else {
      std::vector<SiegelJordanBlock<Tint>> b1;
      size_t start;
      if (q.blocks[0].kind != SiegelBlockKind::Unit) {
        b1 = {q.blocks[0]};
        start = 1;
      } else {
        b1 = {q.blocks[0], q.blocks[1]};
        start = 2;
      }
      SiegelJordanBlocks<Tint> q2 = BlocksTail(q, start);
      KatsuradaCoefficients42<T> c =
          KatsuradaTheorem42Coefficients<T, Tint>(b1, q2);
      RationalFunction<T> const &c11 = c.c11, &c10 = c.c10, &c21 = c.c21,
                                &c20 = c.c20;
      T two(2), four(4);
      UnivariatePolynomial<T> F2 = SiegelSeriesPolynomialBlocks(q2, cache);
      RationalFunction<T> coef0 = c11 * RatScaleVariable(c21, two);
      RationalFunction<T> coef1 = c11 * RatScaleVariable(c20, two) + c10 * c21;
      RationalFunction<T> coef2 = c10 * c20;
      RationalFunction<T> sum =
          coef0 * RatFromPoly(PolyScaleVariable(F2, four)) +
          coef1 * RatFromPoly(PolyScaleVariable(F2, two)) +
          coef2 * RatFromPoly(F2);
      res = RatToPolynomial(sum);
    }
  }
  cache.map[q] = res;
  return res;
}

// The Jordan blocks of a half-integral matrix B over Z_p.
template <typename T, typename Tint>
SiegelJordanBlocks<Tint> SiegelJordanBlocksOf(MyMatrix<T> const &B, Tint const &p) {
  if (p == 2) {
    return JordanBlocks2<T, Tint>(B);
  }
  return JordanBlocksOdd<T, Tint>(B, p);
}

// F_p(B, X) for B = S/2, S an even Gram matrix (positive definite).
template <typename T, typename Tint>
UnivariatePolynomial<T> SiegelSeriesPolynomial(MyMatrix<T> const &S, Tint const &p,
                                               SiegelSeriesCache<T, Tint> &cache) {
  MyMatrix<T> B = S / T(2);
  return SiegelSeriesPolynomialBlocks(SiegelJordanBlocksOf<T, Tint>(B, p),
                                      cache);
}

/*
  alpha_p(S, T) for T unimodular at p of rank 2k whose character at p is
  xi_T = kronecker((-1)^k det T, p) (at p = 2: T even unimodular, +1 for the
  class H^k and -1 for H^{k-1} + Y).
 */
template <typename T, typename Tint>
T AlphaUnimodularTarget(MyMatrix<T> const &S, Tint const &p, int k, int xi_T,
                        SiegelSeriesCache<T, Tint> &cache) {
  int m = S.rows();
  T p_T = UniversalScalarConversion<T, Tint>(p);
  T X = UniversalScalarConversion<T, int>(xi_T) / MyPowSigned(p_T, k);
  UnivariatePolynomial<T> F = SiegelSeriesPolynomial<T, Tint>(S, p, cache);
  T val = PolyEvaluate(F, X) * (T(1) - X);
  for (int i = 1; i <= m / 2; i++) {
    val *= T(1) - MyPowSigned(p_T, 2 * i) * X * X;
  }
  if (m % 2 == 0) {
    T detS = DeterminantMat(S);
    T disc = detS;
    if (m % 4 != 0) {
      disc = -detS;
    }
    int xi_B = ChiPadic(PadicFromRational<T, Tint>(disc, p), p);
    val /= T(1) - MyPowSigned(p_T, m / 2) * UniversalScalarConversion<T, int>(xi_B) * X;
  }
  if (p == 2) {
    val *= MyPowSigned(T(2), m - 1);
  }
  return val;
}

// clang-format off
#endif  // SRC_GENERA_SIEGELSERIES_H_
// clang-format on
