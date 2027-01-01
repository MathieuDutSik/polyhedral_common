// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_DISCRIMINANTFORM_H_
#define SRC_GENERA_DISCRIMINANTFORM_H_

// clang-format off
#include "GenusSymbol.h"
#include "RootEmbeddings.h"
#include "SignatureSymmetric.h"
#include "MAT_MatrixInt.h"
#include "ResidueQuotient.h"
#include <algorithm>
#include <functional>
#include <limits>
#include <optional>
#include <set>
#include <type_traits>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_DISCRIMINANT_FORM
#endif

/*
  The discriminant form of a nondegenerate integral lattice L of Gram
  matrix G (of any signature): the finite group D = L^# / L, with the
  bilinear form b(x, y) = x G y^T mod 1 and, for an even L, the quadratic
  form q(x) = x G x^T mod 2. The elements are written in the coordinates of
  L (rows); L^# = Z^n G^{-1}.

  - The generators: with the Smith normal form ROW G COL = diag(s), G^{-1} =
    COL diag(1 / s) ROW and L^# = Z^n diag(1 / s) ROW, so the rows g_i =
    ROW_i / s_i, s_i > 1, generate D, as the sum of the cyclic groups of
    orders s_i (s_1 | s_2 | ...).
  - The isometry of the discriminant forms of two even lattices L_1, L_2 of
    signatures (p_i, m_i): they are isometric iff L_1 (+) X_1 and L_2 (+)
    X_2 are in the same genus for some even unimodular X_i (Nikulin 1.3.1
    and 1.9.4: the genus of an even lattice is given by its signature and
    its discriminant form). The Brown invariant, p_i - m_i mod 8 (Milgram),
    must agree; then X_1 of signature (p_2, m_2 + c) and X_2 of signature
    (p_1, m_1 + c), c = p_2 - m_2 mod 8, give the same signature, and the
    genera are compared by their symbols, the sums with X_i computed on the
    symbols (GenusSymbolPlusEvenUnimodular).
  - The overlattices: the lattices M with L subset M subset L^# are the
    subgroups H = M / L of D, M integral iff H is totally isotropic for b
    (b(x, y) = 0 on H), M even iff H is totally isotropic for q (L even).
    The isotropic subgroups are listed by adding to each of them an
    admissible element orthogonal to it: the span stays isotropic, as
    q(h + k x) = q(h) + k^2 q(x) + 2 k b(h, x).
  - The primitive embeddings of an even lattice S into the genus of an even
    lattice M (Nikulin 1.15.1, see PrimitiveEmbeddingComplements): by the
    glue subgroups of q_S (+) (-q_M), and the complement genus of each,
    found among the even genera of its signature (definite or not) by its
    discriminant form; into an even unimodular lattice (Nikulin 1.6.1) the
    glue is 0 and the complement has the discriminant form -q_S.

  References:
  - V. V. Nikulin, Integral symmetric bilinear forms and some of their
    applications, Math. USSR Izv. 14 (1980), 103-167. (Theorem 1.3.1, Corollary
    1.9.4, Proposition 1.4.1, Theorems 1.6.1, 1.10.1 and 1.15.1: discriminant
    forms, overlattices, the existence of a genus, primitive embeddings)
  - J. H. Conway and N. J. A. Sloane, Sphere Packings, Lattices and Groups,
    3rd ed., Grundlehren 290, Springer, 1999. (Chapter 15: the genus symbols)
 */

template <typename T, typename Tint> struct DiscriminantForm {
  // the orders s_i > 1 of the generators, s_1 | s_2 | ...
  std::vector<Tint> orders;
  // the generators g_i of D, rows in the coordinates of L
  MyMatrix<T> gens;
  // g_i G g_j^T, not reduced
  MyMatrix<T> bmat;
  bool even;
};

template <typename T, typename Tint>
DiscriminantForm<T, Tint> ComputeDiscriminantForm(MyMatrix<T> const &G) {
  int n = G.rows();
  MyMatrix<Tint> G_i = UniversalMatrixConversion<Tint, T>(G);
  ResultSmithNormalForm<Tint> snf = SmithNormalForm(G_i);
  std::vector<int> l_idx;
  DiscriminantForm<T, Tint> D;
  for (int i = 0; i < n; i++) {
    if (T_abs(snf.Invariant(i)) > 1) {
      l_idx.push_back(i);
    }
  }
  int r = l_idx.size();
  D.gens = MyMatrix<T>(r, n);
  for (int u = 0; u < r; u++) {
    int i = l_idx[u];
    Tint s = T_abs(snf.Invariant(i));
    D.orders.push_back(s);
    for (int j = 0; j < n; j++) {
      D.gens(u, j) = UniversalScalarConversion<T, Tint>(snf.ROW(i, j)) /
                     UniversalScalarConversion<T, Tint>(s);
    }
  }
  D.bmat = D.gens * G * D.gens.transpose();
  D.even = IsEvenDiagonal(G);
#ifdef SANITY_CHECK_DISCRIMINANT_FORM
  Tint order(1);
  for (auto const &s : D.orders) {
    order *= s;
  }
  T det = DeterminantMat(G);
  if (UniversalScalarConversion<T, Tint>(order) != T_abs(det)) {
    std::cerr << "DISC: the order of D is not |det G|\n";
    throw TerminalException{1};
  }
  for (int u = 0; u < r; u++) {
    MyVector<T> v = G * D.gens.row(u).transpose();
    if (!IsIntegralVector(v)) {
      std::cerr << "DISC: a generator is not in the dual lattice\n";
      throw TerminalException{1};
    }
  }
#endif
  return D;
}

// x mod m, in [0, m).
template <typename T, typename Tint> T ReduceModRational(T const &x, T const &m) {
  T k = UniversalScalarConversion<T, Tint>(UniversalFloorScalarInteger<Tint, T>(x / m));
  return x - k * m;
}

template <typename T, typename Tint>
Tint DiscriminantFormOrder(DiscriminantForm<T, Tint> const &D) {
  Tint order(1);
  for (auto const &s : D.orders) {
    order *= s;
  }
  return order;
}

//
// The isometry test
//

// The signature (n_plus, n_minus) of a nondegenerate symmetric matrix.
struct LatticeSignature {
  int n_plus;
  int n_minus;
};

template <typename T>
LatticeSignature SignatureOfGram(MyMatrix<T> const &G, std::ostream &os) {
  DiagSymMat<T> diag = DiagonalizeSymmetricMatrix(G, os);
  return {diag.nbPlus, diag.nbMinus};
}

template <typename T>
MyMatrix<T> BlockDiagonalSum(MyMatrix<T> const &A,
                             MyMatrix<std::type_identity_t<T>> const &B) {
  int na = A.rows(), nb = B.rows();
  MyMatrix<T> M = ZeroMatrix<T>(na + nb, na + nb);
  for (int i = 0; i < na; i++) {
    for (int j = 0; j < na; j++) {
      M(i, j) = A(i, j);
    }
  }
  for (int i = 0; i < nb; i++) {
    for (int j = 0; j < nb; j++) {
      M(na + i, na + j) = B(i, j);
    }
  }
  return M;
}

/*
  The Brown invariant of the discriminant form of an even lattice of
  signature (n_plus, n_minus): n_plus - n_minus mod 8, in [0, 8) (Milgram's
  formula). Two even lattices with isometric discriminant forms have the
  same one, and an even unimodular lattice of signature (n_plus, n_minus)
  exists iff it is 0.
 */
inline int BrownInvariantOfSignature(int n_plus, int n_minus) {
  return ResInt(n_plus - n_minus, 8);
}

// An even unimodular Gram matrix of signature (a, b), a = b mod 8: U^min(a,
// b) (+) E_8^((a - b) / 8) or E_8(-1)^((b - a) / 8).
template <typename T> MyMatrix<T> EvenUnimodularGram(int a, int b) {
  MyMatrix<T> M = ZeroMatrix<T>(0, 0);
  MyMatrix<T> U = ZeroMatrix<T>(2, 2);
  U(0, 1) = 1;
  U(1, 0) = 1;
  for (int i = 0; i < std::min(a, b); i++) {
    M = BlockDiagonalSum(M, U);
  }
  MyMatrix<T> E8 = CartanMatrixIrreducible<T>('E', 8);
  int k = (a - b) / 8;
  for (int i = 0; i < std::abs(k); i++) {
    M = BlockDiagonalSum(M, k > 0 ? E8 : MyMatrix<T>(-E8));
  }
  return M;
}

/*
  The symbol of L (+) II_{a, b}, II_{a, b} the even unimodular lattice of
  signature (a, b) (a = b mod 8), of determinant (-1)^b: its unimodular
  components gain the rank a + b, at an odd p with the sign multiplied by
  ((-1)^b / p), at 2 with an even component of sign (2 / (-1)^b) = 1 and
  oddity 0, after which the 2-adic symbol is reduced again.
 */
template <typename Tint>
GenusSymbol<Tint> GenusSymbolPlusEvenUnimodular(GenusSymbol<Tint> const &s,
                                                int a, int b) {
  GenusSymbol<Tint> r = s;
  int add = a + b;
  if (add == 0) {
    return r;
  }
  r.rank += add;
  r.n_minus += b;
  std::vector<TwoAdicComponent> raw = r.sym2;
  if (!raw.empty() && raw[0].scale == 0) {
    raw[0].rank += add;
  } else {
    raw.insert(raw.begin(), TwoAdicComponent{0, add, 1, 0, 0});
  }
  r.sym2 = CanonicalTwoAdicReduction(raw);
  for (auto &[p, comps] : r.sym_odd) {
    int f = (b % 2 == 1 && ResInt(p, Tint(4)) == 3) ? -1 : 1;
    if (!comps.empty() && comps[0].scale == 0) {
      comps[0].rank += add;
      comps[0].det *= f;
    } else {
      comps.insert(comps.begin(), LocalJordanBlock{0, add, f});
    }
  }
  return r;
}

/*
  Whether the discriminant forms of the even lattices of genus symbols s1
  and s2 are isometric.
 */
template <typename Tint>
bool DiscriminantFormsIsometricSymbols(GenusSymbol<Tint> const &s1,
                                       GenusSymbol<Tint> const &s2) {
  int p1 = s1.rank - s1.n_minus, m1 = s1.n_minus;
  int p2 = s2.rank - s2.n_minus, m2 = s2.n_minus;
  if (BrownInvariantOfSignature(p1, m1) != BrownInvariantOfSignature(p2, m2)) {
    return false;
  }
  if (GenusSymbolDeterminant(s1) != GenusSymbolDeterminant(s2)) {
    return false;
  }
  int c = BrownInvariantOfSignature(p2, m2);
  return GenusSymbolPlusEvenUnimodular(s1, p2, m2 + c) ==
         GenusSymbolPlusEvenUnimodular(s2, p1, m1 + c);
}

/*
  Whether the discriminant forms of the even lattices of Gram matrices G1
  and G2 are isometric. SANITY_CHECK_DISCRIMINANT_FORM compares with the
  sums with the Gram matrices of the even unimodular lattices.
 */
template <typename T, typename Tint>
bool DiscriminantFormsIsometric(MyMatrix<T> const &G1, MyMatrix<T> const &G2,
                                [[maybe_unused]] std::ostream &os) {
  bool iso = DiscriminantFormsIsometricSymbols(GenusSymbolOfGram<T, Tint>(G1),
                                               GenusSymbolOfGram<T, Tint>(G2));
#ifdef SANITY_CHECK_DISCRIMINANT_FORM
  LatticeSignature s1 = SignatureOfGram(G1, os);
  LatticeSignature s2 = SignatureOfGram(G2, os);
  int brown1 = BrownInvariantOfSignature(s1.n_plus, s1.n_minus);
  int brown2 = BrownInvariantOfSignature(s2.n_plus, s2.n_minus);
  bool iso_mat = false;
  if (brown1 == brown2 &&
      T_abs(DeterminantMat(G1)) == T_abs(DeterminantMat(G2))) {
    int c = brown2;
    MyMatrix<T> M1 =
        BlockDiagonalSum(G1, EvenUnimodularGram<T>(s2.n_plus, s2.n_minus + c));
    MyMatrix<T> M2 =
        BlockDiagonalSum(G2, EvenUnimodularGram<T>(s1.n_plus, s1.n_minus + c));
    iso_mat = GenusSymbolOfGram<T, Tint>(M1) == GenusSymbolOfGram<T, Tint>(M2);
  }
  if (iso != iso_mat) {
    std::cerr << "DISC: the isometry test on the symbols gives " << iso
              << ", on the Gram matrices " << iso_mat << "\n";
    throw TerminalException{1};
  }
#endif
  return iso;
}

//
// The overlattices
//

/*
  The bounds of the listing: the order of D, whose elements are listed, and
  the number of subgroups kept. Both are sizes of lists held in RAM.
 */
struct OverlatticeBounds {
  size_t max_group;
  size_t max_subgroup;
};

template <typename T> struct Overlattice {
  // the index [M : L]
  size_t index;
  // a basis of M, rows in the coordinates of L
  MyMatrix<T> basis;
  // its Gram matrix
  MyMatrix<T> gram;
};

template <typename T> struct OverlatticeListing {
  // a bound of OverlatticeBounds was reached, the list is incomplete
  bool too_long;
  std::vector<Overlattice<T>> list;
};

/*
  The elements of D, by their index sum_i x_i prod_{j < i} s_j, x_i in
  [0, s_i), or nothing when |D| exceeds max_group.
 */
template <typename T, typename Tint>
std::optional<std::vector<std::vector<size_t>>>
DiscriminantFormElements(DiscriminantForm<T, Tint> const &D, size_t max_group) {
  Tint order = DiscriminantFormOrder(D);
  if (order > UniversalScalarConversion<Tint, size_t>(max_group)) {
    return {};
  }
  size_t n_elem = UniversalScalarConversion<size_t, Tint>(order);
  size_t r = D.orders.size();
  std::vector<size_t> ord(r);
  for (size_t i = 0; i < r; i++) {
    ord[i] = UniversalScalarConversion<size_t, Tint>(D.orders[i]);
  }
  std::vector<std::vector<size_t>> elts(n_elem, std::vector<size_t>(r));
  for (size_t e = 0; e < n_elem; e++) {
    size_t rem = e;
    for (size_t i = 0; i < r; i++) {
      elts[e][i] = rem % ord[i];
      rem /= ord[i];
    }
  }
  return elts;
}

/*
  The subgroups listed: isotropic for q (L even), for b, or any.
 */
enum class SubgroupCondition { QuadraticIsotropic, BilinearIsotropic, Any };

/*
  The elements of D = L^# / L for the listings of subgroups: as vectors of
  L^#, with their addition, whether each is admissible (q(x) = 0, b(x, x) =
  0 or nothing, as the condition says, and f_allowed(x)), and the span of
  a subgroup H, of generators gens, and an admissible x, or nothing when
  that span is not isotropic (x not orthogonal to gens, unless the
  condition is Any) or has an element that is not allowed.
 */
template <typename T> struct IsotropicSearchData {
  bool check_orthogonal;
  MyMatrix<T> G;
  std::vector<std::vector<size_t>> elts;
  std::vector<size_t> ord;
  std::vector<MyVector<T>> vecs;
  // G vecs[e], computed once
  std::vector<MyVector<T>> g_vecs;
  std::vector<bool> allowed;
  std::vector<size_t> admissible;

  size_t add(size_t e1, size_t e2) const {
    size_t e = 0, mult = 1;
    for (size_t i = 0; i < ord.size(); i++) {
      e += ((elts[e1][i] + elts[e2][i]) % ord[i]) * mult;
      mult *= ord[i];
    }
    return e;
  }
  bool orthogonal(size_t e1, size_t e2) const {
    return IsInteger(vecs[e1].dot(g_vecs[e2]));
  }
  std::optional<std::vector<size_t>> span(std::vector<size_t> const &H,
                                          std::vector<size_t> const &gens,
                                          size_t x) const {
    if (check_orthogonal) {
      for (size_t h : gens) {
        if (!orthogonal(h, x)) {
          return {};
        }
      }
    }
    std::set<size_t> sp(H.begin(), H.end());
    size_t mx = x;
    while (mx != 0) {
      for (size_t h : H) {
        size_t y = add(h, mx);
        if (y != 0 && !allowed[y]) {
          return {};
        }
        sp.insert(y);
      }
      mx = add(mx, x);
    }
    return std::vector<size_t>(sp.begin(), sp.end());
  }
};

template <typename T, typename Tint, typename F>
std::optional<IsotropicSearchData<T>>
MakeIsotropicSearchData(MyMatrix<T> const &G, SubgroupCondition cond,
                        OverlatticeBounds const &bounds, F f_allowed) {
  int n = G.rows();
  DiscriminantForm<T, Tint> D = ComputeDiscriminantForm<T, Tint>(G);
  std::optional<std::vector<std::vector<size_t>>> opt =
      DiscriminantFormElements(D, bounds.max_group);
  if (!opt) {
    return {};
  }
  IsotropicSearchData<T> data;
  data.check_orthogonal = cond != SubgroupCondition::Any;
  data.G = G;
  data.elts = *opt;
  size_t n_elem = data.elts.size();
  size_t r = D.orders.size();
  for (size_t i = 0; i < r; i++) {
    data.ord.push_back(UniversalScalarConversion<size_t, Tint>(D.orders[i]));
  }
  data.vecs.resize(n_elem);
  for (size_t e = 0; e < n_elem; e++) {
    MyVector<T> v = ZeroVector<T>(n);
    for (size_t i = 0; i < r; i++) {
      v += UniversalScalarConversion<T, size_t>(data.elts[e][i]) *
           D.gens.row(i).transpose();
    }
    data.vecs[e] = v;
  }
  data.g_vecs.resize(n_elem);
  for (size_t e = 0; e < n_elem; e++) {
    data.g_vecs[e] = G * data.vecs[e];
  }
  data.allowed.assign(n_elem, false);
  for (size_t e = 1; e < n_elem; e++) {
    T val = data.vecs[e].dot(data.g_vecs[e]);
    bool iso = true;
    if (cond == SubgroupCondition::QuadraticIsotropic) {
      iso = IsInteger(val / T(2));
    } else if (cond == SubgroupCondition::BilinearIsotropic) {
      iso = IsInteger(val);
    }
    data.allowed[e] = f_allowed(data.vecs[e]);
    if (iso && data.allowed[e]) {
      data.admissible.push_back(e);
    }
  }
  return data;
}

/*
  The isotropic subgroups H of D = L^# / L: q(H) = 0 (L even) when even is
  true, b(H, H) = 0 otherwise, whose non-zero elements all satisfy
  f_allowed (a property inherited by the subgroups, so that every such H
  is reached from 0 by adding one element at a time). The elements of D
  as vectors of L^#, and the subgroups as sorted indices into them, 0
  first.
 */
template <typename T> struct IsotropicSubgroupListing {
  bool too_long;
  std::vector<MyVector<T>> elements;
  std::vector<std::vector<size_t>> subgroups;
  // the generators of each subgroup
  std::vector<std::vector<size_t>> generators;
};

template <typename T>
IsotropicSubgroupListing<T> ListSubgroups(IsotropicSearchData<T> const &data,
                                          OverlatticeBounds const &bounds) {
  IsotropicSubgroupListing<T> res{false, data.vecs, {{0}}, {{}}};
  std::set<std::vector<size_t>> seen;
  seen.insert({0});
  for (size_t pos = 0; pos < res.subgroups.size(); pos++) {
    std::vector<size_t> H = res.subgroups[pos];
    std::vector<size_t> gens = res.generators[pos];
    std::set<size_t> H_set(H.begin(), H.end());
    for (size_t x : data.admissible) {
      if (H_set.count(x) > 0) {
        continue;
      }
      std::optional<std::vector<size_t>> H_new = data.span(H, gens, x);
      if (H_new && seen.insert(*H_new).second) {
        if (res.subgroups.size() >= bounds.max_subgroup) {
          res.too_long = true;
          return res;
        }
        res.subgroups.push_back(*H_new);
        std::vector<size_t> gens_new = gens;
        gens_new.push_back(x);
        res.generators.push_back(gens_new);
      }
    }
  }
  return res;
}

template <typename T, typename Tint, typename F>
IsotropicSubgroupListing<T> IsotropicSubgroups(MyMatrix<T> const &G, bool even,
                                               OverlatticeBounds const &bounds,
                                               F f_allowed) {
  SubgroupCondition cond = even ? SubgroupCondition::QuadraticIsotropic
                                : SubgroupCondition::BilinearIsotropic;
  std::optional<IsotropicSearchData<T>> opt =
      MakeIsotropicSearchData<T, Tint>(G, cond, bounds, f_allowed);
  if (!opt) {
    return {true, {}, {}, {}};
  }
  return ListSubgroups(*opt, bounds);
}

// The overlattice of L of the subgroup H (indices into elements).
template <typename T>
Overlattice<T> OverlatticeOfSubgroup(MyMatrix<T> const &G,
                                     std::vector<MyVector<T>> const &elements,
                                     std::vector<size_t> const &H) {
  int n = G.rows();
  MyMatrix<T> ext = ZeroMatrix<T>(n + H.size(), n);
  for (int i = 0; i < n; i++) {
    ext(i, i) = T(1);
  }
  for (size_t u = 0; u < H.size(); u++) {
    for (int j = 0; j < n; j++) {
      ext(n + u, j) = elements[H[u]](j);
    }
  }
  MyMatrix<T> basis = GetZbasis(ext);
  MyMatrix<T> gram = basis * G * basis.transpose();
#ifdef SANITY_CHECK_DISCRIMINANT_FORM
  T det_ratio = DeterminantMat(G) / DeterminantMat(gram);
  if (!IsIntegralMatrix(gram) ||
      det_ratio != UniversalScalarConversion<T, size_t>(H.size() * H.size())) {
    std::cerr << "DISC: an overlattice is not integral or not of index |H|\n";
    throw TerminalException{1};
  }
#endif
  return {H.size(), basis, gram};
}

/*
  The overlattices of L: the even ones (q isotropic subgroups, L even) when
  even is true, the integral ones (b isotropic) otherwise. L itself is the
  first.
 */
template <typename T, typename Tint>
OverlatticeListing<T> ListOverlattices(MyMatrix<T> const &G, bool even,
                                       OverlatticeBounds const &bounds) {
  auto f_all = [](MyVector<T> const &) -> bool { return true; };
  IsotropicSubgroupListing<T> sub =
      IsotropicSubgroups<T, Tint>(G, even, bounds, f_all);
  OverlatticeListing<T> res{sub.too_long, {}};
  if (sub.too_long) {
    return res;
  }
  for (auto const &H : sub.subgroups) {
    res.list.push_back(OverlatticeOfSubgroup(G, sub.elements, H));
#ifdef SANITY_CHECK_DISCRIMINANT_FORM
    if (even && !IsEvenDiagonal(res.list.back().gram)) {
      std::cerr << "DISC: an overlattice of a q-isotropic subgroup is odd\n";
      throw TerminalException{1};
    }
#endif
  }
  return res;
}

//
// The genus of a discriminant form
//

/*
  The even lattice K of signature (k_plus, k_minus) whose discriminant form
  is that of the even lattice X, if there is one (Nikulin 1.10.1): its
  genus is unique (Nikulin 1.9.4), found among the genera of signature
  (k_plus, k_minus) and determinant +-|det X| (EnumerateGenusSymbolsSignature)
  by the isometry test of the discriminant forms on the symbols, and a
  lattice is built for that genus only.
 */
template <typename T, typename Tint>
std::optional<MyMatrix<T>> EvenGenusOfDiscriminantForm(MyMatrix<T> const &X,
                                                       int k_plus, int k_minus,
                                                       std::ostream &os) {
  T det = T_abs(DeterminantMat(X));
  if (k_plus + k_minus == 0) {
    if (det == 1) {
      return ZeroMatrix<T>(0, 0);
    }
    return {};
  }
  Tint det_i = UniversalScalarConversion<Tint, T>(det);
  GenusSymbol<Tint> sym_x = GenusSymbolOfGram<T, Tint>(X);
  for (auto const &sym :
       EnumerateGenusSymbolsSignature<Tint>(k_plus, k_minus, det_i, true)) {
    if (DiscriminantFormsIsometricSymbols(sym, sym_x)) {
      MyMatrix<T> K = GenusSymbolRepresentative<T, Tint>(sym, os);
#ifdef SANITY_CHECK_DISCRIMINANT_FORM
      if (!DiscriminantFormsIsometric<T, Tint>(K, X, os)) {
        std::cerr << "DISC: the lattice of the genus found has not the "
                     "discriminant form of X\n";
        throw TerminalException{1};
      }
#endif
      return K;
    }
  }
  return {};
}

//
// The primitive embeddings
//

/*
  The primitive embeddings of an even lattice S into the genus of an even
  lattice M (Nikulin 1.15.1): such an embedding, with orthogonal complement
  K of signature (m_+ - s_+, m_- - s_-), is given by the glue, the graph
  Gamma of an isometry between a subgroup of D_S and one of D_M, that is an
  isotropic subgroup of the discriminant form q_S (+) (-q_M) of S (+) M(-1)
  meeting D_S and D_M in 0. The overlattice N of S (+) M(-1) by Gamma has
  the discriminant form Gamma^perp / Gamma, and K exists iff there is an
  even lattice of its signature with the discriminant form -q_N, that of
  N(-1); its genus is then unique. Conversely S (+) K, glued along the
  graph of an anti-isometry between subgroups of D_S and D_K, of order
  |D_S| / |Gamma| (from det M' = det S det K / |glue|^2 and |det K| = |det
  N| = |det S| |det M| / |Gamma|^2), is a lattice of the genus of M in
  which S and K are primitive: such a lattice is searched among the
  overlattices of S (+) K and given as a certificate of the embedding.

  The result is the list of the genera of the complements, one entry per
  genus with the order of its glue and the lattice of the certificate;
  too_long when a bound of OverlatticeBounds was reached (on |D_S| |D_M| or
  on |D_S| |D_K|, and on the numbers of subgroups).
 */
template <typename T> struct PrimitiveEmbedding {
  // |Gamma|, the order of the part of D_S glued to D_M
  size_t glue_order;
  // the Gram matrix of the complement K
  MyMatrix<T> complement;
  // a lattice M' of the genus of M containing S (+) K, S and K primitive:
  // its basis in the coordinates of S (+) K, and its Gram matrix
  MyMatrix<T> basis;
  MyMatrix<T> lattice;
};

template <typename T> struct PrimitiveEmbeddingListing {
  bool too_long;
  std::vector<PrimitiveEmbedding<T>> list;
};

// Whether the vector of L_1^# (+) L_2^# has both of its parts outside L_1,
// L_2 (rows of the first n1 and of the last coordinates).
template <typename T>
bool BothPartsNonIntegral(MyVector<T> const &v, int n1) {
  bool int1 = true, int2 = true;
  for (int i = 0; i < v.size(); i++) {
    if (!IsInteger(v(i))) {
      if (i < n1) {
        int1 = false;
      } else {
        int2 = false;
      }
    }
  }
  return !int1 && !int2;
}

/*
  An overlattice of S (+) K by a graph of order index, in the genus of M,
  or nothing (too_long is then set when a bound was reached). The graph is
  that of an injective map phi from a subgroup H_S of D_S of order index
  (D_S itself when index = |D_S|, otherwise one of the subgroups listed)
  to D_K with q_K(phi x) = -q_S(x) and b_K(phi x, phi y) = -b_S(x, y), found
  by a backtracking on the images of the generators of H_S: phi is extended
  to the span of the generators chosen so far, which checks that it is
  well defined and injective, and q and b are checked on the generators,
  which suffices as both are determined by their values there.
 */
template <typename T, typename Tint>
std::optional<Overlattice<T>>
GlueIntoGenus(MyMatrix<T> const &S, MyMatrix<T> const &K, size_t index,
              GenusSymbol<Tint> const &sym_M, OverlatticeBounds const &bounds,
              bool &too_long) {
  int n_s = S.rows(), n_k = K.rows();
  MyMatrix<T> P = BlockDiagonalSum(S, K);
  auto accept = [&](MyMatrix<T> const &gram) -> bool {
    return GenusSymbolOfGram<T, Tint>(gram) == sym_M;
  };
  if (n_k == 0) {
    // M' = S
    if (index == 1 && accept(S)) {
      return Overlattice<T>{1, IdentityMat<T>(n_s), S};
    }
    return {};
  }
  auto f_all = [](MyVector<T> const &) -> bool { return true; };
  std::optional<IsotropicSearchData<T>> opt_s =
      MakeIsotropicSearchData<T, Tint>(S, SubgroupCondition::Any, bounds, f_all);
  std::optional<IsotropicSearchData<T>> opt_k =
      MakeIsotropicSearchData<T, Tint>(K, SubgroupCondition::Any, bounds, f_all);
  if (!opt_s || !opt_k) {
    too_long = true;
    return {};
  }
  IsotropicSearchData<T> const &ds = *opt_s;
  IsotropicSearchData<T> const &dk = *opt_k;
  size_t n_s_elem = ds.vecs.size(), n_k_elem = dk.vecs.size();
  // the subgroups H_S with their generators
  std::vector<std::vector<size_t>> l_gens;
  if (index == n_s_elem) {
    // the generators of the Smith normal form, the unit coordinate vectors
    std::vector<size_t> gens;
    size_t mult = 1;
    for (size_t o : ds.ord) {
      gens.push_back(mult);
      mult *= o;
    }
    l_gens.push_back(gens);
  } else {
    IsotropicSubgroupListing<T> sub = ListSubgroups(ds, bounds);
    if (sub.too_long) {
      too_long = true;
      return {};
    }
    for (size_t u = 0; u < sub.subgroups.size(); u++) {
      if (sub.subgroups[u].size() == index) {
        l_gens.push_back(sub.generators[u]);
      }
    }
  }
  auto b_val = [](IsotropicSearchData<T> const &d, size_t e1, size_t e2) -> T {
    return d.vecs[e1].dot(d.g_vecs[e2]);
  };
  static constexpr size_t NONE = std::numeric_limits<size_t>::max();
  for (auto const &gens : l_gens) {
    size_t r = gens.size();
    // the candidate images of each generator, by the value of q
    std::vector<std::vector<size_t>> cand(r);
    for (size_t i = 0; i < r; i++) {
      T q_s = b_val(ds, gens[i], gens[i]);
      for (size_t y = 0; y < n_k_elem; y++) {
        if (IsInteger((b_val(dk, y, y) + q_s) / T(2))) {
          cand[i].push_back(y);
        }
      }
    }
    std::vector<size_t> phi(n_s_elem, NONE);
    std::vector<bool> used(n_k_elem, false);
    std::vector<size_t> domain{0};
    phi[0] = 0;
    used[0] = true;
    std::vector<size_t> chosen(r, NONE);
    std::optional<Overlattice<T>> found;
    std::function<void(size_t)> rec = [&](size_t k) -> void {
      if (found) {
        return;
      }
      if (k == r) {
        if (domain.size() != index) {
          return;
        }
        std::vector<MyVector<T>> elements;
        std::vector<size_t> H;
        for (size_t x : domain) {
          MyVector<T> v(n_s + n_k);
          for (int i = 0; i < n_s; i++) {
            v(i) = ds.vecs[x](i);
          }
          for (int i = 0; i < n_k; i++) {
            v(n_s + i) = dk.vecs[phi[x]](i);
          }
          H.push_back(elements.size());
          elements.push_back(v);
        }
        Overlattice<T> ov = OverlatticeOfSubgroup(P, elements, H);
        if (accept(ov.gram)) {
          found = ov;
        }
        return;
      }
      size_t g = gens[k];
      if (phi[g] != NONE) {
        chosen[k] = phi[g];
        rec(k + 1);
        return;
      }
      for (size_t y : cand[k]) {
        bool ok = true;
        for (size_t j = 0; j < k && ok; j++) {
          if (!IsInteger(b_val(dk, y, chosen[j]) + b_val(ds, g, gens[j]))) {
            ok = false;
          }
        }
        if (!ok) {
          continue;
        }
        // phi on the span of the domain and g: h + m g -> phi(h) + m y
        std::vector<size_t> added;
        std::vector<size_t> old_domain = domain;
        size_t mx = g, my = y;
        while (ok && !(phi[mx] != NONE &&
                       std::find(old_domain.begin(), old_domain.end(), mx) !=
                           old_domain.end())) {
          for (size_t h : old_domain) {
            size_t e = ds.add(h, mx);
            size_t f = dk.add(phi[h], my);
            if (phi[e] != NONE) {
              if (phi[e] != f) {
                ok = false;
                break;
              }
              continue;
            }
            if (used[f]) {
              ok = false;
              break;
            }
            phi[e] = f;
            used[f] = true;
            added.push_back(e);
            domain.push_back(e);
          }
          mx = ds.add(mx, g);
          my = dk.add(my, y);
        }
        // m g in the old domain: its image must be m y
        if (ok && phi[mx] != my) {
          ok = false;
        }
        if (ok) {
          chosen[k] = y;
          rec(k + 1);
        }
        for (size_t e : added) {
          used[phi[e]] = false;
          phi[e] = NONE;
        }
        domain = old_domain;
        if (found) {
          return;
        }
      }
    };
    rec(0);
    if (found) {
      return found;
    }
  }
  return {};
}

template <typename T, typename Tint>
PrimitiveEmbeddingListing<T>
PrimitiveEmbeddingComplements(MyMatrix<T> const &S, MyMatrix<T> const &M,
                              OverlatticeBounds const &bounds, std::ostream &os) {
  PrimitiveEmbeddingListing<T> res{false, {}};
  LatticeSignature sig_s = SignatureOfGram(S, os);
  LatticeSignature sig_m = SignatureOfGram(M, os);
  int k_plus = sig_m.n_plus - sig_s.n_plus;
  int k_minus = sig_m.n_minus - sig_s.n_minus;
  if (k_plus < 0 || k_minus < 0) {
    return res;
  }
  int n_s = S.rows();
  GenusSymbol<Tint> sym_M = GenusSymbolOfGram<T, Tint>(M);
  MyMatrix<T> P = BlockDiagonalSum(S, -M);
  auto f_graph = [&](MyVector<T> const &v) -> bool {
    return BothPartsNonIntegral(v, n_s);
  };
  IsotropicSubgroupListing<T> sub =
      IsotropicSubgroups<T, Tint>(P, true, bounds, f_graph);
  if (sub.too_long) {
    res.too_long = true;
    return res;
  }
  // the genera of the N met, which give the genera of the complements
  std::vector<GenusSymbol<Tint>> l_sym_n;
  std::vector<GenusSymbol<Tint>> l_sym_k;
  for (auto const &H : sub.subgroups) {
    Overlattice<T> N = OverlatticeOfSubgroup(P, sub.elements, H);
    GenusSymbol<Tint> sym_n = GenusSymbolOfGram<T, Tint>(N.gram);
    if (std::find(l_sym_n.begin(), l_sym_n.end(), sym_n) != l_sym_n.end()) {
      continue;
    }
    l_sym_n.push_back(sym_n);
    std::optional<MyMatrix<T>> opt_k = EvenGenusOfDiscriminantForm<T, Tint>(
        -N.gram, k_plus, k_minus, os);
    if (!opt_k) {
      continue;
    }
    MyMatrix<T> const &K = *opt_k;
    // a complement of rank 0 is unique, its genus has no symbol here
    if (K.rows() > 0) {
      GenusSymbol<Tint> sym_k = GenusSymbolOfGram<T, Tint>(K);
      if (std::find(l_sym_k.begin(), l_sym_k.end(), sym_k) != l_sym_k.end()) {
        continue;
      }
      l_sym_k.push_back(sym_k);
    } else if (!res.list.empty()) {
      continue;
    }
    bool too_long = false;
    // |D_S| / |Gamma|, |D_S| = |det S|
    size_t index =
        UniversalScalarConversion<size_t, T>(T_abs(DeterminantMat(S))) /
        H.size();
    std::optional<Overlattice<T>> opt_ov =
        GlueIntoGenus<T, Tint>(S, K, index, sym_M, bounds, too_long);
    if (too_long) {
      res.too_long = true;
      return res;
    }
#ifdef SANITY_CHECK_DISCRIMINANT_FORM
    if (!opt_ov) {
      std::cerr << "DISC: S (+) K has no overlattice in the genus of M, "
                   "against Nikulin 1.15.1\n";
      throw TerminalException{1};
    }
#endif
    res.list.push_back({H.size(), K, opt_ov->basis, opt_ov->gram});
  }
  return res;
}

/*
  The genera of the orthogonal complements K of the primitive embeddings of
  the even lattice L into the even unimodular lattices of signature (l_+,
  l_-): the primitive embeddings into the genus of the even unimodular
  lattice of that signature, empty when there is none (the Brown invariant
  l_+ - l_- mod 8 is not 0).
 */
template <typename T, typename Tint>
PrimitiveEmbeddingListing<T>
UnimodularEmbeddingComplements(MyMatrix<T> const &G, int l_plus, int l_minus,
                               OverlatticeBounds const &bounds, std::ostream &os) {
  if (BrownInvariantOfSignature(l_plus, l_minus) != 0) {
    return {false, {}};
  }
  return PrimitiveEmbeddingComplements<T, Tint>(
      G, EvenUnimodularGram<T>(l_plus, l_minus), bounds, os);
}

// clang-format off
#endif  // SRC_GENERA_DISCRIMINANTFORM_H_
// clang-format on
