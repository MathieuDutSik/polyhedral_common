// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_DISCRIMINANTFORM_H_
#define SRC_GENERA_DISCRIMINANTFORM_H_

// clang-format off
#include "GenusSymbol.h"
#include "RootEmbeddings.h"
#include "SignatureSymmetric.h"
#include "MAT_MatrixInt.h"
#include <optional>
#include <set>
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
    genera are compared by their local symbols (GenusSymbolOfGram).
  - The overlattices: the lattices M with L subset M subset L^# are the
    subgroups H = M / L of D, M integral iff H is totally isotropic for b
    (b(x, y) = 0 on H), M even iff H is totally isotropic for q (L even).
    The isotropic subgroups are listed by adding to each of them an
    admissible element orthogonal to it: the span stays isotropic, as
    q(h + k x) = q(h) + k^2 q(x) + 2 k b(h, x).
  - The primitive embeddings into an even unimodular lattice: an even L of
    signature (s_+, s_-) embeds primitively into an even unimodular
    lattice of signature (l_+, l_-) iff there is an even lattice K, the
    orthogonal complement, of signature (l_+ - s_+, l_- - s_-) with q_K
    isometric to -q_L (Nikulin 1.6.1), that is to the discriminant form of
    L(-1). For a definite K the candidate genera are those of the even
    definite lattices of rank l_+ + l_- - s_+ - s_- and determinant |det L|
    (EnumerateGenusSymbols), kept when their discriminant form is that of
    L(-1).

  References:
  - V. V. Nikulin, Integral symmetric bilinear forms and some of their
    applications, Math. USSR Izv. 14 (1980), 103-167. (Theorem 1.3.1, Corollary
    1.9.4, Proposition 1.4.1 and Theorem 1.6.1: discriminant forms,
    overlattices, primitive embeddings into unimodular lattices)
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
MyMatrix<T> BlockDiagonalSum(MyMatrix<T> const &A, MyMatrix<T> const &B) {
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
  Whether the discriminant forms of the even lattices of Gram matrices G1
  and G2 are isometric.
 */
template <typename T, typename Tint>
bool DiscriminantFormsIsometric(MyMatrix<T> const &G1, MyMatrix<T> const &G2,
                                std::ostream &os) {
  LatticeSignature s1 = SignatureOfGram(G1, os);
  LatticeSignature s2 = SignatureOfGram(G2, os);
  int brown1 = s1.n_plus - s1.n_minus, brown2 = s2.n_plus - s2.n_minus;
  if (((brown1 - brown2) % 8 + 8) % 8 != 0) {
    return false;
  }
  if (T_abs(DeterminantMat(G1)) != T_abs(DeterminantMat(G2))) {
    return false;
  }
  int c = ((s2.n_plus - s2.n_minus) % 8 + 8) % 8;
  MyMatrix<T> M1 =
      BlockDiagonalSum(G1, EvenUnimodularGram<T>(s2.n_plus, s2.n_minus + c));
  MyMatrix<T> M2 =
      BlockDiagonalSum(G2, EvenUnimodularGram<T>(s1.n_plus, s1.n_minus + c));
  return GenusSymbolOfGram<T, Tint>(M1) == GenusSymbolOfGram<T, Tint>(M2);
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
  The overlattices of L: the even ones (q isotropic subgroups, L even) when
  even is true, the integral ones (b isotropic) otherwise. L itself is the
  first.
 */
template <typename T, typename Tint>
OverlatticeListing<T> ListOverlattices(MyMatrix<T> const &G, bool even,
                                       OverlatticeBounds const &bounds) {
  int n = G.rows();
  DiscriminantForm<T, Tint> D = ComputeDiscriminantForm<T, Tint>(G);
  OverlatticeListing<T> res{false, {}};
  std::optional<std::vector<std::vector<size_t>>> opt =
      DiscriminantFormElements(D, bounds.max_group);
  if (!opt) {
    res.too_long = true;
    return res;
  }
  std::vector<std::vector<size_t>> const &elts = *opt;
  size_t n_elem = elts.size();
  size_t r = D.orders.size();
  std::vector<size_t> ord(r);
  for (size_t i = 0; i < r; i++) {
    ord[i] = UniversalScalarConversion<size_t, Tint>(D.orders[i]);
  }
  auto index_of = [&](std::vector<size_t> const &x) -> size_t {
    size_t e = 0, mult = 1;
    for (size_t i = 0; i < r; i++) {
      e += x[i] * mult;
      mult *= ord[i];
    }
    return e;
  };
  auto add = [&](size_t e1, size_t e2) -> size_t {
    std::vector<size_t> x(r);
    for (size_t i = 0; i < r; i++) {
      x[i] = (elts[e1][i] + elts[e2][i]) % ord[i];
    }
    return index_of(x);
  };
  auto vec_of = [&](size_t e) -> MyVector<T> {
    MyVector<T> v = ZeroVector<T>(n);
    for (size_t i = 0; i < r; i++) {
      v += UniversalScalarConversion<T, size_t>(elts[e][i]) *
           D.gens.row(i).transpose();
    }
    return v;
  };
  std::vector<MyVector<T>> vecs(n_elem);
  for (size_t e = 0; e < n_elem; e++) {
    vecs[e] = vec_of(e);
  }
  // b(x, y) in Z, and q(x) in 2Z or b(x, x) in Z
  auto orthogonal = [&](size_t e1, size_t e2) -> bool {
    T val = vecs[e1].dot(G * vecs[e2]);
    return IsInteger(val);
  };
  std::vector<size_t> admissible;
  for (size_t e = 1; e < n_elem; e++) {
    T val = vecs[e].dot(G * vecs[e]);
    bool ok = even ? IsInteger(val / T(2)) : IsInteger(val);
    if (ok) {
      admissible.push_back(e);
    }
  }
  std::set<std::vector<size_t>> seen;
  std::vector<std::vector<size_t>> l_sub{{0}};
  seen.insert({0});
  for (size_t pos = 0; pos < l_sub.size(); pos++) {
    std::vector<size_t> H = l_sub[pos];
    std::set<size_t> H_set(H.begin(), H.end());
    for (size_t x : admissible) {
      if (H_set.count(x) > 0) {
        continue;
      }
      bool ok = true;
      for (size_t h : H) {
        if (!orthogonal(h, x)) {
          ok = false;
          break;
        }
      }
      if (!ok) {
        continue;
      }
      // the span of H and x
      std::set<size_t> span(H.begin(), H.end());
      size_t mx = x;
      while (mx != 0) {
        for (size_t h : H) {
          span.insert(add(h, mx));
        }
        mx = add(mx, x);
      }
      std::vector<size_t> H_new(span.begin(), span.end());
      if (seen.insert(H_new).second) {
        if (l_sub.size() >= bounds.max_subgroup) {
          res.too_long = true;
          return res;
        }
        l_sub.push_back(H_new);
      }
    }
  }
  for (auto const &H : l_sub) {
    MyMatrix<T> ext(n + H.size(), n);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        ext(i, j) = (i == j) ? T(1) : T(0);
      }
    }
    for (size_t u = 0; u < H.size(); u++) {
      for (int j = 0; j < n; j++) {
        ext(n + u, j) = vecs[H[u]](j);
      }
    }
    MyMatrix<T> basis = GetZbasis(ext);
    MyMatrix<T> gram = basis * G * basis.transpose();
#ifdef SANITY_CHECK_DISCRIMINANT_FORM
    T det_ratio = DeterminantMat(G) / DeterminantMat(gram);
    if (!IsIntegralMatrix(gram) || (even && !IsEvenDiagonal(gram)) ||
        det_ratio != UniversalScalarConversion<T, size_t>(H.size() * H.size())) {
      std::cerr << "DISC: an overlattice is not integral, not even, or not "
                   "of index |H|\n";
      throw TerminalException{1};
    }
#endif
    res.list.push_back({H.size(), basis, gram});
  }
  return res;
}

//
// The primitive embeddings into an even unimodular lattice
//

/*
  The genera of the orthogonal complements K of the primitive embeddings of
  the even lattice L into the even unimodular lattices of signature (l_+,
  l_-), when K is definite: one Gram matrix per genus. L embeds primitively
  into such a lattice iff the list is not empty. A K of rank 0 exists iff L
  is unimodular. An indefinite K is a case not done.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>> UnimodularEmbeddingComplements(MyMatrix<T> const &G,
                                                        int l_plus, int l_minus,
                                                        std::ostream &os) {
  LatticeSignature s = SignatureOfGram(G, os);
  int k_plus = l_plus - s.n_plus, k_minus = l_minus - s.n_minus;
  std::vector<MyMatrix<T>> res;
  if (k_plus < 0 || k_minus < 0 || ((l_plus - l_minus) % 8 + 8) % 8 != 0) {
    return res;
  }
  T det = T_abs(DeterminantMat(G));
  int k_rank = k_plus + k_minus;
  if (k_rank == 0) {
    if (det == 1) {
      res.push_back(ZeroMatrix<T>(0, 0));
    }
    return res;
  }
  if (k_plus > 0 && k_minus > 0) {
    std::cerr << "DISC: the complement is indefinite, of signature (" << k_plus
              << "," << k_minus << "), a case not done\n";
    throw TerminalException{1};
  }
  MyMatrix<T> G_neg = -G;
  Tint det_i = UniversalScalarConversion<Tint, T>(det);
  for (auto const &sym : EnumerateGenusSymbols<Tint>(k_rank, det_i, true)) {
    MyMatrix<T> K = GenusSymbolRepresentative<T, Tint>(sym, os);
    if (k_minus > 0) {
      K = -K;
    }
    if (DiscriminantFormsIsometric<T, Tint>(K, G_neg, os)) {
      res.push_back(K);
    }
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_DISCRIMINANTFORM_H_
// clang-format on
