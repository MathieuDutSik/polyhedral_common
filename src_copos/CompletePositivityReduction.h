// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_COPOS_COMPLETEPOSITIVITYREDUCTION_H_
#define SRC_COPOS_COMPLETEPOSITIVITYREDUCTION_H_

// clang-format off
#include "GRAPH_GraphicalBasic.h"
#include "GRAPH_PfaffianOrientation.h"
#include "MAT_Matrix.h"
#include "MAT_NonUniqueRescale.h"
#include "SignatureSymmetric.h"
#include "StrictPositivity.h"
#include <optional>
#include <utility>
#include <vector>
// clang-format on

/*
  The combinatorial reductions of the complete positivity test, done before
  the walk of TestingAttemptStrictPositivity and on the parts that it
  cannot settle. Let A be a rational symmetric matrix and G(A) the graph of
  its positive off-diagonal entries. The rules are, in order:

  (a) A completely positive matrix is doubly non-negative (DNN): positive
      semidefinite and entrywise non-negative. If A is not, a certificate
      is given directly: the copositive matrix E_ij + E_ji for a negative
      entry a_ij (E_ii for a diagonal one), and x x^T for a vector x with
      x^T A x < 0.
  (b) A vertex with a_ii = 0 has a zero row (A is PSD) and is removed.
  (c) A is completely positive if and only if each block A[K], for K a
      connected component of G(A), is. A certificate of a block, extended
      by zeros, is one of A.
  (d) Bipartite graph. If G(A[K]) is bipartite with colouring s, then
      M = S A[K] S is a PSD Z-matrix, that is an M-matrix, and has a
      rational vector x > 0 with M x >= 0: the kernel vector if M is
      singular (M is irreducible, so the kernel has dimension one and is
      spanned by a positive vector), x = M^{-1} 1 otherwise. Then
          D_x M D_x = sum_{ij edge} c_ij (e_i - e_j)(e_i - e_j)^T
                    + sum_i d_i e_i e_i^T
      with c_ij = a_ij x_i x_j > 0 and d_i = x_i (M x)_i >= 0, and so
          A[K] = sum_{ij edge} c_ij (e_i/x_i + e_j/x_j)(e_i/x_i + e_j/x_j)^T
               + sum_i (d_i / x_i^2) e_i e_i^T,
      a rational factorization with at most |E| + n terms. So a DNN matrix
      with a bipartite graph is completely positive, trees being a special
      case.
  (e) Pendant vertex. If i has a single neighbour j in G(A[K]), every
      non-negative vector b of a factorization with b_i > 0 is supported on
      {i, j}, and the sum of their b b^T is a 2x2 PSD block with entries
      a_ii, a_ij and t >= a_ij^2 / a_ii. Lowering t to its minimum keeps a
      factorization, since E_jj is completely positive. So A[K] is
      completely positive if and only if
          A[K] - (1 / a_ii) v v^T,   v = a_ii e_i + a_ij e_j,
      is, and that matrix has row i zero. A vertex with no neighbour gives
      the term a_ii e_i e_i^T. The peeling is iterated; it removes all the
      trees hanging from the core of G(A[K]).
  The components of the core that are bipartite are factorized by (d), the
  others go to the walk. If the walk does not find a core completely
  positive, its certificate is one of the core, not of A[K] (the peeling
  changed the diagonal), so the walk is then run on A[K] itself and its
  answer is returned.

  The graphs for which every DNN matrix is completely positive are those
  with no odd cycle of length at least 5 (Kogan and Berman). The rules
  above use only their bipartite and tree parts, because they give an
  explicit rational factorization, which the output requires.
 */

#ifdef DEBUG
# define DEBUG_COMPLETE_POSITIVITY_REDUCTION
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
#endif

// A vector x with x^T A x < 0, if A is not positive semidefinite.
template <typename T>
std::optional<MyVector<T>> NegativeNormVector(MyMatrix<T> const &A,
                                              std::ostream &os) {
  int n = A.rows();
  NSPreduction<T> NSP = NullspaceReduction(A);
  int dim_nd = NSP.NonDegenerate.rows();
  int dim_kern = n - dim_nd;
  DiagSymMat<T> diag =
      DiagonalizeNonDegenerateSymmetricMatrix(NSP.NonDegenerate, os);
  for (int i = 0; i < dim_nd; i++) {
    if (diag.RedMat(i, i) < 0) {
      MyVector<T> x = ZeroVector<T>(n);
      for (int k = 0; k < dim_nd; k++) {
        for (int u = 0; u < n; u++) {
          x(u) += diag.Transform(i, k) * NSP.Transform(dim_kern + k, u);
        }
      }
#ifdef SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
      if (EvaluationQuadForm<T, T>(A, x) >= 0) {
        std::cerr << "CPR: the vector of NegativeNormVector has a "
                     "non-negative norm\n";
        throw TerminalException{1};
      }
#endif
      return x;
    }
  }
  return {};
}

// A factorization sum_k coeff[k] vect[k] vect[k]^T being built, with
// non-negative integral vectors of length n.
template <typename T, typename Tint> struct CompletePositiveFactorization {
  std::vector<MyVector<Tint>> vect;
  std::vector<T> coeff;
};

// Adds c v v^T for a non-negative rational vector v, after scaling v to a
// primitive integral vector. The indices of v are mapped by indices.
template <typename T, typename Tint>
void CompletePositiveAddRankOne(CompletePositiveFactorization<T, Tint> &fact,
                                T const &c, MyVector<T> const &v,
                                std::vector<size_t> const &indices,
                                size_t const &n) {
  FractionVector<T> fr = RemoveFractionVectorPlusCoeff(v);
  // fr.TheVect = fr.TheMult * v, so c v v^T = (c / TheMult^2) TheVect TheVect^T
  // and the sign of TheMult does not matter once the vector is made
  // non-negative.
  T mult = fr.TheMult;
  bool negate = mult < 0;
  MyVector<Tint> w = ZeroVector<Tint>(n);
  for (size_t i = 0; i < indices.size(); i++) {
    T val = fr.TheVect(i);
    if (negate) {
      val = -val;
    }
    w(indices[i]) = UniversalScalarConversion<Tint, T>(val);
  }
  fact.vect.push_back(w);
  fact.coeff.push_back(c / (mult * mult));
}

// Factorization of a DNN matrix with a connected bipartite graph and a
// positive diagonal, rule (d). The vectors are mapped by indices.
template <typename T, typename Tint>
void CompletePositiveBipartiteFactorization(
    CompletePositiveFactorization<T, Tint> &fact, MyMatrix<T> const &B,
    std::vector<int> const &color, std::vector<size_t> const &indices,
    size_t const &n_tot) {
  int n = B.rows();
  MyMatrix<T> M = B;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (color[i] != color[j]) {
        M(i, j) = -B(i, j);
      }
    }
  }
  MyVector<T> x(n);
  MyMatrix<T> NSP = NullspaceMat(M);
#ifdef SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
  if (NSP.rows() > 1) {
    std::cerr << "CPR: an irreducible PSD M-matrix has a kernel of dimension "
                 "at most one, found " << NSP.rows() << "\n";
    throw TerminalException{1};
  }
#endif
  if (NSP.rows() == 1) {
    x = GetMatrixRow(NSP, 0);
    if (x(0) < 0) {
      x = -x;
    }
  } else {
    MyVector<T> ones(n);
    for (int i = 0; i < n; i++) {
      ones(i) = T(1);
    }
    x = Inverse(M) * ones;
  }
#ifdef SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
  for (int i = 0; i < n; i++) {
    if (x(i) <= 0) {
      std::cerr << "CPR: the scaling vector of the M-matrix should be "
                   "positive\n";
      throw TerminalException{1};
    }
  }
#endif
  MyVector<T> Mx = M * x;
  for (int i = 0; i < n; i++) {
    for (int j = i + 1; j < n; j++) {
      if (B(i, j) > 0) {
        T c = B(i, j) * x(i) * x(j);
        MyVector<T> u(2);
        u(0) = T(1) / x(i);
        u(1) = T(1) / x(j);
        CompletePositiveAddRankOne(fact, c, u, {indices[i], indices[j]}, n_tot);
      }
    }
    T d = x(i) * Mx(i);
#ifdef SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
    if (d < 0) {
      std::cerr << "CPR: the M-matrix scaling should have M x >= 0\n";
      throw TerminalException{1};
    }
#endif
    if (d > 0) {
      MyVector<T> u(1);
      u(0) = T(1);
      T coeff = d / (x(i) * x(i));
      CompletePositiveAddRankOne(fact, coeff, u, {indices[i]}, n_tot);
    }
  }
}

template <typename T>
GraphListAdj PositiveEntryGraph(MyMatrix<T> const &A) {
  size_t n = A.rows();
  std::vector<std::pair<size_t, size_t>> edges;
  for (size_t i = 0; i < n; i++) {
    for (size_t j = i + 1; j < n; j++) {
      if (A(i, j) > 0) {
        edges.push_back({i, j});
      }
    }
  }
  return GraphListAdj(edges, n);
}

template <typename T>
MyMatrix<T> CompletePositiveSubMatrix(MyMatrix<T> const &A,
                                      std::vector<size_t> const &S) {
  size_t m = S.size();
  MyMatrix<T> B(m, m);
  for (size_t i = 0; i < m; i++) {
    for (size_t j = 0; j < m; j++) {
      B(i, j) = A(S[i], S[j]);
    }
  }
  return B;
}

// Appends the walk's factorization of a principal submatrix, mapped by
// indices.
template <typename T, typename Tint>
void CompletePositiveAddWalk(CompletePositiveFactorization<T, Tint> &fact,
                             TestStrictPositivity<T, Tint> const &res,
                             std::vector<size_t> const &indices,
                             size_t const &n) {
  for (int k = 0; k < res.RealizingFamily.rows(); k++) {
    MyVector<Tint> w = ZeroVector<Tint>(n);
    for (size_t i = 0; i < indices.size(); i++) {
      w(indices[i]) = res.RealizingFamily(k, i);
    }
    fact.vect.push_back(w);
    fact.coeff.push_back(res.ListCoeff(k));
  }
}

// The complete positivity test of a block A[K] with a connected graph and
// a positive diagonal: rules (d) and (e), then the walk.
template <typename T, typename Tint>
std::optional<MyMatrix<T>>
CompletePositiveComponent(CompletePositiveFactorization<T, Tint> &fact,
                          MyMatrix<T> const &B,
                          std::vector<size_t> const &indices, size_t const &n,
                          std::ostream &os) {
  size_t m = B.rows();
  if (m == 1) {
    MyVector<T> u(1);
    u(0) = T(1);
    CompletePositiveAddRankOne(fact, B(0, 0), u, indices, n);
    return {};
  }
  std::optional<std::vector<int>> opt_color =
      GRAPH_Bipartition(PositiveEntryGraph(B));
  if (opt_color) {
#ifdef DEBUG_COMPLETE_POSITIVITY_REDUCTION
    os << "CPR: bipartite component of size " << m << "\n";
#endif
    CompletePositiveBipartiteFactorization(fact, B, *opt_color, indices, n);
    return {};
  }
  // The peeling of the pendant vertices, rule (e), into a local list that
  // is kept only if the core is settled.
  CompletePositiveFactorization<T, Tint> fact_loc;
  MyMatrix<T> W = B;
  std::vector<bool> active(m, true);
  bool changed = true;
  while (changed) {
    changed = false;
    for (size_t i = 0; i < m; i++) {
      if (!active[i]) {
        continue;
      }
      if (W(i, i) == 0) {
#ifdef SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
        for (size_t j = 0; j < m; j++) {
          if (active[j] && j != i && W(i, j) != 0) {
            std::cerr << "CPR: a zero diagonal entry of a PSD matrix with a "
                         "non-zero row\n";
            throw TerminalException{1};
          }
        }
#endif
        active[i] = false;
        changed = true;
        continue;
      }
      std::vector<size_t> neighbors;
      for (size_t j = 0; j < m; j++) {
        if (active[j] && j != i && W(i, j) > 0) {
          neighbors.push_back(j);
        }
      }
      if (neighbors.size() == 0) {
        MyVector<T> u(1);
        u(0) = T(1);
        CompletePositiveAddRankOne(fact_loc, W(i, i), u, {indices[i]}, n);
        active[i] = false;
        changed = true;
      } else if (neighbors.size() == 1) {
        size_t j = neighbors[0];
        MyVector<T> u(2);
        u(0) = W(i, i);
        u(1) = W(i, j);
        T inv = T(1) / W(i, i);
        CompletePositiveAddRankOne(fact_loc, inv, u,
                                   {indices[i], indices[j]}, n);
        W(j, j) -= W(i, j) * W(i, j) / W(i, i);
        W(i, j) = 0;
        W(j, i) = 0;
        active[i] = false;
        changed = true;
      }
    }
  }
  std::vector<size_t> core;
  for (size_t i = 0; i < m; i++) {
    if (active[i]) {
      core.push_back(i);
    }
  }
#ifdef DEBUG_COMPLETE_POSITIVITY_REDUCTION
  os << "CPR: component of size " << m << ", core of size " << core.size()
     << " after the peeling\n";
#endif
  MyMatrix<T> Wcore = CompletePositiveSubMatrix(W, core);
  std::vector<std::vector<size_t>> l_conn =
      ConnectedComponents_set(PositiveEntryGraph(Wcore));
  bool core_settled = true;
  for (auto &conn : l_conn) {
    std::vector<size_t> conn_glob, conn_loc;
    for (auto &k : conn) {
      conn_loc.push_back(core[k]);
      conn_glob.push_back(indices[core[k]]);
    }
    MyMatrix<T> C = CompletePositiveSubMatrix(W, conn_loc);
    std::optional<std::vector<int>> opt_c =
        GRAPH_Bipartition(PositiveEntryGraph(C));
    if (opt_c) {
      CompletePositiveBipartiteFactorization(fact_loc, C, *opt_c, conn_glob,
                                             n);
      continue;
    }
    TestStrictPositivity<T, Tint> res = TestingAttemptStrictPositivity<T, Tint>(
        C, IdentityMat<Tint>(C.rows()), os);
    if (!res.result) {
      core_settled = false;
      break;
    }
    CompletePositiveAddWalk(fact_loc, res, conn_glob, n);
  }
  if (core_settled) {
    for (size_t k = 0; k < fact_loc.vect.size(); k++) {
      fact.vect.push_back(fact_loc.vect[k]);
      fact.coeff.push_back(fact_loc.coeff[k]);
    }
    return {};
  }
#ifdef DEBUG_COMPLETE_POSITIVITY_REDUCTION
  os << "CPR: the walk did not settle the core, running it on the block\n";
#endif
  TestStrictPositivity<T, Tint> res =
      TestingAttemptStrictPositivity<T, Tint>(B, IdentityMat<Tint>(m), os);
  if (!res.result) {
    return res.CertificateNonStrictlyPositive;
  }
  CompletePositiveAddWalk(fact, res, indices, n);
  return {};
}

/*
  The complete positivity test with the reductions (a) to (e) above. The
  result has the same meaning as the one of TestingAttemptStrictPositivity:
  a factorization with non-negative integral vectors, or a copositive
  matrix whose scalar product with eMat is non-positive.
 */
template <typename T, typename Tint>
TestStrictPositivity<T, Tint>
TestCompletePositivity(MyMatrix<T> const &eMat, std::ostream &os) {
  size_t n = eMat.rows();
  auto certificate = [&](MyMatrix<T> const &C) -> TestStrictPositivity<T, Tint> {
#ifdef SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
    if (MatrixScalarProduct(C, eMat) > 0) {
      std::cerr << "CPR: the certificate has a positive scalar product\n";
      throw TerminalException{1};
    }
#endif
    return {false, {}, {}, C};
  };
  // Rule (a)
  for (size_t i = 0; i < n; i++) {
    for (size_t j = i; j < n; j++) {
      if (eMat(i, j) < 0) {
#ifdef DEBUG_COMPLETE_POSITIVITY_REDUCTION
        os << "CPR: negative entry at " << i << " " << j << "\n";
#endif
        MyMatrix<T> C = ZeroMatrix<T>(n, n);
        C(i, j) = T(1);
        C(j, i) = T(1);
        return certificate(C);
      }
    }
  }
  std::optional<MyVector<T>> opt_neg = NegativeNormVector(eMat, os);
  if (opt_neg) {
#ifdef DEBUG_COMPLETE_POSITIVITY_REDUCTION
    os << "CPR: the matrix is not positive semidefinite\n";
#endif
    MyVector<T> const &x = *opt_neg;
    MyMatrix<T> C(n, n);
    for (size_t i = 0; i < n; i++) {
      for (size_t j = 0; j < n; j++) {
        C(i, j) = x(i) * x(j);
      }
    }
    return certificate(C);
  }
  // Rules (b) and (c)
  std::vector<size_t> support;
  for (size_t i = 0; i < n; i++) {
    if (eMat(i, i) > 0) {
      support.push_back(i);
    }
  }
  MyMatrix<T> A = CompletePositiveSubMatrix(eMat, support);
  std::vector<std::vector<size_t>> l_conn =
      ConnectedComponents_set(PositiveEntryGraph(A));
#ifdef DEBUG_COMPLETE_POSITIVITY_REDUCTION
  os << "CPR: n=" << n << " |support|=" << support.size()
     << " |components|=" << l_conn.size() << "\n";
#endif
  CompletePositiveFactorization<T, Tint> fact;
  for (auto &conn : l_conn) {
    std::vector<size_t> indices;
    for (auto &k : conn) {
      indices.push_back(support[k]);
    }
    MyMatrix<T> B = CompletePositiveSubMatrix(eMat, indices);
    std::optional<MyMatrix<T>> opt_cert =
        CompletePositiveComponent(fact, B, indices, n, os);
    if (opt_cert) {
      MyMatrix<T> C = ZeroMatrix<T>(n, n);
      size_t m = indices.size();
      for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < m; j++) {
          C(indices[i], indices[j]) = (*opt_cert)(i, j);
        }
      }
      return certificate(C);
    }
  }
  size_t n_term = fact.vect.size();
  MyMatrix<Tint> RealizingFamily(n_term, n);
  MyVector<T> ListCoeff(n_term);
  for (size_t k = 0; k < n_term; k++) {
    AssignMatrixRow(RealizingFamily, k, fact.vect[k]);
    ListCoeff(k) = fact.coeff[k];
  }
#ifdef SANITY_CHECK_COMPLETE_POSITIVITY_REDUCTION
  MyMatrix<T> Sum = ZeroMatrix<T>(n, n);
  for (size_t k = 0; k < n_term; k++) {
    if (ListCoeff(k) <= 0) {
      std::cerr << "CPR: a coefficient of the factorization is not positive\n";
      throw TerminalException{1};
    }
    for (size_t i = 0; i < n; i++) {
      if (RealizingFamily(k, i) < 0) {
        std::cerr << "CPR: a vector of the factorization is not "
                     "non-negative\n";
        throw TerminalException{1};
      }
      for (size_t j = 0; j < n; j++) {
        T prod = UniversalScalarConversion<T, Tint>(RealizingFamily(k, i) *
                                                    RealizingFamily(k, j));
        Sum(i, j) += ListCoeff(k) * prod;
      }
    }
  }
  if (Sum != eMat) {
    std::cerr << "CPR: the factorization does not sum to the matrix\n";
    throw TerminalException{1};
  }
#endif
  return {true, RealizingFamily, ListCoeff, {}};
}

// clang-format off
#endif  // SRC_COPOS_COMPLETEPOSITIVITYREDUCTION_H_
// clang-format on
