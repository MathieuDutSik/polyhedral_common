// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_DELAUNAY_TSPACESTABILIZERACTION_H_
#define SRC_DELAUNAY_TSPACESTABILIZERACTION_H_

// clang-format off
#include "Tspace_StabEquiInv.h"
#include <algorithm>
#include <optional>
#include <set>
#include <unordered_set>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_TSPACE_STABILIZER_ACTION
#endif

/*
  The action of the stabilizer of a form on the objects of its domain.

  Let T be a T-space, Q a form of T and G_T the pointwise stabilizer of T in
  GL_n(Z), the elements g with g Q' g^T = Q' for every Q' of T. The tiling
  of Q (Delaunay subdivision for k = 1, order-k Delaunay tiling for k >= 2)
  is invariant under Aut(Q) x Z^n, but the linear conditions on a form Q'
  that keep that tiling (the walls of the domain) are invariant under
  G_T x Z^n only: an element g of Aut(Q) maps the tiling of Q' to the
  tiling of g Q' g^T, a different form unless g is in G_T. The same holds
  for the circumradius conditions of the covering optimization.

  So a tiling listed up to Aut(Q) x Z^n, as computed for a fixed lattice,
  has one representative per Aut(Q)-orbit, and the inequalities or simplices
  of the representatives alone describe a wrong domain or a wrong covering
  problem as soon as Aut(Q) acts non-trivially on T. They are completed
  here by an orbit closure under the generators of the stabilizer of Q in
  the arithmetic group of T (LINSPA_ComputeStabilizer), acting on the
  vertices of the point sets and, through matrix_in_t_space, on the
  inequalities in T-space coordinates.

  The closure is correct whenever the representatives are orbits under a
  subgroup of that stabilizer: Aut(Q) itself for a fixed lattice of the
  full space Sym^n, or G_T for the tilings of the enumerations, which are
  computed for a form passing IsSymmetryGroupCorrect (on those the closure
  adds images of tiles that are tiles of the same tiling, which is
  harmless). For a proper T-space and a tiling listed up to the whole of
  Aut(Q), the elements of Aut(Q) not normalizing T would be missing: such a
  tiling must not be used.

  The convention is that of LINSPA_ComputeStabilizer: the generators act on
  the row vectors of lattice coordinates, v -> v g.
 */

template <typename T> struct TspaceStabilizerAction {
  // The generators g of the stabilizer, acting on row vectors v -> v g.
  std::vector<MyMatrix<T>> ListGen;
  // The generators acting on the T-space coordinates of the inequalities.
  std::vector<MyMatrix<T>> ListGenTspace;
  // Whether the action on the T-space is trivial, in which case the
  // closures below change nothing.
  bool acts_trivially;
};

template <typename T, typename Tint, typename Tgroup>
TspaceStabilizerAction<T>
GetTspaceStabilizerAction(LinSpaceMatrix<T> const &LinSpa,
                          MyMatrix<T> const &GramMat, std::ostream &os) {
  std::optional<MyMatrix<T>> CommonGramMat;
  std::vector<MyMatrix<T>> ListGen =
      LINSPA_ComputeStabilizer<T, Tint, Tgroup>(LinSpa, GramMat, CommonGramMat,
                                                os);
  int dimSpace = LinSpa.ListMat.size();
  MyMatrix<T> IdSpace = IdentityMat<T>(dimSpace);
  std::vector<MyMatrix<T>> ListGenTspace;
  bool acts_trivially = true;
  for (MyMatrix<T> const &g : ListGen) {
    MyMatrix<T> MatSpace = matrix_in_t_space(g, LinSpa);
    if (MatSpace != IdSpace) {
      acts_trivially = false;
    }
    ListGenTspace.push_back(MatSpace);
  }
#ifdef DEBUG_TSPACE_STABILIZER_ACTION
  os << "TSPACE_STABILIZER_ACTION: |ListGen|=" << ListGen.size()
     << " acts_trivially=" << acts_trivially << "\n";
#endif
  return {std::move(ListGen), std::move(ListGenTspace), acts_trivially};
}

/*
  The orbit closure of a list of inequalities in T-space coordinates, each
  one made canonical on its ray (ScalarCanonicalizationVector, which keeps
  the side). The input inequalities come first, in their order.
 */
template <typename T>
std::vector<MyVector<T>>
OrbitClosureInequalities(std::vector<MyVector<T>> const &ListIneq,
                         TspaceStabilizerAction<T> const &action) {
  std::unordered_set<MyVector<T>> seen;
  std::vector<MyVector<T>> ListRet;
  for (MyVector<T> const &V : ListIneq) {
    MyVector<T> Vcan = ScalarCanonicalizationVector(V);
    if (seen.insert(Vcan).second) {
      ListRet.push_back(Vcan);
    }
  }
  if (action.acts_trivially) {
    return ListRet;
  }
  for (size_t pos = 0; pos < ListRet.size(); pos++) {
    for (MyMatrix<T> const &MatSpace : action.ListGenTspace) {
      MyVector<T> Vimg = MatSpace * ListRet[pos];
      MyVector<T> Vcan = ScalarCanonicalizationVector(Vimg);
      if (seen.insert(Vcan).second) {
        ListRet.push_back(Vcan);
      }
    }
  }
  return ListRet;
}

// The same closure for the integral inequalities of the tilings, which are
// stored over the ring.
template <typename T, typename Tint>
MyMatrix<Tint>
OrbitClosureInequalitiesRing(MyMatrix<Tint> const &ListIneq,
                             TspaceStabilizerAction<T> const &action) {
  if (action.acts_trivially) {
    return ListIneq;
  }
  std::vector<MyVector<T>> ListIneq_T;
  for (int i = 0; i < ListIneq.rows(); i++) {
    ListIneq_T.push_back(
        UniversalVectorConversion<T, Tint>(GetMatrixRow(ListIneq, i)));
  }
  std::vector<MyVector<T>> ListClosed =
      OrbitClosureInequalities<T>(ListIneq_T, action);
  MyMatrix<Tint> ListRet(ListClosed.size(), ListIneq.cols());
  for (size_t i = 0; i < ListClosed.size(); i++) {
    // The canonical vectors on the ray are integral and primitive.
    MyVector<Tint> V = UniversalVectorConversion<Tint, T>(ListClosed[i]);
    AssignMatrixRow(ListRet, i, V);
  }
  return ListRet;
}

/*
  The key of a point set modulo the translations by Z^n: the rows are
  homogeneous, (1, v), the set is translated so that its lexicographically
  smallest point is the origin and the rows are sorted.
 */
template <typename T>
std::vector<std::vector<T>> CanonicalKeyModZn(MyMatrix<T> const &EXT) {
  int nv = EXT.rows();
  int nc = EXT.cols();
  int min_row = 0;
  for (int j = 1; j < nv; j++) {
    bool smaller = false;
    for (int k = 1; k < nc; k++) {
      if (EXT(j, k) < EXT(min_row, k)) {
        smaller = true;
        break;
      }
      if (EXT(j, k) > EXT(min_row, k)) {
        break;
      }
    }
    if (smaller) {
      min_row = j;
    }
  }
  std::vector<std::vector<T>> rows;
  rows.reserve(nv);
  for (int j = 0; j < nv; j++) {
    std::vector<T> v(nc - 1);
    for (int k = 1; k < nc; k++) {
      v[k - 1] = EXT(j, k) - EXT(min_row, k);
    }
    rows.push_back(std::move(v));
  }
  std::sort(rows.begin(), rows.end());
  return rows;
}

// The (n+1) x (n+1) matrix acting on the homogeneous rows (1, v) as g acts
// on v: the block matrix [[1, 0], [0, g]].
template <typename T> MyMatrix<T> LiftToHomog(MyMatrix<T> const &g) {
  int n = g.rows();
  MyMatrix<T> out = ZeroMatrix<T>(n + 1, n + 1);
  out(0, 0) = T(1);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      out(i + 1, j + 1) = g(i, j);
    }
  }
  return out;
}

/*
  The orbit closure, modulo the translations by Z^n, of a list of point
  sets with homogeneous rows (1, v): the vertex sets of the Delaunay
  polytopes, or the sets P_0 of the order-k tiles. The input sets come
  first, in their order (one per class modulo Z^n).
 */
template <typename T>
std::vector<MyMatrix<T>>
OrbitClosurePointSetsModZn(std::vector<MyMatrix<T>> const &ListEXT,
                           TspaceStabilizerAction<T> const &action) {
  std::set<std::vector<std::vector<T>>> seen;
  std::vector<MyMatrix<T>> ListRet;
  for (MyMatrix<T> const &EXT : ListEXT) {
    if (seen.insert(CanonicalKeyModZn(EXT)).second) {
      ListRet.push_back(EXT);
    }
  }
  if (action.acts_trivially) {
    return ListRet;
  }
  std::vector<MyMatrix<T>> ListGenHomog;
  for (MyMatrix<T> const &g : action.ListGen) {
    ListGenHomog.push_back(LiftToHomog(g));
  }
  for (size_t pos = 0; pos < ListRet.size(); pos++) {
    for (MyMatrix<T> const &g_h : ListGenHomog) {
      MyMatrix<T> EXTimg = ListRet[pos] * g_h;
      if (seen.insert(CanonicalKeyModZn(EXTimg)).second) {
        ListRet.push_back(EXTimg);
      }
    }
  }
  return ListRet;
}

// clang-format off
#endif  // SRC_DELAUNAY_TSPACESTABILIZERACTION_H_
// clang-format on
