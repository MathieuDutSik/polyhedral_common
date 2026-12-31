// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_DELAUNAY_TSPACECONERAYS_H_
#define SRC_DELAUNAY_TSPACECONERAYS_H_

// clang-format off
#include "POLY_DirectDualDesc.h"
#include "Positivity.h"
#include "Tspace_Fundamental.h"
#include <map>
#include <ostream>
#include <vector>
// clang-format on

/*
  The extreme rays of a cone of a T-space (an iso-Delaunay domain, an
  (L,k)-type) and the ranks of their Gram matrices, shared by the outputs
  of the k = 1 and of the order-k codes and by the search for a domain
  whose rays are all of full rank.

  A ray of rank n is a rigid form of the boundary only when it is positive
  definite. That holds for the domains of Sym^n, whose closure is in the
  positive semidefinite cone, but nothing proves it for an order-k domain
  of a T-space, so it is tested rather than assumed: the rays of rank n
  that are not positive definite are counted apart.
 */

template <typename T> struct ConeRayRanks {
  // The extreme rays, in T-space coordinates, one per row.
  MyMatrix<T> EXT;
  // The number of rays of each rank of the Gram matrix.
  std::map<int, size_t> map_rank;
  // The rays of rank n that are positive definite, as primitive integral
  // matrices (a ray and its positive multiples give the same matrix).
  std::vector<MyMatrix<T>> l_full_rank_pd;
  // The rays of rank n that are not positive definite.
  size_t n_full_rank_not_pd = 0;
};

template <typename T>
ConeRayRanks<T> GetConeRayRanksFromRays(MyMatrix<T> const &EXT,
                                        LinSpaceMatrix<T> const &LinSpa,
                                        std::ostream &os) {
  int n = LinSpa.n;
  ConeRayRanks<T> ret;
  ret.EXT = EXT;
  for (int i_row = 0; i_row < EXT.rows(); i_row++) {
    MyVector<T> V = GetMatrixRow(EXT, i_row);
    MyMatrix<T> RayMat = LINSPA_GetMatrixInTspace(LinSpa, V);
    int rnk = RankMat(RayMat);
    ret.map_rank[rnk] += 1;
    if (rnk == n) {
      if (IsPositiveDefinite(RayMat, os)) {
        ret.l_full_rank_pd.push_back(RemoveFractionMatrix(RayMat));
      } else {
        ret.n_full_rank_not_pd += 1;
      }
    }
  }
  return ret;
}

// The rays of the cone defined by the inequalities FAC, one per row.
template <typename T>
ConeRayRanks<T> GetConeRayRanks(MyMatrix<T> const &FAC,
                                LinSpaceMatrix<T> const &LinSpa,
                                std::ostream &os) {
  MyMatrix<T> EXT = DirectDualDescription_mat(FAC, os);
  return GetConeRayRanksFromRays(EXT, LinSpa, os);
}

// The sum over the rays of n minus the rank, 0 when all are of rank n.
template <typename T>
int GetRankDefect(ConeRayRanks<T> const &crr, int n) {
  int count = 0;
  for (auto &kv : crr.map_rank) {
    count += (n - kv.first) * static_cast<int>(kv.second);
  }
  return count;
}

// A map value -> count as the GAP list [[value,count],...].
template <typename Tkey>
void WriteMapCountGAP(std::ostream &os_out,
                      std::map<Tkey, size_t> const &map) {
  bool IsFirst = true;
  os_out << "[";
  for (auto &kv : map) {
    if (!IsFirst) {
      os_out << ",";
    }
    IsFirst = false;
    os_out << "[" << kv.first << "," << kv.second << "]";
  }
  os_out << "]";
}

// clang-format off
#endif  // SRC_DELAUNAY_TSPACECONERAYS_H_
// clang-format on
